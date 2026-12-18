# Diagnostics of the core–mantle interface (PG.InterfaceLog), read-only:
# the shell profile the mixing length works on (taken just before the step
# computes it, from the same scratch buffers it then overwrites) and
# instantaneous estimates of the flux through the core–mantle faces under
# three face rules for the eddy diffusivity, from the state the conduction
# stage starts with.

const FACE_RULES = (:arithmetic, :harmonic, :zero)

face_eddy(::Val{:arithmetic}, a, b) = (a + b) / 2 # the model's rule
face_eddy(::Val{:harmonic}, a, b) = a + b > 0 ? 2a * b / (a + b) : 0.0
face_eddy(::Val{:zero}, a, b) = 0.0 # no eddy flux across the layer boundary

function PG.interface_log!(run::DeviceRun; threshold::Real=0.5)
    isnothing(run.phys) && throw(ArgumentError("the interface log needs the physical mode"))
    p = isnothing(run.probe) ? PG.device_probe!(run, PG.Probe(; timing=false)) : run.probe
    log = PG.InterfaceLog()
    log.scratch[:mask] = Array(run.mask) .!= 0x00
    log.scratch[:threshold] = Float64(threshold)
    # Shell of every cell, as the step groups them (radius groups → shells).
    perm, starts = Array(run.perm), Array(run.starts)
    shell = zeros(Int, size(log.scratch[:mask]))
    for g in 1:(run.groups), k in starts[g]:(starts[g + 1] - 1)
        shell[perm[k]] = run.group_shell[g]
    end
    log.scratch[:shell] = shell
    push!(p.hooks, (r, key, stage) -> interface_hook!(log, r, key, stage))
    log
end

# Core–mantle faces of the current state: per face the harmonic molecular
# conductivity (W/m/K), the temperature and adiabatic-offset jumps (core
# minus mantle, dimensionless) and the eddy diffusivities of both cells.
function boundary_faces(mask::BitArray{3}, M, T, K, E, G, n, threshold, shell::Array{Int,3})
    cs = Int[] # shell of the core cell
    kh = Float64[]
    dT = Float64[]
    dG = Float64[]
    Ec = Float64[]
    Em = Float64[]
    core(I) = mask[I] && M[I] > threshold
    mantle(I) = mask[I] && M[I] <= threshold
    @inbounds for I in CartesianIndices(M)
        mask[I] || continue
        for d in 1:3
            J = shift(I, d, 1)
            inside(J, n) || continue
            if core(I) && mantle(J)
                c, m = I, J
            elseif mantle(I) && core(J)
                c, m = J, I
            else
                continue
            end
            a, b = Float64(K[c]), Float64(K[m])
            push!(cs, shell[c])
            push!(kh, 2a * b / (a + b))
            push!(dT, Float64(T[c]) - Float64(T[m]))
            push!(dG, Float64(G[c]) - Float64(G[m]))
            push!(Ec, Float64(E[c]))
            push!(Em, Float64(E[m]))
        end
    end
    (; kh, dT, dG, Ec, Em, cs)
end

function interface_hook!(log, run, key::Symbol, stage::Symbol)
    if key === :copy_old && stage === :before
        log.scratch[:step] = Dict{Symbol,Any}(:t0 => run.time)
    end
    step = get(log.scratch, :step, nothing)
    isnothing(step) && return nothing
    ph, s = run.phys, run.s
    if key === :shell_eddy && stage === :before
        # The same computation the step is about to make (it rewrites the
        # scratch buffers used here before reading them).
        means = shell_means(run)
        shells = shell_interfaces(run, means)
        step[:profile] = (; means..., shells..., previous=copy(ph.shell_eddy))
    elseif key === Symbol("energy.conduct") && stage === :before
        mask = log.scratch[:mask]
        step[:faces] = boundary_faces(
            mask,
            Array(s.metal),
            Array(s.T),
            Array(ph.k),
            Array(ph.eddy),
            Array(ph.gamma),
            run.n,
            log.scratch[:threshold],
            log.scratch[:shell],
        )
        M = Array(s.metal)
        E = Array(ph.eddy)
        core = mask .& (M .> log.scratch[:threshold])
        step[:core_eddy] =
            count(core) == 0 ? 0.0 : sum(Float64(E[i]) for i in findall(core)) / count(core)
    elseif key === :finish && stage === :after
        interface_record!(log, run, step)
        delete!(log.scratch, :step)
    end
    nothing
end

function interface_record!(log, run, step)
    q = run.phys.q
    dt = run.time - step[:t0]
    dts = dt * PG.SECONDS_PER_YEAR
    dx = Float64(q.dx)
    C = Float64(q.C)
    Ts = Float64(q.Ts)
    cap = Float64(q.eddy_cap)
    f = step[:faces]
    nf = length(f.kh)
    # Explicit flux with the temperatures the step starts from, W (positive
    # out of the core): molecular k ΔT dx and, per rule, the eddy part C E Δθ
    # dx split into its temperature and adiabatic terms. The eddy weight per
    # step is capped as in the model, min(E dts/dx², eddy_cap).
    molecular = sum(f.kh[i] * f.dT[i] for i in 1:nf; init=0.0) * Ts * dx
    record = Dict{Symbol,Any}(
        :time => run.time,
        :dt => dt,
        :faces => nf,
        :core_eddy_m2s => step[:core_eddy],
        :boundary_core_eddy_m2s => nf == 0 ? 0.0 : sum(f.Ec) / nf,
        :boundary_mantle_eddy_m2s => nf == 0 ? 0.0 : sum(f.Em) / nf,
        :molecular_W => molecular,
        # The rule the step itself used on these faces.
        :model_rule => run.physics.planet.eddy_across_core ? "arithmetic" : "zero",
    )
    for rule in FACE_RULES
        coefficient = capped = eddyT = adiabatic = 0.0
        for i in 1:nf
            e = face_eddy(Val(rule), f.Ec[i], f.Em[i])
            w = dts > 0 ? min(e * dts / dx^2, cap) * dx^2 / dts : e
            coefficient += e
            capped += w
            eddyT += C * w * f.dT[i]
            adiabatic -= C * w * f.dG[i]
        end
        record[Symbol(rule, :_coefficient_m2s)] = nf == 0 ? 0.0 : coefficient / nf
        record[Symbol(rule, :_capped_m2s)] = nf == 0 ? 0.0 : capped / nf
        record[Symbol(rule, :_eddy_W)] = eddyT * Ts * dx
        record[Symbol(rule, :_adiabatic_W)] = adiabatic * Ts * dx
        record[Symbol(rule, :_total_W)] = molecular + (eddyT + adiabatic) * Ts * dx
    end
    pr = step[:profile]
    K = length(pr.t)
    inner = filter(<(1.0), pr.edges)
    record[:edges] = length(inner)
    record[:edge_radii] = join((round(x; digits=4) for x in inner), ";")
    # The largest interface diffusivity inside metal-rich shells (both
    # neighbours above one half) and its mixing length.
    best = (0.0, 0.0)
    for k in 1:(K - 1)
        if pr.m[k] > 0.5 && pr.m[k + 1] > 0.5 && pr.interface[k + 1] > best[1]
            best = (pr.interface[k + 1], pr.length[k + 1])
        end
    end
    record[:core_interface_max_m2s] = best[1]
    record[:core_mixing_length_m] = best[2]
    # Shells of the core cells on the boundary faces: the layer edge is set
    # by shell means, the faces by cell metal. Counts and mean eddy
    # diffusivity per shell, and the share of faces whose core cell lies
    # below the shell under the inner edge (where the diffusivity can be on).
    shells = sort!(unique(f.cs))
    count_(k) = count(==(k), f.cs)
    mean_(k) = sum(f.Ec[i] for i in 1:nf if f.cs[i] == k) / count_(k)
    record[:boundary_shells] = join(("$k:$(count_(k))" for k in shells), ";")
    record[:boundary_shell_eddy_m2s] = join(
        ("$k:$(round(mean_(k); sigdigits=3))" for k in shells), ";"
    )
    edge_shell = isempty(inner) ? K : round(Int, maximum(inner) * K)
    record[:edge_shell] = edge_shell
    record[:deep_boundary_fraction] = nf == 0 ? 0.0 : count(<(edge_shell), f.cs) / nf
    push!(log.steps, (; (k => record[k] for k in sort!(collect(keys(record)); by=string))...))
    push!(log.profiles, (; time=run.time, pr...))
    nothing
end
