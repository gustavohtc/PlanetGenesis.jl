# Budgets per operation (PG.Ledger) through the probe hooks. Every operation
# is measured on the host, in Float64, before and after it runs; nothing is
# written back, so a run with the ledger attached follows the same states.

# Quantities with a budget: their residual (change - explained) is kept.
budget_quantities(run) = [
    :energy,
    :metal,
    :silicate,
    (Symbol(v.name) for v in run.physics.planet.volatiles)...,
    :crust_inventory,
    :basalt,
]

function PG.device_balance!(run::DeviceRun)
    isnothing(run.phys) && throw(ArgumentError("budgets need the physical mode"))
    p = isnothing(run.probe) ? PG.device_probe!(run, PG.Probe(; timing=false)) : run.probe
    L = PG.Ledger()
    L.scratch[:mask] = Array(run.mask) .!= 0x00
    v = run.phys.vol
    L.scratch[:area] = isnothing(v) ? zeros(0, 0) : Float64.(Array(v.area))
    L.scratch[:open] = Dict{Symbol,Any}()
    L.scratch[:peak] = Dict{Symbol,Float64}()
    L.scratch[:cumulative] = 0.0
    push!(p.hooks, (r, key, stage) -> balance_hook!(L, r, key, stage))
    L
end

# Host totals of the run (Float64). `core` is the region mask the energy is
# split by (from the start of the operation); `map` the crust map to use.
function balance_measure(run, L, core, map)
    s, ph = run.s, run.phys
    q = ph.q
    planet = run.physics.planet
    mask = L.scratch[:mask]
    cell = Float64(q.dx)^3
    scale = Float64(q.C) * Float64(q.Ts) * cell # J per unit of H in a cell
    H = Array(s.H)
    M = Array(s.metal)
    isnothing(core) && (core = mask .& (M .> 0.5))
    ec, em, metal, silicate = region_sums(mask, core, H, M)
    d = Dict{Symbol,Float64}(
        :energy_core => ec * scale,
        :energy_mantle => em * scale,
        :energy => (ec + em) * scale,
        :metal => metal * cell,
        :silicate => silicate * cell,
    )
    v = ph.vol
    if !isnothing(v)
        n = run.n
        cell_mass = planet.silicate_density * (2planet.radius / n)^3
        for (i, x) in enumerate(planet.volatiles)
            mantle = masked_sum(mask, Array(v.conc[i]))
            name = x.name
            escaped = name == "H2O" ? v.escaped : 0.0
            d[Symbol(name, "_mantle")] = mantle * cell_mass
            d[Symbol(name, "_atmosphere")] = v.atmosphere[i]
            d[Symbol(name, "_crust")] = v.crust_store[i]
            d[Symbol(name, "_escaped")] = escaped
            d[Symbol(name)] = mantle * cell_mass + v.atmosphere[i] + v.crust_store[i] + escaped
        end
        fertile = fertile_sum(mask, M, Array(v.depleted), Float64(planet.fertility))
        h = isnothing(map) ? Array(v.crust) : map
        area = L.scratch[:area]
        crust = map_volume(h, area)
        sunk = isnothing(ph.flow) ? 0.0 : ph.flow.delaminated
        d[:crust] = crust
        d[:crust_max] = Float64(maximum(h))
        d[:crust_produced] = v.crust_volume
        d[:crust_sunk] = sunk
        d[:crust_inventory] = crust + sunk - v.crust_volume
        d[:fertile] = fertile * cell
        d[:basalt] = fertile * cell + crust
    end
    (; values=d, core, H, M)
end

# Changes of the energy (per region) and metal as sums of per-cell changes:
# the difference of two totals of ~1e31 J would lose small steps to rounding.
function region_changes(mask::BitArray{3}, core::BitArray{3}, H1, H0, M1, M0)
    ec = em = metal = 0.0
    @inbounds for i in eachindex(mask)
        mask[i] || continue
        h = Float64(H1[i]) - Float64(H0[i])
        core[i] ? (ec += h) : (em += h)
        metal += Float64(M1[i]) - Float64(M0[i])
    end
    ec, em, metal
end

# Typed loops (the ledger keeps its arrays in an untyped scratch dictionary).
function region_sums(mask::BitArray{3}, core::BitArray{3}, H, M)
    ec = em = metal = silicate = 0.0
    @inbounds for i in eachindex(mask)
        mask[i] || continue
        h = Float64(H[i])
        core[i] ? (ec += h) : (em += h)
        metal += Float64(M[i])
        silicate += 1 - Float64(M[i])
    end
    ec, em, metal, silicate
end

function masked_sum(mask::BitArray{3}, C)
    acc = 0.0
    @inbounds for j in eachindex(mask)
        mask[j] && (acc += Float64(C[j]))
    end
    acc
end

function fertile_sum(mask::BitArray{3}, M, D, fertility::Float64)
    acc = 0.0
    @inbounds for j in eachindex(mask)
        mask[j] && (acc += (1 - Float64(M[j])) * (fertility - Float64(D[j])))
    end
    acc
end

function map_volume(h::AbstractMatrix, area::Matrix{Float64})
    acc = 0.0
    @inbounds for j in eachindex(area)
        acc += Float64(h[j]) * area[j]
    end
    acc
end

function explain!(L, key, quantity, value)
    e = get!(L.explained, key, Dict{Symbol,Float64}())
    e[quantity] = get(e, quantity, 0.0) + value
end

# Crust map after a surface stage, from the value the stage returned.
function stage_map(key, result, current)
    key === Symbol("surface.download") && return result[5]
    key === Symbol("surface.advect") && return result[1]
    key === Symbol("surface.subduct") && return result[2].h
    key === Symbol("surface.collapse") && return result.h
    key in (Symbol("surface.erode"), Symbol("surface.denude")) && return result[1]
    current
end

# Core–mantle transfer of the conduction stage (J over the step), from the
# face weights and the solved temperatures: the face Laplacian and the
# adiabatic source summed over the core cells and, separately, over the mantle
# cells. Interior faces cancel within each region, so each sum is the flow
# through the core–mantle faces, seen from its own side.
function core_transfer(run, L, core)
    mask = L.scratch[:mask]
    ph, q, n = run.phys, run.phys.q, run.n
    W = map(Array, run.thermal_multigrid.levels[1].W)
    lap_core, lap_mantle, src_core, src_mantle, conductive, eddy = transfer_sums(
        mask, core, W, Array(run.excess), Array(ph.source), Array(ph.k), Array(ph.eddy), n
    )
    scale = Float64(q.C) * Float64(q.Ts) * Float64(q.dx)^3
    # H_new = H + source - L - loss: the core loses L - source, the mantle
    # gains -(L - source) through the same faces (plus its surface loss).
    (;
        core_out=(lap_core - src_core) * scale,
        mantle_in=-(lap_mantle - src_mantle) * scale,
        # Molecular conduction alone, W (k ΔT dx per face): the rest of the
        # transfer is the eddy diffusivity and its adiabatic source.
        conductive=conductive * Float64(q.Ts) * Float64(q.dx),
        core_eddy=eddy,
    )
end

function transfer_sums(mask::BitArray{3}, core::BitArray{3}, W, X, S, K, E, n)
    lap_core = lap_mantle = src_core = src_mantle = 0.0
    conductive = eddy = 0.0
    cells = 0
    @inbounds for I in CartesianIndices(X)
        mask[I] || continue
        l = 0.0
        for d in 1:3
            J = shift(I, d, 1)
            P = shift(I, d, -1)
            inside(J, n) && (l += Float64(W[d][I]) * (Float64(X[I]) - Float64(X[J])))
            inside(P, n) && (l += Float64(W[d][P]) * (Float64(X[I]) - Float64(X[P])))
            # Core cells: the molecular conduction through their faces to
            # the mantle (harmonic mean conductivity, W/m/K × K, per dx).
            if core[I]
                for A in (J, P)
                    inside(A, n) && mask[A] && !core[A] || continue
                    k = 2Float64(K[I]) * Float64(K[A]) / (Float64(K[I]) + Float64(K[A]))
                    conductive += k * (Float64(X[I]) - Float64(X[A]))
                end
            end
        end
        if core[I]
            lap_core += l
            src_core += Float64(S[I])
            eddy += Float64(E[I])
            cells += 1
        else
            lap_mantle += l
            src_mantle += Float64(S[I])
        end
    end
    lap_core, lap_mantle, src_core, src_mantle, conductive, cells == 0 ? 0.0 : eddy / cells
end

function balance_hook!(L, run, key::Symbol, stage::Symbol)
    v = run.phys.vol
    name = string(key)
    surface_stage = startswith(name, "surface.")
    top = !occursin('.', name)
    if stage === :before
        if key === :copy_old
            L.scratch[:step] = Dict{Symbol,Float64}(:t0 => run.time)
            L.scratch[:start] = balance_measure(run, L, nothing, nothing).values
            haskey(L.scratch, :first) || (L.scratch[:first] = L.scratch[:start])
        end
        # Surface stages work on host maps: follow them from the download.
        if !surface_stage && !isnothing(v)
            L.scratch[:map] = Array(v.crust)
        end
        map = surface_stage ? L.scratch[:map] : nothing
        L.scratch[:open][key] = balance_measure(run, L, nothing, map)
        return nothing
    end
    before = pop!(L.scratch[:open], key)
    result = run.probe.result
    map = nothing
    if surface_stage
        L.scratch[:map] = if key === Symbol("surface.upload")
            Array(v.crust)
        else
            stage_map(key, result, L.scratch[:map])
        end
        map = L.scratch[:map]
    end
    after = balance_measure(run, L, before.core, map)
    q = run.phys.q
    scale = Float64(q.C) * Float64(q.Ts) * Float64(q.dx)^3
    ec, em, dm = region_changes(L.scratch[:mask], before.core, after.H, before.H, after.M, before.M)
    delta = Dict(k => x - before.values[k] for (k, x) in after.values)
    delta[:energy_core] = ec * scale
    delta[:energy_mantle] = em * scale
    delta[:energy] = (ec + em) * scale
    delta[:metal] = dm * Float64(q.dx)^3
    delta[:silicate] = -delta[:metal]
    change = get!(L.change, key, Dict{Symbol,Float64}())
    for (k, x) in delta
        change[k] = get(change, k, 0.0) + x
    end
    L.calls[key] = get(L.calls, key, 0) + 1
    step = get(L.scratch, :step, nothing)
    # Known sources and losses. Energy: conduction stage (surface loss), heat
    # pipe and radiogenic heat (the last two need dt: settled at `finish`).
    if key === :energy || key === Symbol("energy.conduct")
        explain!(L, key, :energy, -result * scale)
        if key === :energy && !isnothing(step)
            step[:loss] = result * scale
        end
    end
    if key === Symbol("energy.conduct") && !isnothing(step)
        t = core_transfer(run, L, before.core)
        step[:core_out] = t.core_out
        step[:mantle_in] = t.mantle_in
        step[:core_conductive_W] = t.conductive
        step[:core_eddy] = t.core_eddy
        step[:conduct_core] = delta[:energy_core]
        step[:conduct_mantle] = delta[:energy_mantle]
    end
    if key === Symbol("energy.enthalpy") && !isnothing(step)
        step[:enthalpy] = delta[:energy]
    end
    if key === :volatiles && !isnothing(step)
        step[:pipe_watts] = result
    end
    if key === :radiogenic && !isnothing(step)
        mask, M = L.scratch[:mask], Array(run.s.metal)
        w = Array(run.phys.heat)
        step[:heat_weight] = sum(
            Float64(w[i]) * (1 - Float64(M[i])) for i in eachindex(mask) if mask[i]
        )
    end
    if key === :segregation
        # Moving metal releases gravitational energy and exchanges enthalpy in
        # the same stage: a joint balance (without movement, nothing changes).
        moved = delta[:energy] != 0 || after.M != before.M
        explain!(L, key, :energy, moved ? NaN : 0.0)
        isnothing(step) || (step[:release] = delta[:energy])
    end
    if haskey(after.values, :crust)
        dproduced = after.values[:crust_produced] - before.values[:crust_produced]
        dsunk = after.values[:crust_sunk] - before.values[:crust_sunk]
        if key === Symbol("surface.subduct")
            area = L.scratch[:area]
            b, d = result
            sub = sum(b.sunk .* area)
            del = sum(d.sunk .* area)
            explain!(L, key, :crust_subducted, -sub)
            explain!(L, key, :crust_delaminated, -del)
            explain!(L, key, :crust, -(sub + del))
            explain!(L, key, :crust_inventory, -(sub + del))
        elseif key === Symbol("surface.collapse")
            explain!(L, key, :crust, 0.0)
            isnothing(step) || (step[:stranded] = result.stranded)
        else
            explain!(L, key, :crust, dproduced - dsunk)
        end
        # Where the map first goes above the eclogite limit.
        limit = run.physics.planet.surface.max_crust * (1 + 1e-6)
        peak = L.scratch[:peak]
        peak[key] = max(get(peak, key, 0.0), after.values[:crust_max])
        if after.values[:crust_max] > limit && before.values[:crust_max] <= limit
            L.exceed[key] = get(L.exceed, key, 0) + 1
        end
    end
    for qty in budget_quantities(run)
        haskey(after.values, qty) || continue
        e = get!(L.explained, key, Dict{Symbol,Float64}())
        haskey(e, qty) || (e[qty] = 0.0)
    end
    if top && !isnothing(step)
        for qty in budget_quantities(run)
            haskey(after.values, qty) || continue
            x = delta[qty]
            step[Symbol(:change_, qty)] = get(step, Symbol(:change_, qty), 0.0) + x
        end
    end
    key === :finish && !isnothing(step) && finish_step!(L, run, step, after.values)
    nothing
end

# Settle the sources that need the step length and keep the step record.
function finish_step!(L, run, step, values)
    dt = run.time - step[:t0]
    seconds = dt * PG.SECONDS_PER_YEAR
    q = run.phys.q
    scale = Float64(q.C) * Float64(q.Ts) * Float64(q.dx)^3
    pipe = get(step, :pipe_watts, 0.0) * seconds
    explain!(L, :volatiles, :energy, -pipe)
    radiogenic = if isempty(run.chains)
        power = sum(
            (PG.radiogenic_power(a, b, step[:t0], dt) for (a, b) in run.physics.radiogenic);
            init=0.0,
        )
        Float64(float_type(run)(power)) * get(step, :heat_weight, 0.0) * scale
    else
        NaN # decay chains add their heat in the same stage
    end
    explain!(L, :radiogenic, :energy, radiogenic)
    loss = get(step, :loss, 0.0)
    release = get(step, :release, 0.0)
    # Energy residual of the step: every top-level change minus the surface
    # loss, heat pipe and radiogenic heat; segregation counts as measured.
    residual = step[:change_energy] - (-loss - pipe + radiogenic + release)
    L.scratch[:cumulative] += residual
    mask = L.scratch[:mask]
    M = Array(run.s.metal)
    pm = Array(run.s.phases[1])
    core = mask .& (M .> 0.5)
    count_core = count(core)
    liquid =
        count_core == 0 ? 0.0 : sum(Float64(pm[i]) for i in eachindex(core) if core[i]) / count_core
    t = run.phys.flow
    record = (;
        time=run.time,
        dt,
        core_cells=count_core,
        liquid_core=liquid,
        energy_core=values[:energy_core],
        energy_mantle=values[:energy_mantle],
        core_out_W=get(step, :core_out, 0.0) / seconds,
        mantle_in_W=get(step, :mantle_in, 0.0) / seconds,
        core_conductive_W=get(step, :core_conductive_W, 0.0),
        core_eddy_m2s=get(step, :core_eddy, 0.0),
        conduct_core_W=get(step, :conduct_core, 0.0) / seconds,
        conduct_mantle_W=get(step, :conduct_mantle, 0.0) / seconds,
        surface_loss_W=loss / seconds,
        heat_pipe_W=pipe / seconds,
        radiogenic_W=radiogenic / seconds,
        segregation_W=release / seconds,
        enthalpy_J=get(step, :enthalpy, 0.0),
        residual_J=residual,
        cumulative_residual_J=L.scratch[:cumulative],
        metal_m3=step[:change_metal],
        crust_inventory_m3=get(step, :change_crust_inventory, 0.0),
        basalt_m3=get(step, :change_basalt, 0.0),
        crust_max_km=get(values, :crust_max, 0.0) / 1000,
        stranded_m3=get(step, :stranded, 0.0),
        land=isnothing(t) ? 0.0 : t.land,
    )
    species = NamedTuple(
        Symbol(v.name, "_kg") => get(step, Symbol(:change_, v.name), 0.0) for
        v in run.physics.planet.volatiles
    )
    push!(L.steps, merge(record, species))
    delete!(L.scratch, :step)
    nothing
end
