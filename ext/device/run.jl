# Device state and the unified step. One `DeviceRun` covers every model of the
# host code: direct, conductive reference (step_referenced!), radiogenic,
# self-gravity (step_interior!), rotation (step_rotating!) and two-material
# melting (step_melting!), plus tracers and decay chains in all of them.

struct DeviceTracer{A,F}
    mass::A
    buffer::A
    metal_ratio::F
    solid_ratio::F
end

"Fields of one sphere: the planet or its conductive reference."
mutable struct Sphere{A,F}
    T::A
    metal::A
    H::A
    factor::A
    pressure::A
    centrifugal::Float64
    coriolis::Float64
    phases::Union{Nothing,NTuple{5,A}} # metal, silicate, bulk melt, h_metal, h_silicate
    tracers::Vector{DeviceTracer{A,F}}
end

struct Physics{I,S,L}
    interior::I
    spin::S
    laws::L
    radiogenic::Vector{Tuple{Float64,Float64}} # (initial power, half-life) per source
    reference::Symbol # :none, :conductive or :segregating
    planet::Union{Nothing,PG.PhysicalPlanet}
end

mutable struct DeviceRun{B,F,A,M,V,P,G,X,Y,Z}
    backend::B
    n::Int
    config::Config
    params::P
    physics::X
    dt::Float64
    time::Float64
    iteration::Int
    mask::M
    s::Sphere{A,F}
    r::Union{Nothing,Sphere{A,F}}
    tmp::A
    tmp2::A
    excess::A
    U::NTuple{3,A}
    W::NTuple{3,A}
    Q::NTuple{3,A}
    E::NTuple{3,A}
    pressure::A
    res::A
    z::A
    d::A
    Ad::A
    Dinv::A
    perm::V
    starts::V
    groups::Int
    group_shell::Vector{Int}
    group_radius::Vector{Float64}
    shell_counts::Vector{Int}
    group_sum::Y
    group_moment::Y
    group_a::Y
    group_b::Y
    chains::Vector{Tuple{Int,Int,Float64,Float64}}
    host_tracers::Vector{TraceField}
    multigrid::G
    thermal_multigrid::G
    exposed::A
    limited::Bool
    solver::Symbol
    implicit::Bool
    newton::Int
    thermal_solver::Symbol
    segregation_substeps::Int
    stats::Dict{Symbol,Int}
    phys::Z
    dt_min::Float64
    dt_max::Float64
    target_T::Float64
    target_M::Float64
    probe::Union{Nothing,PG.Probe}
end

device_params(c::Config, ::Type{F}) where {F} = (;
    solidus=F(c.solidus),
    liquidus=F(c.liquidus),
    latent=F(c.latent_heat),
    floor=F(c.mobility_floor),
    diffusion=F(c.thermal_diffusion),
    cooling=F(c.boundary_cooling),
    exterior=F(c.exterior_temperature),
    initial=F(c.initial_temperature),
    buoyancy=F(c.buoyancy),
    composition=F(c.compositional_buoyancy),
    mixing=F(c.mixing),
    segregation=F(c.segregation),
)

# Cells grouped by exact n²r², as in PG.lateral_anomaly.
function radius_groups(s::VolumeState)
    n = size(s.mask, 1)
    L = LinearIndices(s.mask)
    keys = Int[]
    cells = Int32[]
    for I in CartesianIndices(s.mask)
        s.mask[I] || continue
        push!(keys, sum(d -> (2I[d] - 1 - n)^2, 1:3))
        push!(cells, L[I])
    end
    order = sortperm(keys)
    keys, cells = keys[order], cells[order]
    starts = Int32[1]
    for k in 2:length(keys)
        keys[k] != keys[k - 1] && push!(starts, k)
    end
    push!(starts, length(keys) + 1)
    cells, starts
end

function validate_device(c::Config, implicit)
    # Diffusive and segregation coefficients are checked here: implicit
    # conduction and subcycled segregation accept larger steps.
    fields = (k => getfield(c, k) for k in fieldnames(Config))
    PG.validate(
        Config(;
            fields..., thermal_diffusion=0.1, boundary_cooling=0.1, segregation=0.0, mixing=0.0
        ),
    )
    coefficients = (c.thermal_diffusion, c.boundary_cooling, c.segregation, c.mixing)
    all(x -> isfinite(x) && x >= 0, coefficients) || throw(ArgumentError("invalid coefficients"))
    implicit ||
        max(c.thermal_diffusion, c.boundary_cooling) <= 1 / 6 ||
        throw(
            ArgumentError(
                "explicit conduction requires coefficients <= 1/6; use conduction=:implicit"
            ),
        )
end

function PG.device_run(
    backend::KA.Backend,
    s::VolumeState,
    c::Config,
    chains::DecayChain...;
    eltype::Type{F}=Float32,
    reference::Union{Bool,VolumeState}=false,
    reference_mode::Symbol=:auto,
    interior::Union{Nothing,PG.InteriorModel}=nothing,
    rotation::Union{Nothing,PG.Rotation}=nothing,
    melting::Union{Nothing,PG.MeltModel}=nothing,
    radiogenic=nothing,
    dt::Real=1.0,
    advection::Symbol=:upwind,
    solver::Symbol=:multigrid,
    conduction::Symbol=:explicit,
    newton::Integer=2,
    thermal_solver::Symbol=:multigrid,
    physical::Union{Nothing,PG.PhysicalPlanet}=nothing,
    dt_min::Real=1.0,
    dt_max::Real=1.0e7,
    target_temperature::Real=0.02,
    target_metal::Real=0.05,
) where {F<:AbstractFloat}
    if !isnothing(physical)
        reference === false &&
            isnothing(rotation) &&
            isnothing(interior) &&
            isnothing(melting) &&
            isnothing(radiogenic) || throw(
            ArgumentError(
                "physical mode derives interior, melting and heat sources from the planet"
            ),
        )
        interior = PG.physical_interior(physical)
        melting = PG.physical_melting(physical)
        radiogenic = PG.physical_isotopes(physical)
        conduction = :implicit
    end
    conduction in (:explicit, :implicit) ||
        throw(ArgumentError("conduction must be :explicit or :implicit"))
    solver in (:multigrid, :jacobi) || throw(ArgumentError("solver must be :multigrid or :jacobi"))
    advection in (:upwind, :limited) ||
        throw(ArgumentError("advection must be :upwind or :limited"))
    thermal_solver in (:multigrid, :jacobi) ||
        throw(ArgumentError("thermal_solver must be :multigrid or :jacobi"))
    implicit = conduction === :implicit
    validate_device(c, implicit)
    isnothing(rotation) ||
        !isnothing(interior) ||
        throw(ArgumentError("rotation requires an interior model"))
    isnothing(melting) ||
        !isnothing(interior) ||
        throw(ArgumentError("melting requires an interior model"))
    isfinite(dt) && dt > 0 || throw(ArgumentError("invalid dt"))
    heat = if isnothing(radiogenic)
        Tuple{Float64,Float64}[]
    elseif radiogenic isa NamedTuple
        [(Float64(radiogenic.initial_power), Float64(radiogenic.half_life))]
    else
        [(Float64(a), Float64(b)) for (a, b) in radiogenic]
    end
    has_reference = reference !== false
    mode = if !has_reference
        :none
    elseif reference_mode === :auto
        if any(!isnothing, (interior, rotation, melting)) || !isempty(heat)
            :segregating
        else
            :conductive
        end
    else
        reference_mode in (:conductive, :segregating) ||
            throw(ArgumentError("reference_mode must be :auto, :conductive or :segregating"))
        reference_mode
    end
    !isnothing(melting) &&
        !has_reference &&
        isnothing(physical) &&
        throw(ArgumentError("melting requires a reference sphere"))
    n = size(s.mask, 1)
    size(s.mask) == ntuple(_ -> c.resolution, 3) || throw(DimensionMismatch("config"))
    dev(a) = (b = KA.allocate(backend, F, size(a)); copyto!(b, F.(a)); b)
    dev1(a) = (b = KA.allocate(backend, F, length(a)); copyto!(b, F.(a)); b)
    zeros_dev() = KA.zeros(backend, F, n, n, n)
    mask = KA.allocate(backend, UInt8, size(s.mask))
    copyto!(mask, UInt8.(s.mask))
    perm, starts = radius_groups(s)
    dperm = KA.allocate(backend, Int32, length(perm))
    copyto!(dperm, perm)
    dstarts = KA.allocate(backend, Int32, length(starts))
    copyto!(dstarts, starts)
    groups = length(starts) - 1
    shells = n ÷ 2
    group_radius = [s.radius[perm[starts[g]]] for g in 1:groups]
    group_shell = [min(shells, 1 + floor(Int, r * shells)) for r in group_radius]
    shell_counts = zeros(Int, shells)
    for g in 1:groups
        shell_counts[group_shell[g]] += starts[g + 1] - starts[g]
    end
    host = TraceField[PG.chain_tracers(chains)...]
    A = typeof(zeros_dev())
    tracers = DeviceTracer{A,F}[
        DeviceTracer(dev(t.mass), zeros_dev(), F(t.metal_ratio), F(t.solid_ratio)) for t in host
    ]
    index(t) = findfirst(x -> x === t, host)
    links = Tuple{Int,Int,Float64,Float64}[
        (index(ch.parent), index(ch.daughter), ch.half_life, ch.heat) for ch in chains
    ]
    phases() = isnothing(melting) ? nothing : ntuple(_ -> zeros_dev(), 5)
    sphere(T, M, tr) =
        Sphere{A,F}(dev(T), dev(M), zeros_dev(), zeros_dev(), zeros_dev(), 0.0, 0.0, phases(), tr)
    planet = sphere(s.temperature, s.metal, tracers)
    ref = if reference isa VolumeState
        reference.mask == s.mask || throw(ArgumentError("reference mesh differs"))
        sphere(reference.temperature, reference.metal, DeviceTracer{A,F}[])
    elseif reference
        T0 = ifelse.(s.mask, c.initial_temperature, c.exterior_temperature)
        sphere(T0, s.metal, DeviceTracer{A,F}[])
    else
        nothing
    end
    physics = Physics(
        interior,
        rotation,
        isnothing(melting) ? nothing : device_laws(melting, F),
        heat,
        mode,
        physical,
    )
    W = ntuple(_ -> zeros_dev(), 3)
    # Accretion heterogeneity drawn from the seed (physical mode).
    weight = if isnothing(physical)
        nothing
    else
        PG.accretion_weight(physical, PG.accretion_field(physical, c), s.metal, s.mask)
    end
    run = DeviceRun(
        backend,
        n,
        c,
        device_params(c, F),
        physics,
        Float64(dt),
        Float64(s.iteration),
        s.iteration,
        mask,
        planet,
        ref,
        zeros_dev(),
        zeros_dev(),
        zeros_dev(),
        ntuple(_ -> zeros_dev(), 3),
        W,
        ntuple(_ -> zeros_dev(), 3),
        ntuple(_ -> zeros_dev(), 3),
        zeros_dev(),
        zeros_dev(),
        zeros_dev(),
        zeros_dev(),
        zeros_dev(),
        zeros_dev(),
        dperm,
        dstarts,
        groups,
        group_shell,
        group_radius,
        shell_counts,
        dev1(zeros(groups)),
        dev1(zeros(groups)),
        dev1(zeros(groups)),
        dev1(zeros(groups)),
        links,
        host,
        Multigrid(backend, F, n, W, zeros_dev()),
        Multigrid(backend, F, n, ntuple(_ -> zeros_dev(), 3), zeros_dev()),
        zeros_dev(),
        advection === :limited,
        solver,
        implicit,
        Int(newton),
        thermal_solver,
        1,
        Dict{Symbol,Int}(),
        isnothing(physical) ? nothing : physical_fields(backend, n, physical, weight, F),
        Float64(dt_min),
        Float64(dt_max),
        Float64(target_temperature),
        Float64(target_metal),
        nothing,
    )
    if implicit
        mg = run.thermal_multigrid
        launch(run, conduction_setup!, mg.levels[1].W..., run.exposed, mask, run.params, n)
    end
    if !isnothing(physical)
        # Surface losses through the true spherical area above each top cell.
        copyto!(run.exposed, F.(PG.surface_weights(s.mask)))
    end
    if !isnothing(physical) && !isempty(physical.volatiles)
        # Volatile masses ride the silicate counterflow of segregation as tracers.
        v = volatile_state(backend, n, physical, planet.metal, weight, F)
        run.phys.vol = v
        for a in v.conc
            push!(planet.tracers, DeviceTracer(a, zeros_dev(), F(1e-6), one(F)))
        end
    end
    if !isnothing(physical)
        run.time = 0.0
        interior!(run, planet)
        phases!(run, planet)
        launch(run, phase_energy!, planet.H, planet.T, planet.phases[3], run.params.latent)
        equilibrate!(run, planet)
    end
    run
end

# ---------------------------------------------------------------- utilities

launch(run, kernel, args...; ndrange=(run.n, run.n, run.n)) =
    kernel(run.backend, 256)(args...; ndrange)

dot(a, b) = mapreduce(*, +, a, b)
float_type(run) = eltype(run.s.T)
tally!(run, key, k) = (run.stats[key] = get(run.stats, key, 0) + k)

# ---------------------------------------------------------------- self-gravity

"""
Radial structure of a sphere, as PG.solve_interior / PG.rotating_interior:
group sums on the device, the 1D hydrostatic integration on the host, then
the per-radius gravity factor and pressure scattered back to the cells.
"""
function interior!(run, sp::Sphere)
    model = run.physics.interior
    isnothing(model) && return nothing
    F = float_type(run)
    spin = run.physics.spin
    D, alpha, beta = model.density_ratio, model.expansion, model.compressibility
    all(isfinite, (D, alpha, beta)) && D >= 1 && alpha >= 0 && beta >= 0 ||
        throw(ArgumentError("invalid interior parameters"))
    launch(
        run,
        group_density!,
        run.group_sum,
        run.group_moment,
        sp.T,
        sp.metal,
        run.perm,
        run.starts,
        F(alpha),
        F(run.config.initial_temperature),
        F(D),
        run.n,
        !isnothing(spin),
        model.volume_fraction;
        ndrange=run.groups,
    )
    sums = Float64.(Array(run.group_sum))
    moments = Float64.(Array(run.group_moment))
    all(x -> isfinite(x) && x > 0, sums) || error("invalid local density")
    shells = length(run.shell_counts)
    counts = run.shell_counts
    base = zeros(shells)
    mom = zeros(shells)
    for g in 1:(run.groups)
        k = run.group_shell[g]
        base[k] += sums[g]
        mom[k] += moments[g]
    end
    all(>(0), counts) || error("empty radial shell")
    base ./= counts
    momentum = isnothing(spin) ? nothing : spin.momentum
    omega2 = isnothing(spin) ? 0.0 : (spin.momentum / 0.4)^2
    omega = isnothing(momentum) ? sqrt(omega2) : momentum / 0.4
    rho = zeros(shells)
    p = zeros(shells + 1)
    old = similar(p)
    g = similar(p)
    inertia = 0.0
    iterations = 0
    while true
        iterations += 1
        iterations <= 20 || error("spin and density failed to converge")
        0 <= omega2 < 1 || throw(ArgumentError("invalid centrifugal acceleration"))
        PG.hydrostatic_profile!(rho, base, beta, omega2, p, g, old)
        isnothing(momentum) && break
        inertia =
            sum(mom[k] * rho[k] / base[k] for k in 1:shells) /
            sum(counts[k] * rho[k] for k in 1:shells)
        next = momentum / inertia
        abs(next - omega) < 1e-12 && break
        omega = next
        omega2 = omega^2
    end
    factor = similar(run.group_radius)
    pressure = similar(run.group_radius)
    for (j, r) in enumerate(run.group_radius)
        k = run.group_shell[j]
        a = rho[k]
        lo, hi = (k - 1) / shells, k / shells
        b = lo^2 * (g[k] - a * lo)
        factor[j] = a + (r == 0 ? 0.0 : b / r^3)
        pressure[j] =
            p[k + 1] +
            a * ((a - 2omega2 / 3) * (hi^2 - r^2) / 2 + (r == 0 ? 0.0 : b * (1 / r - 1 / hi)))
    end
    if isnothing(spin)
        sp.centrifugal = 0.0
        sp.coriolis = 0.0
    else
        w = spin.momentum / inertia
        k = 2w * spin.drag_time
        abs(k) < 0.8 || throw(ArgumentError("Coriolis iteration requires |2Ωτ| < 0.8"))
        minimum(factor) > w^2 || error("effective gravity reverses at equator")
        sp.centrifugal = w^2
        sp.coriolis = k
    end
    copyto!(run.group_a, F.(factor))
    copyto!(run.group_b, F.(pressure))
    launch(
        run,
        scatter_groups!,
        sp.factor,
        sp.pressure,
        run.group_a,
        run.group_b,
        run.perm,
        run.starts;
        ndrange=run.groups,
    )
    nothing
end

# ---------------------------------------------------------------- heat

function implicit_solve!(run, X, rhs_kernel)
    F = float_type(run)
    mg = run.thermal_multigrid
    a = mg.levels[1]
    for _ in 1:(run.params.latent > 0 ? run.newton : 1)
        rhs_kernel(a.shift, run.tmp2, X)
        run.thermal_solver === :jacobi ? update_fine!(run.backend, mg) : update!(run.backend, mg)
        tally!(
            run,
            :thermal,
            mg_pcg!(
                run.backend,
                mg,
                X,
                run.tmp2,
                run.res,
                run.z,
                run.d,
                run.Ad;
                rtol=F == Float32 ? 1e-6 : 1e-12,
                preconditioner=run.thermal_solver,
            ),
        )
    end
end

# Single-curve conduction (PG.thermal_exchange!), explicit or backward Euler.
function thermal!(run, sp::Sphere)
    p, mask, n = run.params, run.mask, run.n
    T = sp.T
    H, Hn = run.tmp, run.tmp2
    if p.latent > 0
        launch(run, to_enthalpy!, H, T, mask, p)
    else
        copyto!(H, T)
    end
    if run.implicit
        # Newton on the piecewise-linear H(T), then a conservative update from
        # the solved temperatures: the energy balance is exact either way.
        X = run.excess
        copyto!(X, T)
        implicit_solve!(
            run,
            X,
            (diag, rhs, x) -> launch(run, newton_system!, diag, rhs, x, H, run.exposed, mask, p),
        )
        launch(run, conduct!, Hn, H, X, mask, p, n)
    else
        launch(run, conduct!, Hn, H, T, mask, p, n)
    end
    if p.latent > 0
        launch(run, from_enthalpy!, T, Hn, mask, p)
    else
        copyto!(T, Hn)
    end
end

function phases!(run, sp::Sphere)
    launch(
        run,
        phase_fields!,
        sp.phases...,
        sp.T,
        sp.pressure,
        sp.metal,
        run.mask,
        run.physics.laws,
        run.params.latent,
    )
end

# PG.equilibrate!: iterate pressure and phase inversion of the energy sp.H.
function equilibrate!(run, sp::Sphere)
    F = float_type(run)
    tol = F == Float64 ? 1e-12 : 1e-5
    for _ in 1:15
        tally!(run, :equilibrium, 1)
        interior!(run, sp)
        launch(
            run,
            invert_phases!,
            sp.T,
            run.tmp,
            sp.H,
            sp.pressure,
            sp.metal,
            run.mask,
            run.physics.laws,
            run.params.latent,
        )
        if Float64(maximum(run.tmp)) < tol
            phases!(run, sp)
            return nothing
        end
    end
    F == Float64 && error("pressure and phase equilibrium failed to converge")
    phases!(run, sp) # Float32 may stall near the tolerance: accept the last state.
end

# PG.conduct_phases!: two-material energy, conduction, re-equilibration.
function conduct_phases!(run, sp::Sphere)
    p, mask, n = run.params, run.mask, run.n
    interior!(run, sp)
    phases!(run, sp)
    launch(run, phase_energy!, sp.H, sp.T, sp.phases[3], p.latent)
    if run.implicit
        X = run.excess
        copyto!(X, sp.T)
        implicit_solve!(
            run,
            X,
            (diag, rhs, x) -> launch(
                run,
                newton_phase_system!,
                diag,
                rhs,
                x,
                sp.H,
                sp.pressure,
                sp.metal,
                run.exposed,
                mask,
                p,
                run.physics.laws,
            ),
        )
        launch(run, conduct!, run.tmp2, sp.H, X, mask, p, n)
    else
        launch(run, conduct!, run.tmp2, sp.H, sp.T, mask, p, n)
    end
    copyto!(sp.H, run.tmp2)
    equilibrate!(run, sp)
end

function radiogenic_heat(run, dt=run.dt)
    sum((PG.radiogenic_power(a, b, run.time, dt) for (a, b) in run.physics.radiogenic); init=0.0)
end

function decay!(run, sp::Sphere; energy::Bool, dt=run.dt)
    F = float_type(run)
    for (a, b, half_life, heat) in run.chains
        fraction = F(-expm1(-log(2) * dt / half_life))
        P, D = sp.tracers[a].mass, sp.tracers[b].mass
        if energy
            launch(run, decay_energy!, sp.H, P, D, run.mask, fraction, F(heat))
        else
            launch(run, decay_cells!, sp.T, P, D, run.mask, run.params, fraction, F(heat))
        end
    end
end

# ---------------------------------------------------------------- flow

function solve_projection!(run, x, faces; warm::Bool)
    F = float_type(run)
    launch(run, divergence!, run.tmp, faces..., run.n)
    warm || fill!(x, zero(F))
    iterations = mg_pcg!(
        run.backend,
        run.multigrid,
        x,
        run.tmp,
        run.res,
        run.z,
        run.d,
        run.Ad;
        rtol=F == Float32 ? 1e-5 : 1e-11,
    )
    launch(run, correct!, faces..., run.W..., x, run.n)
    iterations
end

maxabs(U) = maximum(u -> Float64(maximum(abs, u)), U)

# PG.rotating_projection: Neumann series of the Darcy-Coriolis operator.
function deflect!(run, k)
    F = float_type(run)
    U, inc, term = run.U, run.Q, run.E
    scale = maxabs(U)
    scale == 0 && return 0
    run.solver === :jacobi && update!(run.backend, run.multigrid)
    source = U
    for it in 1:100
        launch(run, coriolis!, inc..., source[1], source[2], run.W[1], run.W[2], F(k), run.n)
        tally!(run, :pressure, solve_projection!(run, run.tmp2, inc; warm=false))
        for d in 1:3
            U[d] .+= inc[d]
        end
        maxabs(inc) <= max(1e-11, scale * 1e-6) && return it
        for d in 1:3
            copyto!(term[d], inc[d])
        end
        source = term
    end
    F == Float64 && error("Darcy-Coriolis iteration failed")
    100
end

# Projection of the buoyancy of the planet sphere; returns the advection substeps.
function project_flow!(run; melt=nothing)
    p, n, s = run.params, run.n, run.s
    F = float_type(run)
    use_gravity = !isnothing(run.physics.interior)
    if p.composition > 0
        launch(run, radial_anomaly!, run.excess, s.metal, run.perm, run.starts; ndrange=run.groups)
    end
    Tref = isnothing(run.r) ? s.T : run.r.T
    launch(
        run,
        assemble!,
        run.U...,
        run.W...,
        s.T,
        Tref,
        run.excess,
        s.factor,
        isnothing(melt) ? s.T : melt,
        run.mask,
        p,
        n,
        !isnothing(run.r),
        F(s.centrifugal),
        use_gravity,
        !isnothing(melt),
    )
    if run.solver === :jacobi
        tally!(run, :pressure, project_jacobi!(run))
    else
        update!(run.backend, run.multigrid)
        tally!(run, :pressure, solve_projection!(run, run.pressure, run.U; warm=true))
    end
    if !isnothing(run.physics.spin) && s.coriolis != 0
        tally!(run, :coriolis, deflect!(run, s.coriolis))
    end
    launch(run, outflow!, run.tmp, run.U..., n)
    peak = Float64(maximum(run.tmp))
    isfinite(peak) || error("nonfinite flow")
    peak <= 0.8 * 256 || throw(PG.StepTooLarge("Excessive flow; reduce buoyancy"))
    peak == 0 ? 0 : max(1, ceil(Int, peak / 0.8))
end

# Reference solver: Jacobi-preconditioned CG.
function project_jacobi!(run)
    n = run.n
    F = float_type(run)
    U, W = run.U, run.W
    P, r, z, d, Ad, Dinv = run.pressure, run.res, run.z, run.d, run.Ad, run.Dinv
    launch(run, divergence!, run.tmp, U..., n)
    rhs = run.tmp
    norm_rhs = sqrt(dot(rhs, rhs))
    norm_rhs == 0 && (fill!(P, zero(F)); return 0)
    launch(run, inverse_diagonal!, Dinv, W..., n)
    launch(run, laplace!, Ad, P, W..., n)
    @. r = rhs - Ad
    @. z = Dinv * r
    copyto!(d, z)
    rz = dot(r, z)
    @. Ad = Dinv * rhs
    scale = dot(rhs, Ad)
    tol2 = (F == Float32 ? 1e-5 : 1e-11)^2 * scale
    iterations = 0
    checkpoint = rz
    while rz > tol2 && iterations < 40n
        iterations += 1
        launch(run, laplace!, Ad, d, W..., n)
        dAd = dot(d, Ad)
        dAd > 0 || break
        alpha = rz / dAd
        @. P += alpha * d
        @. r -= alpha * Ad
        @. z = Dinv * r
        next = dot(r, z)
        @. d = z + (next / rz) * d
        rz = next
        # Float32 can stall above the tolerance: stop when 50 iterations gain < 4x.
        if iterations % 50 == 0
            rz > checkpoint / 16 && break
            checkpoint = rz
        end
    end
    launch(run, correct!, U..., W..., P, n)
    iterations
end

function advect_field!(run, Q, substeps)
    launch(run, advect!, run.tmp2, Q, run.U..., run.mask, substeps, run.n, run.limited)
    copyto!(Q, run.tmp2)
end

function advect_all!(run, energy, substeps)
    F = float_type(run)
    for _ in 1:substeps
        advect_field!(run, energy, F(substeps))
        advect_field!(run, run.s.metal, F(substeps))
        for t in run.s.tracers
            advect_field!(run, t.mass, F(substeps))
        end
    end
end

# Single-curve convection: advect enthalpy, metal and tracers.
function convect!(run)
    p, s = run.params, run.s
    substeps = project_flow!(run)
    substeps == 0 && return 0
    if p.latent > 0
        copyto!(run.tmp, s.T)
        launch(run, to_enthalpy!, s.T, run.tmp, run.mask, p)
    end
    advect_all!(run, s.T, substeps)
    if p.latent > 0
        copyto!(run.tmp, s.T)
        launch(run, from_enthalpy!, s.T, run.tmp, run.mask, p)
    end
    substeps
end

# ---------------------------------------------------------------- segregation

function segregate!(run, sp::Sphere)
    p, n = run.params, run.n
    F = float_type(run)
    use_gravity = !isnothing(run.physics.interior)
    bound = if use_gravity
        launch(run, face_gravity_bound!, run.tmp, sp.factor, run.mask, n, F(sp.centrifugal), true)
        Float64(maximum(run.tmp))
    else
        1 - 2 / n
    end
    k = max(1, ceil(Int, (run.config.mixing + run.config.segregation * bound) * 6 - 1e-12))
    run.segregation_substeps = k
    sub = merge(p, (; mixing=p.mixing / k, segregation=p.segregation / k))
    for _ in 1:k
        segregate_once!(run, sp, sub, use_gravity)
    end
end

function segregate_once!(run, sp::Sphere, p, use_gravity; bulk=nothing, release=nothing)
    n, mask = run.n, run.mask
    F = float_type(run)
    Q, E = run.Q, run.E
    use_phases = !isnothing(sp.phases)
    ph = use_phases ? sp.phases : ntuple(_ -> sp.T, 5)
    launch(
        run,
        segregation_faces!,
        Q...,
        E...,
        sp.metal,
        sp.T,
        sp.factor,
        ph[1],
        something(bulk, ph[3]),
        ph[4],
        ph[5],
        mask,
        p,
        n,
        F(sp.centrifugal),
        use_gravity,
        use_phases,
    )
    for t in sp.tracers
        launch(
            run,
            trace_split!,
            run.tmp,
            run.tmp2,
            t.mass,
            sp.metal,
            sp.T,
            ph[2],
            mask,
            p,
            t.metal_ratio,
            t.solid_ratio,
            use_phases,
        )
        launch(run, trace_faces!, run.U..., Q..., run.tmp, run.tmp2, n)
        launch(run, apply_faces!, t.buffer, t.mass, run.U..., n)
        copyto!(t.mass, t.buffer)
    end
    launch(run, apply_faces!, run.tmp, sp.metal, Q..., n)
    copyto!(sp.metal, run.tmp)
    isnothing(release) ||
        launch(run, dissipation!, sp.H, Q..., sp.factor, mask, n, F(sp.centrifugal), release)
    use_phases && launch(run, apply_faces!, sp.H, sp.H, E..., n)
end

# ---------------------------------------------------------------- step

function PG.device_step!(run::DeviceRun; limit::Real=Inf, hottest::Bool=true)
    empty!(run.stats)
    if !isnothing(run.phys)
        result = physical_step!(run, Float64(limit); hottest)
        run.iteration += 1
        operation(() -> KA.synchronize(run.backend), run, :finish)
        return (;
            result...,
            thermal_iterations=get(run.stats, :thermal, 0),
            equilibrium_iterations=get(run.stats, :equilibrium, 0),
            segregation_substeps=run.segregation_substeps,
        )
    end
    F = float_type(run)
    s, r = run.s, run.r
    q = radiogenic_heat(run)
    substeps = if isnothing(run.physics.laws)
        single_curve_step!(run, q)
    else
        melting_step!(run, q)
    end
    run.iteration += 1
    run.time += run.dt
    KA.synchronize(run.backend)
    (;
        substeps,
        pressure_iterations=get(run.stats, :pressure, 0),
        thermal_iterations=get(run.stats, :thermal, 0),
        coriolis_iterations=get(run.stats, :coriolis, 0),
        equilibrium_iterations=get(run.stats, :equilibrium, 0),
        segregation_substeps=run.segregation_substeps,
    )
end

function single_curve_step!(run, q)
    s, r = run.s, run.r
    F = float_type(run)
    thermal!(run, s)
    isnothing(r) || thermal!(run, r)
    interior!(run, s)
    substeps = PG.flows(run.config) || !isnothing(r) ? convect!(run) : 0
    segregate!(run, s)
    if run.physics.reference === :segregating
        interior!(run, r)
        segregate!(run, r)
    end
    if q != 0
        launch(run, deposit_heat!, s.T, s.metal, run.mask, run.params, F(q))
        run.physics.reference === :segregating &&
            launch(run, deposit_heat!, r.T, r.metal, run.mask, run.params, F(q))
    end
    decay!(run, s; energy=false)
    substeps
end

# PG.melting_interval!: phases, flow of energy and metal, segregation, sources.
function melting_step!(run, q)
    s, r = run.s, run.r
    F = float_type(run)
    conduct_phases!(run, s)
    conduct_phases!(run, r)
    substeps = project_flow!(run; melt=s.phases[3])
    if substeps > 0
        advect_all!(run, s.H, substeps)
        equilibrate!(run, s)
    end
    for sp in (r, s)
        segregate!(run, sp)
        q != 0 && launch(run, add_silicate_heat!, sp.H, sp.metal, run.mask, F(q))
        sp === s && decay!(run, s; energy=true)
        equilibrate!(run, sp)
    end
    substeps
end

function PG.device_fetch(run::DeviceRun)
    KA.synchronize(run.backend)
    c = run.config
    host(a) = Float64.(Array(a))
    s = PG.rebuild_state("sphere", run.n, host(run.s.T), host(run.s.metal), run.iteration)
    tracers = map(zip(run.host_tracers, run.s.tracers)) do (h, t)
        out = TraceField(s; metal_ratio=h.metal_ratio, solid_ratio=h.solid_ratio)
        copyto!(out.mass, host(t.mass))
        out
    end
    reference = if isnothing(run.r)
        nothing
    else
        PG.rebuild_state("sphere", run.n, host(run.r.T), host(run.r.metal), run.iteration)
    end
    volatiles = if isnothing(run.phys) || isnothing(run.phys.vol)
        nothing
    else
        v = run.phys.vol
        (;
            names=[x.name for x in run.physics.planet.volatiles],
            atmosphere=copy(v.atmosphere),
            crust_store=copy(v.crust_store),
            concentration=[host(a) for a in v.conc],
            crust=Float64.(Array(v.crust)),
            crust_volume=v.crust_volume,
            ocean_depth=v.ocean_depth,
            surface_temperature=v.surface_temperature,
            ocean=v.ocean,
            weathered=v.weathered,
            escaped=v.escaped,
            regassed=v.regassed,
        )
    end
    surface = if isnothing(run.phys) || isnothing(run.phys.flow)
        nothing
    else
        t = run.phys.flow
        (;
            elevation=copy(t.elevation),
            sea_level=t.level,
            land=t.land,
            speed=t.speed,
            delaminated=t.delaminated,
            felsic=copy(t.felsic),
            stranded=t.stranded,
        )
    end
    (; state=s, tracers, reference, time=run.time, volatiles, surface)
end
