using Test, Metal
import KernelAbstractions
include("case.jl")
@testset "Apple GPU pressure and coupled physics" begin
    @test Metal.functional()
    @test !isnothing(Base.get_extension(PlanetGenesis, :PlanetGenesisMetalExt))
    for n in (15, 16, 32)
        a, kw = scenario(n)
        s, r, c, model, spin, laws = a
        s.temperature[:, :, n ÷ 2] .= 0.1
        # Disconnected regions, odd/even grids and nonuniform face weights.
        rot = rotating_interior(s, c, model, spin)
        melt = phase_fields(s, c, rot.fields.pressure, laws).bulk
        x = pressure_projection(s, c; reference=r.temperature, interior=rot, melt)
        y = pressure_projection(
            s, c; reference=r.temperature, interior=rot, melt, backend=MetalBackend()
        )
        @test y.divergence <= 1e-9
        @test maximum(d -> maximum(abs, x.fluxes[d] .- y.fluxes[d]), 1:3) < 1e-8
        @test all(iszero, y.fluxes[3][:, :, n ÷ 2])
        s.temperature .= c.initial_temperature
        @test all(iszero, pressure_projection(s, c; backend=MetalBackend()).fluxes)
    end
    a, kw = scenario(16)
    b = deepcopy(a)
    m = sum(b[1].metal)
    for i in 1:10
        step_melting!(a...; kw...)
        step_melting!(b...; kw..., backend=MetalBackend())
    end
    @test maximum(abs, a[1].temperature .- b[1].temperature) < 1e-8
    @test maximum(abs, a[1].metal .- b[1].metal) < 1e-8
    @test abs(sum(b[1].metal) - m) < 1e-9
    s, _, c = scenario(16)[1]
    z = deepcopy(s)
    simulate!(s, c; steps=3, backend=CPU())
    simulate!(z, c; steps=3, backend=MetalBackend())
    @test maximum(abs, s.temperature .- z.temperature) < 1e-8
    @test maximum(abs, s.metal .- z.metal) < 1e-8
    @test_throws ArgumentError simulate!(initialize(c), c; steps=1, backend=MetalBackend())
end

# Device-resident direct model: Float64 on the KernelAbstractions CPU backend
# must match the host implementation; Float32 on Metal must stay close.
@testset "Device-resident direct model" begin
    c = Config(;
        resolution=16,
        thermal_diffusion=0.1,
        boundary_cooling=0.1,
        segregation=0.08,
        latent_heat=0.3,
        buoyancy=2,
        mobility_floor=0.1,
        compositional_buoyancy=4.0,
    )
    function chains(s)
        p = TraceField(s; abundance=1e-3, metal_ratio=20.0)
        d = TraceField(s; abundance=0.0, metal_ratio=20.0)
        q = TraceField(s; abundance=1e-3, metal_ratio=0.01, solid_ratio=0.3)
        e = TraceField(s; abundance=0.0, metal_ratio=0.01)
        (DecayChain(p, d; half_life=40, heat=5.0), DecayChain(q, e; half_life=20, heat=2.0))
    end
    host_tracers(ch) = [ch[1].parent, ch[1].daughter, ch[2].parent, ch[2].daughter]
    for (backend, F, tol) in
        ((KernelAbstractions.CPU(), Float64, 1e-8), (MetalBackend(), Float32, 1e-3))
        for reference in (false, true)
            s = initialize_volume(c)
            ch = chains(s)
            r = conduction_reference(c)
            t = initialize_volume(c)
            run = device_run(backend, t, c, chains(t)...; eltype=F, reference)
            for _ in 1:10
                step_decaying!(s, c, ch...; reference=reference ? r : nothing)
                device_step!(run)
            end
            f = device_fetch(run)
            @test f.state.iteration == s.iteration == 10
            @test maximum(abs, f.state.temperature - s.temperature) < tol
            @test maximum(abs, f.state.metal - s.metal) < tol
            for (a, b) in zip(f.tracers, host_tracers(ch))
                @test maximum(abs, a.mass - b.mass) < tol * 1e-3
            end
            @test abs(sum(f.state.metal) / sum(s.metal) - 1) < (F == Float64 ? 1e-12 : 1e-6)
            reference && @test maximum(abs, f.reference.temperature - r.temperature) < tol
        end
    end
    # Limited advection: conservative, bounded, and a neutral tracer stays uniform.
    s = initialize_volume(c)
    n0 = TraceField(s)
    neutral = DecayChain(n0, TraceField(s; abundance=0.0); half_life=1e30, heat=0.0)
    run = device_run(KernelAbstractions.CPU(), s, c, neutral; eltype=Float64, advection=:limited)
    for _ in 1:20
        device_step!(run)
    end
    f = device_fetch(run)
    @test abs(sum(f.state.metal) / sum(s.metal) - 1) < 1e-12
    @test 0 <= minimum(f.state.metal[s.mask]) && maximum(f.state.metal) <= 1
    @test maximum(abs, f.tracers[1].mass[s.mask] ./ 1e-6 .- 1) < 1e-8
    @test f.state.metal != initialize_volume(c).metal
    @test_throws ArgumentError device_run(KernelAbstractions.CPU(), s, c; advection=:weno)
end

@testset "Multigrid projection and implicit conduction" begin
    cpu = KernelAbstractions.CPU()
    c = Config(;
        resolution=16,
        thermal_diffusion=0.1,
        boundary_cooling=0.1,
        segregation=0.08,
        latent_heat=0.3,
        buoyancy=2,
        mobility_floor=0.1,
        compositional_buoyancy=4.0,
    )
    # Multigrid matches Jacobi CG on odd/even grids with a solid barrier.
    for n in (15, 16)
        cc = Config(; (k => getfield(c, k) for k in fieldnames(Config))..., resolution=n)
        s = initialize_volume(cc)
        s.temperature[:, :, n ÷ 2] .= 0.1
        a = device_run(cpu, deepcopy(s), cc; eltype=Float64, solver=:jacobi)
        b = device_run(cpu, deepcopy(s), cc; eltype=Float64, solver=:multigrid)
        x = y = nothing
        for _ in 1:5
            x = device_step!(a)
            y = device_step!(b)
        end
        @test y.pressure_iterations < x.pressure_iterations / 3
        fa, fb = device_fetch(a), device_fetch(b)
        @test maximum(abs, fa.state.temperature - fb.state.temperature) < 1e-9
        @test maximum(abs, fa.state.metal - fb.state.metal) < 1e-9
    end
    # Insulated sphere: implicit conduction with latent heat conserves enthalpy
    # exactly, even with coefficients far above the explicit limit.
    insulated = Config(;
        resolution=16,
        thermal_diffusion=2.0,
        boundary_cooling=0.0,
        segregation=0.0,
        mixing=0.0,
        latent_heat=0.3,
        initial_noise=0.02,
    )
    s = initialize_volume(c)
    s.temperature[s.mask] .= 0.2 .+ 0.8 .* s.radius[s.mask]
    h0 = PlanetGenesis.thermal_content(s, insulated)
    run = device_run(cpu, deepcopy(s), insulated; eltype=Float64, conduction=:implicit)
    for _ in 1:10
        device_step!(run)
    end
    f = device_fetch(run).state
    @test PlanetGenesis.thermal_content(f, insulated) ≈ h0 rtol = 1e-12
    @test 0.2 - 1e-12 <= minimum(f.temperature[f.mask]) && maximum(f.temperature[f.mask]) <= 1
    @test_throws ArgumentError device_run(cpu, s, insulated; eltype=Float64)
    # Large steps: cooling stays monotone and bounded; subcycled segregation
    # conserves metal and keeps fractions in [0, 1].
    big = Config(;
        resolution=16,
        thermal_diffusion=2.0,
        boundary_cooling=2.0,
        segregation=0.5,
        mixing=0.05,
        latent_heat=0.3,
    )
    s = initialize_volume(c)
    run = device_run(cpu, deepcopy(s), big; eltype=Float64, conduction=:implicit)
    previous = PlanetGenesis.thermal_content(s, big)
    monotone = true
    for _ in 1:10
        device_step!(run)
        h = PlanetGenesis.thermal_content(device_fetch(run).state, big)
        monotone &= h <= previous + 1e-12
        previous = h
    end
    f = device_fetch(run).state
    @test monotone
    @test minimum(f.temperature[f.mask]) >= big.exterior_temperature - 1e-12
    @test maximum(f.temperature) <= 1.03
    @test run.segregation_substeps == 3
    @test sum(f.metal) ≈ sum(s.metal) rtol = 1e-12
    @test 0 <= minimum(f.metal[f.mask]) && maximum(f.metal) <= 1
end

# Unified step: each host model is one combination of options.
@testset "Unified device step" begin
    cpu = KernelAbstractions.CPU()
    c = Config(; resolution=16, segregation=0.08, latent_heat=0.3, buoyancy=2, mobility_floor=0.1)
    model = InteriorModel()
    laws = MeltModel(MeltCurve(0.43, 0.61, 0.36, 0.8, 0.05), MeltCurve(0.35, 0.65, 0.20, 2, 0.005))
    heat = (; initial_power=2e-3, half_life=20.0)
    spin = initialize_rotation(initialize_volume(c), c, model; omega=0.15, drag_time=0.5)
    cases = (
        ((s, r) -> step_radiogenic!(s, r, c; heat...), (; radiogenic=heat)),
        ((s, r) -> step_interior!(s, r, c, model; heat...), (; interior=model, radiogenic=heat)),
        (
            (s, r) -> step_rotating!(s, r, c, model, spin; heat...),
            (; interior=model, rotation=spin, radiogenic=heat),
        ),
        (
            (s, r) -> step_melting!(s, r, c, model, spin, laws; heat...),
            (; interior=model, rotation=spin, melting=laws, radiogenic=heat),
        ),
    )
    for (host, options) in cases
        s, r = initialize_volume(c), conduction_reference(c)
        run = device_run(cpu, deepcopy(s), c; eltype=Float64, reference=deepcopy(r), options...)
        for _ in 1:8
            host(s, r)
            device_step!(run)
        end
        f = device_fetch(run)
        @test f.state.iteration == s.iteration == 8
        @test maximum(abs, f.state.temperature - s.temperature) < 1e-10
        @test maximum(abs, f.state.metal - s.metal) < 1e-10
        @test maximum(abs, f.reference.temperature - r.temperature) < 1e-10
        @test maximum(abs, f.reference.metal - r.metal) < 1e-10
    end
    # Float32 on Metal follows the melting model with rotation.
    s, r = initialize_volume(c), conduction_reference(c)
    run = device_run(MetalBackend(), deepcopy(s), c; reference=deepcopy(r), last(cases)[2]...)
    for _ in 1:8
        step_melting!(s, r, c, model, spin, laws; heat...)
        device_step!(run)
    end
    f = device_fetch(run)
    @test maximum(abs, f.state.temperature - s.temperature) < 1e-3
    @test abs(sum(f.state.metal) / sum(s.metal) - 1) < 1e-6
    s = initialize_volume(c)
    @test_throws ArgumentError device_run(cpu, s, c; rotation=spin)
    @test_throws ArgumentError device_run(cpu, s, c; interior=model, melting=laws)
end

# Calibrated mode: energy and metal budgets on the KernelAbstractions CPU
# backend in Float64. The energy is the two-material phase energy.
@testset "Physical mode budgets" begin
    cpu = KernelAbstractions.CPU()
    function energy(p, c, s)
        fields = interior_fields(s, c, physical_interior(p))
        sum(phase_energy(s, c, phase_fields(s, c, fields.pressure, physical_melting(p)))[s.mask])
    end
    # Closed planet: no surface loss, no heat sources, no segregation.
    closed = PhysicalPlanet(;
        emissivity=0.0, climate=nothing, isotopes=Isotope[], droplet_radius=0.0, diapir_radius=0.0
    )
    c = physical_config(closed, 16)
    s = physical_state(closed, c)
    run = device_run(cpu, s, c; eltype=Float64, physical=closed)
    e0 = energy(closed, c, device_fetch(run).state)
    for _ in 1:15
        device_step!(run)
    end
    f = device_fetch(run).state
    @test energy(closed, c, f) ≈ e0 rtol = 1e-9
    @test sum(f.metal) ≈ sum(s.metal) rtol = 1e-12 # stirred by the mantle flow, not segregated
    @test run.time > 15 # the adaptive step grew
    # Radiogenic heat only: the energy gain is the integral of the sources.
    hot = PhysicalPlanet(; emissivity=0.0, climate=nothing, droplet_radius=0.0, diapir_radius=0.0)
    run = device_run(cpu, s, c; eltype=Float64, physical=hot)
    e0 = energy(hot, c, device_fetch(run).state)
    for _ in 1:10
        device_step!(run)
    end
    silicate = sum(1 .- s.metal[s.mask])
    gain = sum(
        a * (-expm1(-log(2) * run.time / b)) / (log(2) / b) for (a, b) in physical_isotopes(hot)
    )
    # Totals are ~1e4: compare the gain to rounding of the totals.
    @test abs(energy(hot, c, device_fetch(run).state) - e0 - gain * silicate) < 1e-12 * abs(e0)
    # Surface loss: the reported heat flow integrates to the energy lost.
    cooling = PhysicalPlanet(; isotopes=Isotope[], droplet_radius=0.0, diapir_radius=0.0)
    run = device_run(cpu, s, c; eltype=Float64, physical=cooling)
    e0 = energy(cooling, c, device_fetch(run).state)
    lost = 0.0
    for _ in 1:10
        r = device_step!(run)
        lost += r.heat_flow * r.dt * SECONDS_PER_YEAR
    end
    q =
        cooling.mean_density *
        cooling.heat_capacity *
        cooling.temperature_scale *
        (2cooling.radius / 16)^3
    @test (e0 - energy(cooling, c, device_fetch(run).state)) * q ≈ lost rtol = 1e-8
    @test lost > 0
    # Core formation: metal is conserved, moves inward and releases heat.
    p = PhysicalPlanet(; emissivity=0.0, climate=nothing, isotopes=Isotope[])
    run = device_run(cpu, s, c; eltype=Float64, physical=p)
    e0 = energy(p, c, device_fetch(run).state)
    for _ in 1:20
        device_step!(run)
    end
    f = device_fetch(run).state
    @test sum(f.metal) ≈ sum(s.metal) rtol = 1e-12
    @test 0 <= minimum(f.metal[f.mask]) && maximum(f.metal) <= 1 + 1e-12
    @test diagnostics(f).mean_metal_radius < diagnostics(s).mean_metal_radius - 0.1
    @test energy(p, c, f) > e0
    # Float32 on Metal follows the same core formation.
    run = device_run(MetalBackend(), s, c; physical=p)
    for _ in 1:20
        device_step!(run)
    end
    g = device_fetch(run).state
    @test abs(sum(g.metal) / sum(s.metal) - 1) < 1e-5
    @test abs(diagnostics(g).mean_metal_radius - diagnostics(f).mean_metal_radius) < 0.02
    @test_throws ArgumentError device_run(cpu, s, c; physical=p, interior=InteriorModel())
end

@testset "Volatiles and crust" begin
    cpu = KernelAbstractions.CPU()
    p = PhysicalPlanet()
    c = physical_config(p, 16)
    s = physical_state(p, c)
    run = device_run(cpu, s, c; eltype=Float64, physical=p)
    cell = p.silicate_density * (2p.radius / 16)^3
    budget(v, mask) =
        [sum(x[mask]) * cell for x in v.concentration] .+ v.atmosphere .+ v.crust_store .+ [name == "H2O" ? v.escaped : 0.0 for name in v.names] # lost to space
    f = device_fetch(run)
    initial = budget(f.volatiles, f.state.mask)
    @test initial ≈ [x.initial for x in p.volatiles] .* sum(1 .- s.metal[s.mask]) * cell
    ocean = true
    while run.time < 3e7
        device_step!(run)
        ocean &= run.time < 1e3 ? device_fetch(run).volatiles.ocean_depth > 0 : true
    end
    f = device_fetch(run)
    v = f.volatiles
    @test ocean # the surface stays molten at first
    @test v.ocean_depth == 0 # then the magma ocean is gone
    @test budget(v, f.state.mask) ≈ initial rtol = 1e-8 # bisection tolerance per step
    @test all(>(0), v.atmosphere) # degassed
    @test v.crust_volume > 0
    @test 150 < v.surface_temperature < 3000 # from the climate balance
    @test v.ocean >= 0
    # The crust map plus the delaminated crust is the extracted volume.
    nlat, nlon = size(v.crust)
    area = [
        p.radius^2 * (2π / nlon) * (sin(-π / 2 + j * π / nlat) - sin(-π / 2 + (j - 1) * π / nlat))
        for j in 1:nlat
    ]
    @test sum(v.crust .* area) + f.surface.delaminated ≈ v.crust_volume rtol = 1e-8
end

@testset "Mantle convection and surface" begin
    cpu = KernelAbstractions.CPU()
    function energy(p, c, s)
        fields = interior_fields(s, c, physical_interior(p))
        sum(phase_energy(s, c, phase_fields(s, c, fields.pressure, physical_melting(p)))[s.mask])
    end
    # Closed planet with a lateral thermal anomaly: the Darcy flow moves
    # energy, metal and volatiles without creating or destroying them.
    closed = PhysicalPlanet(;
        emissivity=0.0, climate=nothing, isotopes=Isotope[], droplet_radius=0.0, diapir_radius=0.0
    )
    c = physical_config(closed, 16)
    s = physical_state(closed, c)
    n = 16
    for i in 1:n, j in 1:n, k in 1:n
        x = (2i - 1 - n) / n
        s.mask[i, j, k] && x > 0.3 && (s.temperature[i, j, k] += 0.05)
    end
    run = device_run(cpu, s, c; eltype=Float64, physical=closed)
    f0 = device_fetch(run)
    e0 = energy(closed, c, f0.state)
    cell = closed.silicate_density * (2closed.radius / 16)^3
    budget(v) =
        [sum(x) for x in v.concentration] .* cell .+ v.atmosphere .+ v.crust_store .+
        [name == "H2O" ? v.escaped : 0.0 for name in v.names]
    mass0 = budget(f0.volatiles)
    moved = 0
    for _ in 1:10
        device_step!(run)
        moved += run.phys.flow.substeps
    end
    f = device_fetch(run)
    @test moved > 0 # the mantle convects
    @test run.phys.flow.peak > 0
    @test energy(closed, c, f.state) ≈ e0 rtol = 1e-9
    @test sum(f.state.metal) ≈ sum(s.metal) rtol = 1e-12
    @test budget(f.volatiles) ≈ mass0 rtol = 1e-8
    # Earth-like planet: after the magma ocean the surface has relief, the
    # ocean fills the low ground and crust never exceeds the eclogite limit.
    p = PhysicalPlanet()
    c = physical_config(p, 16)
    run = device_run(cpu, physical_state(p, c), c; eltype=Float64, physical=p)
    while run.time < 3e7
        device_step!(run)
    end
    f = device_fetch(run)
    sf = f.surface
    @test f.volatiles.ocean > 0
    @test 0 < sf.land < 1
    @test maximum(sf.elevation) > sf.sea_level > minimum(sf.elevation)
    @test maximum(f.volatiles.crust) <= p.surface.max_crust * (1 + 1e-6)
    @test sf.speed > 0
end

# Resolution comparison (issue #1): the control reproduces 6a66ddc at the
# comparison ages, and every variant gives finite outputs at every age.
include("resolutions.jl")
@testset "Output ages cut the step, not the adaptive sequence" begin
    p = PhysicalPlanet()
    c = physical_config(p, 16; seed=42)
    run = device_run(MetalBackend(), physical_state(p, c), c; physical=p, dt=1.0)
    for _ in 1:20
        r = device_step!(run)
        @test !r.truncated && r.candidate == run.dt
    end
    candidate = run.dt
    t0 = run.time
    r = device_step!(run; limit=0.3candidate) # an output age inside this step
    @test r.truncated
    @test r.dt == 0.3candidate
    @test run.time == t0 + 0.3candidate # lands on the age
    @test run.dt == candidate # the candidate is not shrunk by the cut
    r = device_step!(run)
    @test !r.truncated && r.dt == candidate # the sequence resumes
    @test r.limiter in (:temperature, :metal, :flow, :growth, :dt_max, :dt_min)
    # A limit beyond the candidate does not cut the step.
    r = device_step!(run; limit=10run.dt)
    @test !r.truncated
end

@testset "Resolution comparison at 16³" begin
    lines = filter(
        l -> !startswith(l, '#'),
        readlines(joinpath(@__DIR__, "reference", "control16_6a66ddc.csv")),
    )
    header = split(lines[1], ',')
    reference = [Dict(zip(header, split(l, ','))) for l in lines[2:end]]
    # Physical outputs that must reproduce. Tolerance: rtol 1e-5, ~100 Float32
    # ulps, room for reassociated reductions but 3 orders below the spread
    # between seeds (crust 58.7 vs 60.1 km, land 0.24 vs 0.20); absolute
    # floor for quantities that start at zero (crust before the surface forms).
    physical = [
        "heat_flow_TW",
        "mean_T",
        "cmb_T",
        "mantle_melt",
        "liquid_core",
        "magma_ocean_depth",
        "crust_mean_km",
        "crust_max_km",
        "land_fraction",
        "highest_km",
        "deepest_km",
        "ocean_km",
        "H2O_bar",
        "CO2_bar",
        "regassed_ocean_km",
        "escaped_ocean_km",
    ]
    for seed in (42, 7)
        rows = compare_case(16, seed, "control")
        ref = filter(r -> r["seed"] == string(seed), reference)
        @test length(rows) == length(COMPARISON_AGES) == length(ref) # no missing output
        @test [r.years for r in rows] ≈ COMPARISON_AGES rtol = 1e-9 # outputs on the ages
        # Every number finite (denudation_time is Inf: switched off).
        numbers(r) = (x for (k, x) in pairs(r) if x isa Real && k !== :denudation_time)
        @test all(r -> all(isfinite, numbers(r)), rows)
        # Each interval ends on its age: one cut step at most, and every
        # step counted under exactly one limiter.
        @test all(r -> r.steps_truncated <= 1, rows)
        counted = [
            r.steps_temperature +
            r.steps_metal +
            r.steps_flow +
            r.steps_growth +
            r.steps_dt_max +
            r.steps_dt_min +
            r.steps_truncated for r in rows
        ]
        @test sum(counted) == rows[end].steps == sum(r -> r.interval_steps, rows)
        @test all(r -> r.heat_flow_mean_TW > 0 && r.mean_dt > 0, rows)
        @test all(r -> r.collapse_stranded_km3 == 0, rows)
        for (row, r) in zip(rows, ref), k in physical
            x, y = getfield(row, Symbol(k)), parse(Float64, r[k])
            ok = isapprox(x, y; rtol=1e-5, atol=1e-9)
            ok || @info "control differs from 6a66ddc" seed row.age k x y
            @test ok
        end
        @test all(
            abs(row.steps - parse(Int, r["steps"])) <= 0.01 * row.steps for
            (row, r) in zip(rows, ref)
        )
    end
    rows = compare_case(16, 42, "all")
    @test [r.years for r in rows] ≈ COMPARISON_AGES rtol = 1e-9
    @test all(
        r -> all(isfinite, (r.heat_flow_TW, r.crust_mean_km, r.land_fraction, r.ocean_km)), rows
    )
    @test rows[end].collapse_method === :sweep && !rows[end].eddy_where_resolved
end

# ---- F1 (#1): resumos e campanha

@testset "Summary flags and effect sizes" begin
    dir = mktempdir()
    # Synthetic comparison: three grids, two seeds; the crust jumps on the
    # middle grid (shrinking but opposite changes), the flow converges.
    crust = Dict(32 => 10.0, 48 => 30.0, 64 => 25.0)
    flow = Dict(32 => 100.0, 48 => 90.0, 64 => 88.0)
    open(joinpath(dir, "comparison.csv"), "w") do io
        println(io, join(COLUMNS, ','))
        for n in (32, 48, 64), seed in (1, 2), variant in ("control", "short_step")
            variant == "short_step" && n != 32 && continue
            bump = (seed == 2 ? 0.1 : 0.0) + (variant == "short_step" ? 0.5 : 0.0)
            row = Dict(k => "0" for k in COLUMNS)
            row["resolution"], row["seed"], row["variant"], row["age"] = string(n),
            string(seed), variant,
            "1.0e8"
            row["crust_mean_km"] = string(crust[n] + bump)
            row["heat_flow_mean_TW"] = string(flow[n] + bump)
            println(io, join((row[k] for k in COLUMNS), ','))
        end
    end
    summarize_comparison(dir)
    effect_sizes(dir)
    lines = readlines(joinpath(dir, "summary.csv"))
    header = split(lines[1], ',')
    rows = [Dict(zip(header, split(l, ','))) for l in lines[2:end]]
    get_(v, m) = only(r for r in rows if r["variant"] == v && r["metric"] == m)
    c = get_("control", "crust_mean_km")
    @test c["change_shrinks"] == "true" && c["same_direction"] == "false"
    @test c["converging"] == "false" # the middle grid is an outlier
    f = get_("control", "heat_flow_mean_TW")
    @test f["converging"] == "true"
    @test f["last_within_target"] == "true" # 2/88 < 5%
    @test c["last_within_target"] == "false"
    @test c["last_within_two_se"] in ("true", "false") # a flag, not a number
    lines = readlines(joinpath(dir, "effect_sizes.csv"))
    header = split(lines[1], ',')
    e = [Dict(zip(header, split(l, ','))) for l in lines[2:end]]
    ec = only(r for r in e if r["metric"] == "crust_mean_km")
    @test parse(Float64, ec["step_rel"]) ≈ 0.5 / 10.05
    @test parse(Float64, ec["grid_rel_32_48"]) ≈ 20 / 10.05
    @test parse(Float64, ec["grid_rel_48_64"]) ≈ 5 / 10.05
end

@testset "Campaign records, resume, extension and failures" begin
    dir = mktempdir()
    ages = [1e3, 1e5]
    calls = String[]
    # A stand-in for the case process: rows and record as a real case writes them.
    function fake(dir, n, seed, variant; fail=false)
        push!(calls, case_name(n, seed, variant))
        fail && return false
        rows = map(ages) do age
            values = Dict{Symbol,Any}(Symbol(k) => 0 for k in COLUMNS)
            values[:resolution], values[:seed], values[:variant], values[:age] = n,
            seed, variant,
            age
            NamedTuple{Tuple(Symbol.(COLUMNS))}(Tuple(values[Symbol(k)] for k in COLUMNS))
        end
        write_case(dir, n, seed, variant, ages, rows; wall=1.0)
        true
    end
    @test isempty(run_campaign(dir, [16], [1, 2], ["control"], ages; runner=fake))
    @test calls == ["16_1_control", "16_2_control"]
    for name in calls
        @test isfile(joinpath(dir, "cases", name * ".csv"))
        r = TOML.parsefile(joinpath(dir, "cases", name * ".toml"))
        @test r["variant"] == "control" && r["ages"] == ages && haskey(r, "commit")
    end
    info = TOML.parsefile(joinpath(dir, "parameters.toml"))
    @test length(info["batches"]) == 1 && info["batches"][1]["resolutions"] == [16]
    # Resume: nothing runs again.
    empty!(calls)
    @test isempty(run_campaign(dir, [16], [1, 2], ["control"], ages; runner=fake))
    @test isempty(calls)
    # Extension: a new grid and a new variant run; the finished cases do not.
    @test isempty(run_campaign(dir, [16, 20], [1], ["control", "collapse"], ages; runner=fake))
    @test sort(calls) == ["16_1_collapse", "20_1_collapse", "20_1_control"]
    info = TOML.parsefile(joinpath(dir, "parameters.toml"))
    @test length(info["batches"]) == 3
    @test info["variants"]["collapse"] == Dict("collapse_method" => "sweep")
    @test length(readlines(joinpath(dir, "comparison.csv"))) == 1 + 5length(ages)
    # Divergent configurations are refused.
    @test_throws ErrorException run_campaign(dir, [16], [1], ["control"], [1e3]; runner=fake)
    info["variants"]["collapse"] = Dict("collapse_method" => "relax")
    open(io -> TOML.print(io, info), joinpath(dir, "parameters.toml"), "w")
    @test_throws ErrorException run_campaign(dir, [16], [1], ["collapse"], ages; runner=fake)
    info["variants"]["collapse"] = Dict("collapse_method" => "sweep")
    open(io -> TOML.print(io, info), joinpath(dir, "parameters.toml"), "w")
    r = TOML.parsefile(joinpath(dir, "cases", "16_2_control.toml"))
    r["ages"] = [1e3]
    open(io -> TOML.print(io, r), joinpath(dir, "cases", "16_2_control.toml"), "w")
    @test_throws ErrorException run_campaign(dir, [16], [2], ["control"], ages; runner=fake)
    # A case without a record (before records existed) is reused as legacy.
    rm(joinpath(dir, "cases", "16_2_control.toml"))
    @test check_case(dir, 16, 2, "control", ages) === :legacy
    # Failures are reported at the end and the other cases still run.
    empty!(calls)
    failed = run_campaign(
        dir, [24], [1, 2], ["control"], ages; runner=(d, n, s, v) -> fake(d, n, s, v; fail=s == 1)
    )
    @test failed == ["24_1_control"]
    @test calls == ["24_1_control", "24_2_control"]
    @test !isfile(joinpath(dir, "cases", "24_1_control.csv"))
end

# ---- G1 (#4): sonda, hottest sob demanda e sobrecarga

@testset "Probe and hottest on demand leave the physics unchanged" begin
    p = PhysicalPlanet()
    c = physical_config(p, 16; seed=42)
    # Same planet three ways; past 1e4 yr the surface operations run too.
    function trace(; probe=nothing, hottest=true)
        run = device_run(MetalBackend(), physical_state(p, c), c; physical=p, dt=1.0)
        isnothing(probe) || device_probe!(run, probe)
        steps = []
        while run.time < 1e5 * (1 - 1e-9)
            r = device_step!(run; limit=1e5 - run.time, hottest)
            push!(steps, (r.dt, r.limiter, r.truncated, r.heat_flow))
            @test isnothing(r.hottest) == !hottest
        end
        f = device_fetch(run)
        v = f.volatiles
        steps,
        (f.state.temperature, f.state.metal, v.crust, v.atmosphere, v.ocean, f.surface.elevation)
    end
    plain = trace()
    seen = Tuple{Symbol,Symbol}[]
    probe = Probe()
    push!(probe.hooks, (run, op, stage) -> push!(seen, (op, stage)))
    probed = trace(; probe)
    quiet = trace(; hottest=false)
    # Bit for bit: the same steps and the same fields.
    @test probed[1] == plain[1]
    @test quiet[1] == plain[1]
    @test all(a == b for (a, b) in zip(probed[2], plain[2]))
    @test all(a == b for (a, b) in zip(quiet[2], plain[2]))
    table = probe_table(probe)
    names = Set(r.operation for r in table)
    for op in ("energy", "equilibrate", "segregation", "volatiles", "surface", "hottest", "finish")
        @test op in names
    end
    @test "surface.collapse" in names && "surface.download" in names
    steps = length(plain[1])
    @test only(r.calls for r in table if r.operation == "energy") == steps
    @test only(r.calls for r in table if r.operation == "equilibrate") == 2steps
    @test all(r -> r.host_seconds >= 0 && r.wait_seconds >= 0, table)
    # Every hook call comes in a before/after pair around its operation.
    @test count(x -> x[2] === :before, seen) == count(x -> x[2] === :after, seen)
    @test seen[1] == (:copy_old, :before) && seen[2] == (:copy_old, :after)
    i = findfirst(==((Symbol("surface.download"), :before)), seen)
    @test seen[i - 1] == (:surface, :before) # nested inside its parent
    probe_reset!(probe)
    @test isempty(probe_table(probe))
    # Hooks without timing.
    calls = Ref(0)
    silent = Probe(; timing=false)
    push!(silent.hooks, (run, op, stage) -> (calls[] += 1))
    run = device_run(MetalBackend(), physical_state(p, c), c; physical=p, dt=1.0)
    device_probe!(run, silent)
    device_step!(run)
    @test calls[] > 0 && isempty(probe_table(silent))
    device_probe!(run, nothing)
    device_step!(run)
end

@testset "Overhead comparison warms and advances every mode" begin
    include(joinpath(@__DIR__, "profile.jl"))
    # An age below the warm-up span: each mode still warms on its own state.
    rows = overhead(mktempdir(), 16, 42, "control", 500.0, 2)
    @test length(rows) == 2length(MODES)
    @test Set(r.mode for r in rows) == Set(m.name for m in MODES)
    @test all(r -> r.warm_steps > 0 && r.steps > 0 && r.wall_seconds > 0, rows)
    @test all(r -> r.identical, rows)
    @test rows[1].mode != rows[length(MODES) + 1].mode # order rotates
    @test allequal([r.steps for r in rows])
end

# ---- F2 (#2): balanços por operação
# Tolerances: on the KernelAbstractions CPU backend in Float64 a conservative
# operation changes a total of ~1e31 J (or ~1e21 m³) by rounding of the
# per-cell updates, ~1e-16 per cell and ~1e-13 of the total over hundreds of
# steps; 1e-9 leaves room while any missing term (a surface loss of ~1e-5 of
# the energy per step, a sunk crust volume) is orders of magnitude larger.
# Volatiles have the bisection tolerance of the equilibrium (1e-8, as in the
# volatile budget test above).

@testset "Ledger: closed planet with a core" begin
    cpu = KernelAbstractions.CPU()
    closed = PhysicalPlanet(;
        emissivity=0.0, climate=nothing, isotopes=Isotope[], droplet_radius=0.0, diapir_radius=0.0
    )
    c = physical_config(closed, 16)
    s = physical_state(closed, c)
    # A metal core, hotter than the mantle, so heat crosses the boundary.
    core = s.mask .& (s.radius .< 0.5)
    s.metal[s.mask] .= ifelse.(core[s.mask], 1.0, 0.0)
    s.temperature[core] .+= 0.1
    run = device_run(cpu, s, c; eltype=Float64, physical=closed)
    L = device_balance!(run)
    for _ in 1:12
        device_step!(run)
    end
    total = L.scratch[:first][:energy]
    @test length(L.steps) == 12
    # No segregation here: every energy row, segregation included, closes.
    @test all(
        r -> abs(r.residual) < 1e-9 * total, filter(r -> r.quantity == "energy", balance_table(L))
    )
    # The core–mantle transfer, from each side, with opposite signs. Each
    # cell stores H ~ 1 to ~1e-16: a step's change of a region is known to
    # ~1e-16 of the total energy per cell, so the comparisons are in joules
    # against 1e-13 of the total (4096 cells), not relative to the flux.
    for st in L.steps
        seconds = st.dt * PlanetGenesis.SECONDS_PER_YEAR
        close(a, b) = abs(a - b) * seconds < 1e-13 * total
        @test st.core_out_W > 0
        @test close(st.mantle_in_W, st.core_out_W)
        @test close(st.conduct_core_W, -st.core_out_W)
        # Closed: the mantle gains what the core loses, and the total cancels.
        @test close(st.conduct_mantle_W, st.core_out_W)
        @test close(st.conduct_core_W + st.conduct_mantle_W, 0.0)
        @test abs(st.residual_J) < 1e-13 * total
    end
    @test L.change[:energy][:energy_core] < 0 # the core cooled
    @test all(st -> 0 < st.core_conductive_W < st.core_out_W, L.steps) # eddies add to it
    # Without eddy transport the transfer is molecular conduction alone.
    still = PhysicalPlanet(;
        emissivity=0.0,
        climate=nothing,
        isotopes=Isotope[],
        droplet_radius=0.0,
        diapir_radius=0.0,
        eddy_cap=0.0,
    )
    run = device_run(cpu, s, c; eltype=Float64, physical=still)
    L = device_balance!(run)
    for _ in 1:5
        device_step!(run)
    end
    @test all(st -> st.core_conductive_W ≈ st.core_out_W, L.steps)
end

@testset "Ledger: Earth-like budgets and no double counting" begin
    cpu = KernelAbstractions.CPU()
    p = PhysicalPlanet()
    c = physical_config(p, 16)
    run = device_run(cpu, physical_state(p, c), c; eltype=Float64, physical=p)
    L = device_balance!(run)
    while run.time < 1e7
        device_step!(run)
    end
    table = balance_table(L)
    get_row(op, q) = only(r for r in table if r.operation == op && r.quantity == q)
    E = L.scratch[:first][:energy]
    # Energy: every operation with known sources closes (segregation is joint).
    for r in table
        r.quantity == "energy" && !isnan(r.residual) && @test abs(r.residual) < 1e-9 * E
    end
    @test isnan(get_row("segregation", "energy").residual)
    @test get_row("energy.conduct", "energy").explained < 0 # surface loss
    @test get_row("radiogenic", "energy").explained > 0
    # Metal and volatiles are conserved by every operation (escape is a
    # reservoir of the water inventory).
    for r in table
        r.quantity == "metal" && @test abs(r.relative) < 1e-12
        r.quantity in ("H2O", "CO2", "N2") && @test abs(r.relative) < 1e-8
    end
    # The crust inventory: map + sunk - produced, per operation.
    for r in table
        r.quantity == "crust_inventory" &&
            @test abs(r.residual) < 1e-9 * L.scratch[:start][:crust_produced]
    end
    # The surface step equals the sum of its stages (the map is followed
    # through the stages; the step totals add top-level operations only).
    stages = filter(k -> startswith(string(k), "surface."), collect(keys(L.change)))
    @test !isempty(stages)
    for q in (:crust, :H2O, :energy, :metal)
        @test sum(L.change[k][q] for k in stages) ≈ L.change[:surface][q] atol =
            1e-9 * max(abs(L.change[:surface][q]), 1.0)
    end
    @test sum(get(L.explained[k], :crust, 0.0) for k in stages) ≈ L.explained[:surface][:crust] rtol =
        1e-9
    @test L.explained[:surface][:crust] < 0 # crust sank
    # Step records: the sum of the step changes is the sum of the top-level
    # operations, and the core–mantle transfer cancels between the sides.
    tops = filter(k -> !occursin('.', string(k)), collect(keys(L.change)))
    @test sum(s.metal_m3 for s in L.steps) ≈ sum(L.change[k][:metal] for k in tops) atol = 1e-3
    @test sum(s.residual_J for s in L.steps) ≈ L.scratch[:cumulative]
    @test abs(L.scratch[:cumulative]) < 1e-9 * E
    @test all(
        s -> abs(s.mantle_in_W - s.core_out_W) * s.dt * PlanetGenesis.SECONDS_PER_YEAR < 1e-13 * E,
        L.steps,
    )
    @test all(s -> 0 <= s.liquid_core <= 1, L.steps)
end

@testset "Ledger leaves the physics unchanged" begin
    p = PhysicalPlanet()
    c = physical_config(p, 16)
    function trace(backend, F; ledger)
        run = device_run(backend, physical_state(p, c), c; eltype=F, physical=p, dt=1.0)
        L = ledger ? device_balance!(run) : nothing
        steps = []
        while run.time < 2e5
            r = device_step!(run; limit=2e5 - run.time)
            push!(steps, (r.dt, r.limiter, r.heat_flow))
        end
        f = device_fetch(run)
        v = f.volatiles
        (steps, (f.state.temperature, f.state.metal, v.crust, v.atmosphere, f.surface.elevation), L)
    end
    for (backend, F) in ((MetalBackend(), Float32), (KernelAbstractions.CPU(), Float64))
        plain = trace(backend, F; ledger=false)
        hooked = trace(backend, F; ledger=true)
        @test hooked[1] == plain[1]
        @test all(a == b for (a, b) in zip(hooked[2], plain[2]))
        @test length(hooked[3].steps) == length(plain[1])
    end
end

# ---- F2 (#2): interface núcleo–manto (regras de face e camadas)
include(joinpath(@__DIR__, "interface.jl"))

@testset "Interface log: same physics, same shell profile as the step" begin
    p = PhysicalPlanet()
    c = physical_config(p, 16)
    function trace(backend, F; logged)
        run = device_run(backend, physical_state(p, c), c; eltype=F, physical=p, dt=1.0)
        I = logged ? interface_log!(run) : nothing
        steps = []
        while run.time < 2e5
            r = device_step!(run; limit=2e5 - run.time)
            push!(steps, (r.dt, r.limiter, r.heat_flow))
            if logged
                # The per-shell diffusivity the step kept is the relaxation of
                # the profile's interfaces, exactly.
                e = I.profiles[end]
                K = length(e.t)
                ph = run.phys
                for k in 1:K
                    below = k > 1 ? e.interface[k] : Inf
                    above = k < K ? e.interface[k + 1] : Inf
                    next = max(min(below, above), 1e-12)
                    @test ph.shell_eddy[k] == sqrt(max(e.previous[k], 1e-12) * next)
                end
            end
        end
        f = device_fetch(run)
        (steps, (f.state.temperature, f.state.metal, f.volatiles.crust, f.volatiles.atmosphere), I)
    end
    for (backend, F) in ((MetalBackend(), Float32), (KernelAbstractions.CPU(), Float64))
        plain = trace(backend, F; logged=false)
        logged = trace(backend, F; logged=true)
        @test logged[1] == plain[1]
        @test all(a == b for (a, b) in zip(logged[2], plain[2]))
        @test length(logged[3].steps) == length(plain[1]) == length(logged[3].profiles)
    end
end

# Tolerances: as in the ledger tests (CPU Float64), the core–mantle sides
# agree to 1e-13 of the total energy in joules. Face coefficients are exact
# arithmetic on the imposed values (1e-12 relative). The eddy flux is
# linear in the imposed diffusivity on the same initial state (1e-9).
@testset "Two-layer planet: face rules against the imposed core diffusivity" begin
    rows = two_layer_sweep(; eddies=[FLOOR, 1.0, 1e3, 1e9], steps=2)
    first_step(E) = only(r for r in rows if r.imposed_core_eddy_m2s == E && r.step == 1)
    for r in rows
        @test r.faces > 0 && r.edges == 1 && r.edge_radii == "0.5"
        # Sharp boundary: every core cell on the faces lies in the edge shell.
        @test r.edge_shell == 4 && r.deep_boundary_fraction == 0
        # From the hotter core out (after one step of 1e9 m²/s the core can
        # end colder than the mantle: only the first step is checked).
        r.step == 1 && @test r.molecular_W > 0
        # The three rules keep the same molecular term.
        @test r.zero_total_W == r.molecular_W
        @test r.zero_coefficient_m2s == 0
        # Arithmetic: the face takes half the core value when it dominates.
        E = r.imposed_core_eddy_m2s
        @test r.arithmetic_coefficient_m2s ≈ (E + FLOOR) / 2 rtol = 1e-12
        @test r.harmonic_coefficient_m2s ≈ 2E * FLOOR / (E + FLOOR) rtol = 1e-12
        @test r.arithmetic_total_W ≈ r.molecular_W + r.arithmetic_eddy_W + r.arithmetic_adiabatic_W
        # The harmonic rule leaves about twice the floor on the face: its
        # temperature and adiabatic terms stay ~1e-6 of the molecular flux.
        @test r.harmonic_coefficient_m2s <= 2FLOOR * (1 + 1e-12)
        @test abs(r.harmonic_total_W - r.molecular_W) < 1e-5 * abs(r.molecular_W)
    end
    # The effective (implicit) transfer cancels between the sides and stays
    # between the molecular and the instantaneous arithmetic estimate.
    for E in (1.0, 1e3)
        r = first_step(E)
        @test r.core_out_W ≈ r.mantle_in_W rtol = 1e-9
        @test r.molecular_W < r.core_out_W <= r.arithmetic_total_W * (1 + 1e-9)
    end
    r = first_step(FLOOR)
    @test r.core_out_W ≈ r.molecular_W rtol = 1e-6
    # Linear in the imposed value on the same initial state (dt = 1 yr).
    a, b = first_step(1.0), first_step(1e3)
    @test b.arithmetic_eddy_W ≈ 1e3 * a.arithmetic_eddy_W rtol = 1e-9
    # The per-step cap binds for very large values.
    big = first_step(1e9)
    @test big.arithmetic_capped_m2s < big.arithmetic_coefficient_m2s
end

@testset "Two-layer planet: the boundary is a layer edge on every grid" begin
    prof = layer_profiles(; grids=(16, 24), widths=(0.0,), steps=1)
    @test all(r -> r.edges == 1 && r.edge_radii == "0.5", prof.summary)
    @test Set(r.n for r in prof.rows) == Set([16, 24])
end

# ---- F2 (#2): barreira núcleo–manto (variante core_barrier)
@testset "Core barrier: conduction only across core–mantle faces" begin
    # Closed two-layer planet, core diffusivity imposed up to 1e5 m²/s. With
    # the barrier the core gives the mantle a molecular-scale flux (0.55-0.67
    # TW against 3e9 TW without it). The sides cancel to rounding of the
    # internal core exchange: atol 1e-12 of the arithmetic-rule estimate, the
    # scale of the eddy flux the core cells trade among themselves. Strong
    # mixing makes the top of the core adiabatic, so it cools during the step
    # and the effective flux falls up to 15% below the instantaneous molecular
    # one: 20% bound, and never above it by more than 1e-6.
    rows = two_layer_sweep(; eddies=[FLOOR, 1.0, 1e3, 1e5], steps=3, barrier=true)
    for r in rows
        @test r.model_rule == "zero"
        @test isapprox(r.core_out_W, r.mantle_in_W; atol=1e-12 * r.arithmetic_total_W)
        @test 0.8r.molecular_W < r.core_out_W < (1 + 1e-6) * r.molecular_W
    end
    p = PhysicalPlanet(; CLOSED..., eddy_across_core=false)
    c, s = two_layer_state(p, 16)
    run = device_run(KernelAbstractions.CPU(), s, c; eltype=Float64, physical=p, dt=1.0)
    L = device_balance!(run)
    impose_eddy!(run, 1e3)
    for _ in 1:5
        device_step!(run)
    end
    total = L.scratch[:first][:energy]
    @test all(
        r -> abs(r.residual) < 1e-9 * total, filter(r -> r.quantity == "energy", balance_table(L))
    )
    # The campaign variant runs to every comparison age with finite outputs;
    # the default stays the control (checked against 6a66ddc above).
    rows = compare_case(16, 42, "core_barrier")
    @test [r.years for r in rows] ≈ COMPARISON_AGES rtol = 1e-9
    @test all(
        r -> all(isfinite, (r.heat_flow_TW, r.liquid_core, r.crust_mean_km, r.land_fraction)), rows
    )
    @test PhysicalPlanet().eddy_across_core
end

# ---- F2 (#2): crosta acima do teto (registro por operação de superfície)
@testset "Crust log: same physics, consistent per-stage budgets" begin
    p = PhysicalPlanet()
    c = physical_config(p, 16)
    function trace(backend, F; logged)
        run = device_run(backend, physical_state(p, c), c; eltype=F, physical=p, dt=1.0)
        L = logged ? device_balance!(run) : nothing
        C = logged ? crust_log!(run; snapshot_ages=(5e6,)) : nothing
        steps = []
        while run.time < 1e7
            r = device_step!(run; limit=1e7 - run.time)
            push!(steps, (r.dt, r.limiter, r.heat_flow))
        end
        f = device_fetch(run)
        v = f.volatiles
        (
            steps,
            (f.state.temperature, f.state.metal, v.crust, v.atmosphere, f.surface.elevation),
            L,
            C,
        )
    end
    # Invalid settings are refused before the hook is installed.
    let run = device_run(KernelAbstractions.CPU(), physical_state(p, c), c; physical=p, dt=1.0)
        for kw in ((; replay_every=0), (; replay_every=-1), (; safety=0), (; stagnation=-1))
            @test_throws ArgumentError crust_log!(run; kw...)
        end
        @test isnothing(run.probe) || isempty(run.probe.hooks)
    end
    for (backend, F) in ((MetalBackend(), Float32), (KernelAbstractions.CPU(), Float64))
        plain = trace(backend, F; logged=false)
        hooked = trace(backend, F; logged=true)
        @test hooked[1] == plain[1]
        @test all(a == b for (a, b) in zip(hooked[2], plain[2]))
        L, C = hooked[3], hooked[4]
        @test !isempty(C.steps) && length(C.operations) >= 4length(C.steps)
        # The log's excess after the collapse is the ledger's `stranded`,
        # matched by time (the log has a row only when the surface runs).
        stranded = Dict(s.time => s.stranded_m3 for s in L.steps)
        @test all(r -> r[:collapse_out_raw_m3] == stranded[r[:time]], C.steps)
        # The distance to room is measured whenever the collapse input has an
        # excess above the tolerance, and only then.
        @test all(r -> (r[:collapse_in_tolerant_m3] > 0) == !isnan(r[:distance_max_cells]), C.steps)
        @test all(r -> isnan(r[:distance_max_cells]) || r[:distance_max_cells] >= 1, C.steps)
        # The snapshot at a fixed age is the first logged step reaching it.
        snap = C.maps["age_5000000"]
        @test snap.time >= 5e6 && C.steps[snap.step][:time] == snap.time
        @test snap.step == 1 || C.steps[snap.step - 1][:time] < 5e6
        @test haskey(snap.maps, :collapse) && haskey(snap.maps, :erode)
        for r in C.operations
            # Host Float64 maps: the collapse and the erosion conserve the
            # total and felsic volumes to 1e-12 (sums over the map pixels).
            if r[:operation] in ("collapse", "erode")
                @test r[:volume_after_m3] ≈ r[:volume_before_m3] rtol = 1e-12
            end
            r[:operation] == "collapse" &&
                @test r[:felsic_after_m3] ≈ r[:felsic_before_m3] rtol = 1e-12
            # Erosion spreads an excess but does not create it.
            r[:operation] == "erode" &&
                @test r[:excess_raw_after_m3] <= r[:excess_raw_before_m3] * (1 + 1e-12) + 1e-3
            @test r[:excess_tolerant_after_m3] <= r[:excess_raw_after_m3]
        end
        # Below the tolerance the collapse converges; the reason is recorded.
        @test all(r -> r[:collapse_reason] in ("converged", "passes"), C.steps)
        @test C.scratch[:seconds] >= 0
    end
end
