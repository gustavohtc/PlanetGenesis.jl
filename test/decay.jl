@testset "Radioactive decay chains" begin
    c = Config(;
        resolution=16,
        thermal_diffusion=0.1,
        boundary_cooling=0.1,
        segregation=0.08,
        latent_heat=0.3,
        buoyancy=2,
        mobility_floor=0.1,
    )
    s = initialize_volume(c)
    p = TraceField(s; abundance=1e-3, metal_ratio=0.01)
    d = TraceField(s; abundance=0.0, metal_ratio=0.01)
    ch = DecayChain(p, d; half_life=40, heat=5.0)
    p0 = sum(p.mass)

    # Closed cells: exact exponential decay, atom and energy balance.
    h0 = PlanetGenesis.thermal_content(s, c)
    heat = decay!(s, c, ch; dt=10)
    @test sum(p.mass) ≈ p0 * 2.0^(-10 / 40) rtol = 1e-13
    @test sum(p.mass) + sum(d.mass) ≈ p0 rtol = 1e-14
    @test heat ≈ 5.0 * (p0 - sum(p.mass)) rtol = 1e-12
    @test PlanetGenesis.thermal_content(s, c) - h0 ≈ heat rtol = 1e-10
    # Splitting the interval gives the same result.
    t = initialize_volume(c)
    a = TraceField(t; abundance=1e-3, metal_ratio=0.01)
    b = TraceField(t; abundance=0.0, metal_ratio=0.01)
    k = DecayChain(a, b; half_life=40, heat=5.0)
    decay!(t, c, k; dt=4)
    decay!(t, c, k; dt=6)
    @test a.mass ≈ p.mass rtol = 1e-12
    @test t.temperature ≈ s.temperature rtol = 1e-12

    # Coupled steps conserve atoms and close the energy budget.
    total = sum(p.mass) + sum(d.mass)
    for _ in 1:5
        before = PlanetGenesis.thermal_content(s, c)
        r = step_decaying!(s, c, ch)
        after = PlanetGenesis.thermal_content(s, c)
        @test after - before + r.loss - r.heat ≈ 0 atol = 1e-10
        @test r.heat > 0
    end
    @test sum(p.mass) + sum(d.mass) ≈ total rtol = 1e-12
    @test minimum(p.mass) >= 0 && minimum(d.mass) >= 0

    # With a conductive reference the step also runs and conserves atoms.
    u = initialize_volume(c)
    ref = conduction_reference(c)
    e = TraceField(u; abundance=1e-3, metal_ratio=20)
    f = TraceField(u; abundance=0.0, metal_ratio=20)
    chain = DecayChain(e, f; half_life=40, heat=5.0)
    for _ in 1:3
        step_decaying!(u, c, chain; reference=ref)
    end
    @test sum(e.mass) + sum(f.mass) ≈ 1e-3 * count(u.mask) rtol = 1e-12
    @test u.iteration == ref.iteration == 3

    @test_throws ArgumentError DecayChain(p, p; half_life=1, heat=1)
    @test_throws ArgumentError DecayChain(p, d; half_life=0, heat=1)
    @test_throws ArgumentError DecayChain(p, d; half_life=1, heat=-1)
    @test_throws ArgumentError decay!(s, c, ch; dt=0)
end

@testset "Radial and lateral heterogeneity" begin
    c = Config(; resolution=16, thermal_diffusion=0.1, boundary_cooling=0.1, segregation=0.1)
    s = initialize_volume(c)
    flat = heterogeneity(s, Float64.(s.mask))
    @test flat.radial == 0 && flat.lateral == 0 && flat.total == 0
    # A field that depends only on the shell index has no lateral part.
    n = size(s.mask, 1) ÷ 2
    shell = map(r -> 1.0 + min(n, 1 + floor(Int, r * n)), s.radius)
    h = heterogeneity(s, shell)
    @test h.lateral ≈ 0 atol = 1e-14
    @test h.radial > 0
    @test h.total^2 ≈ h.radial^2 + h.lateral^2
    # The initial noise is purely lateral at this scale.
    m = heterogeneity(s, s.metal)
    @test m.lateral > 10 * m.radial
    @test 0.02 / sqrt(3) / 0.3 * 0.8 < m.total < 0.02 / sqrt(3) / 0.3 * 1.2
    @test field_correlation(s, s.metal, s.metal) ≈ 1
    @test field_correlation(s, s.metal, 1 .- s.metal) ≈ -1
    @test isnan(field_correlation(s, s.metal, Float64.(s.mask)))
end
