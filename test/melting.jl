@testset "Material-dependent melting" begin
    a = MeltCurve(0.43, 0.61, 0.36, 0.8, 0.05)
    b = MeltCurve(0.35, 0.65, 0.20, 2, 0.005)
    laws = MeltModel(a, b)
    @test_throws ArgumentError MeltCurve(0.5, 0.4, 0.1)
    @test_throws ArgumentError MeltCurve(0.4, 0.7, 0.2, 1, 1.1)
    @test phase_split(0.1, 0.0, 0.4, laws).bulk == 0
    @test phase_split(1.0, 0.5, 0.4, laws).bulk == 1
    f = phase_split(0.5, 0.4, 0.3, laws)
    @test f.metal == 0 && f.silicate > 0
    @test f.bulk ≈ 0.7f.silicate
    @test phase_split(0.5, 0.0, 0.3, laws).bulk > f.bulk
    @test phase_split(0.5, 0.0, 1.0, laws).bulk >
        phase_split(0.5, 0.0, 1.0, MeltModel(MeltCurve(0.43, 0.61, 0.36), b)).bulk
    for p in (0.0, 0.5), m in (0.0, 0.3, 1.0), t in (0.25, 0.4, 0.55, 0.7, 1.0)
        H = t + 0.3phase_split(t, p, m, laws).bulk
        @test PlanetGenesis.phase_temperature(H, p, m, 0.3, laws) ≈ t atol = 1e-12
    end
    for noise in (0.0, 0.02)
        c = Config(;
            resolution=16,
            initial_temperature=0.6,
            initial_noise=noise,
            segregation=0.08,
            buoyancy=2,
            latent_heat=0.3,
            mobility_floor=0.1,
        )
        model = InteriorModel()
        s = initialize_volume(c)
        r = conduction_reference(c)
        spin = initialize_rotation(s, c, model)
        function energy(s)
            p = rotating_interior(s, c, model, spin).fields.pressure
            sum(phase_energy(s, c, phase_fields(s, c, p, laws))[s.mask])
        end
        h = energy(s)
        mass = sum(s.metal)
        for _ in 1:15
            result = step_melting!(s, r, c, model, spin, laws; initial_power=1e-4)
            h += result.radioactive - result.loss
        end
        @test energy(s) ≈ h rtol = 1e-10
        @test sum(s.metal) ≈ mass
        @test all(x -> 0 <= x <= 1, s.metal)
        if noise == 0
            @test s.temperature == r.temperature && s.metal == r.metal
        end
    end
end

@testset "Phase controls and restart" begin
    c = Config(;
        resolution=12, initial_temperature=0.55, segregation=0.08, latent_heat=0.3, buoyancy=2
    )
    s = initialize_volume(c)
    r = conduction_reference(c)
    model = InteriorModel()
    spin = initialize_rotation(s, c, model)
    p = rotating_interior(s, c, model, spin).fields.pressure
    common = MeltCurve(c.solidus, c.liquidus, 0)
    phases = phase_fields(s, c, p, MeltModel(common, common))
    @test phases.bulk[s.mask] ≈ liquid_fraction.(s.temperature[s.mask], Ref(c))
    @test sum(phase_energy(s, c, phases)[s.mask]) ≈ thermal_content(s, c)
    frozen = MeltModel(MeltCurve(0.8, 0.9, 0), common)
    t = deepcopy(s)
    solid = phase_fields(t, c, p, frozen)
    H = phase_energy(t, c, solid)
    PlanetGenesis.segregation_step!(t, c; phases=solid, energy=H)
    @test t.metal == s.metal
    laws = MeltModel(MeltCurve(0.4, 0.6, 0.2), MeltCurve(0.35, 0.65, 0.1))
    step_melting!(s, r, c, model, spin, laws)
    mktempdir() do path
        a = load_snapshot(save_snapshot(joinpath(path, "s.pgs"), s))
        b = load_snapshot(save_snapshot(joinpath(path, "r.pgs"), r))
        step_melting!(s, r, c, model, spin, laws; initial_power=1e-4)
        step_melting!(a, b, c, model, spin, laws; initial_power=1e-4)
        @test s.temperature == a.temperature && s.metal == a.metal
        @test r.temperature == b.temperature && r.metal == b.metal
    end
end
