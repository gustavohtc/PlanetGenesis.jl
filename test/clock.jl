@testset "Synchronized levels" begin
    c = Config(; resolution=12, segregation=0.08, buoyancy=2, latent_heat=0.3, mobility_floor=0.1)
    model = InteriorModel()
    s = initialize_volume(c)
    r = conduction_reference(c)
    spin = initialize_rotation(s, c, model)
    laws = MeltModel(MeltCurve(0.43, 0.61, 0.36), MeltCurve(0.35, 0.65, 0.20))
    kw = (; initial_power=0.001, half_life=1.0)
    h = thermal_content(s, c)
    m = sum(s.metal)
    a, b = deepcopy(s), deepcopy(r)
    step_melting!(a, b, c, model, spin, laws; kw...)
    d, e = deepcopy(s), deepcopy(r)
    clock = ModelClock(TimePolicy(; base_resolution=12, fixed_level=0))
    advance_to!(clock, 1, d, e, c, model, spin, laws; kw...)
    @test d.temperature == a.temperature && d.metal == a.metal
    @test b.temperature == e.temperature
    @test model_time(clock) == 1
    @test_throws ArgumentError advance_to!(clock, 0, d, e, c, model, spin, laws)
    @test_throws ArgumentError advance_to!(clock, 1.1, d, e, c, model, spin, laws)
    @test_throws ArgumentError advance_to!(clock, 2, s, r, c, model, spin, laws)
    time = ModelClock(TimePolicy(; base_resolution=12, max_change=0.05))
    path = Float64[]
    advance_to!(time, 1.25, s, r, c, model, spin, laws; kw..., callback=x -> push!(path, x.time))
    @test issorted(path) && last(path) == 1.25
    @test time.rejected > 0
    @test time.iteration == s.iteration == r.iteration == length(path)
    @test abs(sum(s.metal) - m) < 1e-10
    @test time.heat ≈ (count(s.mask) - m) * 0.001 * (1 - 2^(-1.25)) / log(2)
    p = rotating_interior(s, c, model, spin).fields.pressure
    @test sum(phase_energy(s, c, phase_fields(s, c, p, laws))[s.mask]) ≈ h + time.heat - time.loss
    mktempdir() do dir
        cp = load_timed_checkpoint(
            save_timed_checkpoint(
                joinpath(dir, "clock.pgs"), time, s, r, c, model, spin, laws; kw...
            ),
        )
        advance_to!(time, 2.5, s, r, c, model, spin, laws; kw...)
        advance_to!(
            cp.clock,
            2.5,
            cp.s,
            cp.r,
            cp.c,
            cp.model,
            cp.spin,
            cp.laws;
            initial_power=cp.initial_power,
            half_life=cp.half_life,
        )
        @test cp.s.temperature == s.temperature && cp.r.metal == r.metal
        @test cp.s.metal == s.metal && cp.r.temperature == r.temperature
        @test cp.clock.heat == time.heat && cp.clock.loss == time.loss
        @test model_time(cp.clock) == 2.5
    end
    cc = PlanetGenesis.time_config(Config(; resolution=128), TimePolicy(), 0.25)
    @test cc.thermal_diffusion == Config().thermal_diffusion
    @test cc.segregation == Config().segregation / 2
    bad = ModelClock(TimePolicy(; base_resolution=12, max_level=0, max_change=1e-6))
    x = initialize_volume(c)
    y = conduction_reference(c)
    @test_throws ErrorException advance_to!(bad, 1, x, y, c, model, spin, laws)
    @test x.temperature == initialize_volume(c).temperature &&
        y.iteration == 0 &&
        model_time(bad) == 0
end
