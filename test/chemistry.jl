@testset "Equilibrium partition" begin
    for m in (0.0, 0.3, 1.0), f in (0.0, 0.12, 1.0), d in (0.01, 1.0, 100.0)
        a = partition_trace(1e-6, m, f; metal_ratio=10, solid_ratio=d)
        @test sum(a) ≈ 1e-6
        @test all(>=(0), a)
        @test (m == 0) == (a.metal == 0)
        @test (m == 1 || f == 1) == (a.solid == 0)
        @test (m == 1 || f == 0) == (a.liquid == 0)
        if m == 0 && 0 < f < 1
            @test a.liquid / f ≈ 1e-6 / (d + f * (1 - d))
        end
    end
    @test_throws ArgumentError partition_trace(1.0, 0.5, 0.1; metal_ratio=0, solid_ratio=1)
end

@testset "Closed-cell stoichiometry" begin
    # Rows Mg, Si, O. Species MgO, SiO2, MgSiO3 and Mg2SiO4.
    B = [1 0 1 2; 0 1 1 1; 1 2 3 4]
    A = [-1 -2; -1 -1; 1 0; 0 1]
    net = ReactionNetwork(B, A)
    n = [1.0, 2.0, 0.0, 0.0]
    r = react(net, n, [1.0, 1.0])
    @test r.extents ≈ [1 / 3, 1 / 3]
    @test B * r.inventory ≈ B * n
    @test all(>=(0), r.inventory)
    @test react(net, n, [0.0, 0.0]).inventory == n
    @test react(net, n, [0.0, 1.0]).inventory == [0.0, 1.5, 0.0, 0.5]
    @test_throws ArgumentError ReactionNetwork(B, A .+ 1)
    @test_throws ArgumentError react(net, n, [-1.0, 0.0])
    @test_throws DimensionMismatch react(net, n, [1.0])
end

@testset "Passive tracer transport" begin
    c = Config(;
        resolution=16,
        segregation=0.1,
        mixing=0.01,
        buoyancy=1,
        latent_heat=0.3,
        mobility_floor=0.25,
        boundary_cooling=0.0,
    )
    s = initialize_volume(c)
    ref = initialize_volume(c)
    a = TraceField(s; metal_ratio=20)
    b = TraceField(s; metal_ratio=0.01)
    u = TraceField(s)
    meanr(t) = sum(t.mass .* s.radius) / sum(t.mass)
    start = meanr(u)
    @test_throws ArgumentError step_traced!(s, c, a, a)
    for _ in 1:30
        step_traced!(s, c, a, b, u)
        step!(ref, c)
    end
    @test ref.temperature == s.temperature && ref.metal == s.metal
    @test meanr(a) < start < meanr(b)
    @test maximum(abs, u.mass[s.mask] .- 1e-6) < 1e-14
    for t in (a, b, u)
        @test sum(t.mass) ≈ count(s.mask) * 1e-6
        @test minimum(t.mass) >= 0
        @test all(iszero, t.mass[.!s.mask])
    end
end

@testset "Complete volume checkpoint" begin
    mktempdir() do dir
        c = Config(; resolution=16, segregation=0.05, buoyancy=1, latent_heat=0.3)
        s = initialize_volume(c)
        a = TraceField(s; metal_ratio=10, solid_ratio=0.3)
        step_traced!(s, c, a)
        r = load_checkpoint(save_checkpoint(joinpath(dir, "state.jls"), s, c, a))
        step_traced!(s, c, a)
        step_traced!(r.state, r.config, r.traces...)
        @test r.state.temperature == s.temperature
        @test r.state.metal == s.metal
        @test only(r.traces).mass == a.mass
        @test r.state.iteration == s.iteration
    end
end

@testset "Referenced tracer and restart" begin
    c = Config(; resolution=16, segregation=0.08, latent_heat=0.3, buoyancy=2, mobility_floor=0.1)
    s = initialize_volume(c)
    r = conduction_reference(c)
    a = TraceField(s; metal_ratio=20)
    m = sum(a.mass)
    @test_throws ArgumentError step_referenced!(s, r, c, a, a)
    for _ in 1:10
        step_referenced!(s, r, c, a)
    end
    mktempdir() do dir
        t = load_checkpoint(save_checkpoint(joinpath(dir, "planet.jls"), s, c, a))
        b = load_snapshot(save_snapshot(joinpath(dir, "ref.jls"), r))
        step_referenced!(s, r, c, a)
        step_referenced!(t.state, b, t.config, t.traces...)
        @test s.temperature == t.state.temperature
        @test a.mass == only(t.traces).mass
        @test sum(a.mass) ≈ m
        @test s.iteration == b.iteration
    end
end
