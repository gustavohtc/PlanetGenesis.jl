@testset "Compositional buoyancy" begin
    base = (;
        resolution=24,
        thermal_diffusion=0.1,
        boundary_cooling=0.1,
        segregation=0.0,
        mixing=0.0,
        initial_noise=0.0,
    )
    c = Config(; base..., compositional_buoyancy=4.0)
    s = initialize_volume(c)
    # Uniform composition and temperature: rest up to rounding.
    p = pressure_projection(s, c)
    @test maximum(u -> maximum(abs, u), p.fluxes) < 1e-12

    # A metal-rich blob on the +x side sinks toward the center.
    n = c.resolution
    blob =
        s.mask .& [
            hypot(
                PlanetGenesis.coord(i, n) - 0.5,
                PlanetGenesis.coord(j, n),
                PlanetGenesis.coord(k, n),
            ) < 0.2 for i in 1:n, j in 1:n, k in 1:n
        ]
    s.metal[blob] .= 0.6
    U = pressure_projection(s, c).fluxes
    @test sum(U[1][blob]) < 0
    # Thermal-only configuration ignores composition entirely.
    t = Config(; base..., buoyancy=1.0)
    @test all(u -> all(iszero, u), pressure_projection(s, t).fluxes)
    # The pull is linear in the coefficient.
    V = pressure_projection(s, Config(; base..., compositional_buoyancy=8.0)).fluxes
    @test all(d -> V[d] ≈ 2 .* U[d], 1:3)
    # Any radial composition is in discrete balance; only lateral anomalies drive flow.
    core = initialize_volume(c)
    core.metal[core.mask] .= ifelse.(core.radius[core.mask] .< 0.55, 0.6, 0.2)
    rms(F) = sqrt(sum(u -> sum(abs2, u), F) / count(s.mask))
    @test rms(pressure_projection(core, c).fluxes) < 1e-12 * rms(U)
    # Noise survives the subtraction of the radial mean.
    @test rms(
        pressure_projection(
            initialize_volume(Config(; base..., initial_noise=0.02, compositional_buoyancy=4.0)), c
        ).fluxes,
    ) > 0

    # Coupled steps conserve metal and close the energy balance.
    d = Config(; base..., segregation=0.05, compositional_buoyancy=4.0, latent_heat=0.3)
    s.iteration = 0
    m0 = sum(s.metal)
    for _ in 1:5
        b = step_with_balance!(s, d)
        @test abs(b.residual) < 1e-10 * b.before
    end
    @test sum(s.metal) ≈ m0 rtol = 1e-13
    @test minimum(s.metal[s.mask]) >= 0 && maximum(s.metal) <= 1

    @test_throws ArgumentError Config(; compositional_buoyancy=-1.0) |> PlanetGenesis.validate
    @test_throws ArgumentError initialize(Config(; compositional_buoyancy=1.0))
end
