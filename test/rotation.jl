@testset "Axial rotation" begin
    c = Config(; resolution=33, initial_noise=0, segregation=0.08, buoyancy=2, latent_heat=0.3)
    s = initialize_volume(c)
    model = InteriorModel(; density_ratio=1, expansion=0, compressibility=0)
    spin = initialize_rotation(s, c, model; omega=0.2)
    rot = rotating_interior(s, c, model, spin)
    @test abs(rot.inertia - 0.4) < 0.005
    @test rot.omega ≈ 0.2
    @test rot.fields.edge_pressure[1] ≈ (1 - 2 * 0.2^2 / 3) / 2
    I = CartesianIndex(25, 17, 17)
    @test PlanetGenesis.gravity_scale(rot, I, I, 1) ≈ 0.96
    @test PlanetGenesis.gravity_scale(rot, I, I, 3) ≈ 1.0
    @test all(iszero, pressure_projection(s, c; interior=rot).fluxes)
    @test_throws ArgumentError initialize_rotation(s, c, model; omega=1.0)
    @test_throws ArgumentError Rotation(1.0, -1.0)
    @test_throws ArgumentError rotating_interior(s, c, model, Rotation(0.1, 2.0))
    s.temperature[I] += 0.1
    plus = pressure_projection(s, c; interior=rot)
    minus = pressure_projection(
        s, c; interior=rotating_interior(s, c, model, Rotation(-spin.momentum, spin.drag_time))
    )
    @test plus.divergence < 1e-9
    @test minus.divergence < 1e-9
    ey = PlanetGenesis.AXES3[2]
    vy(u) = u.fluxes[2][I] + u.fluxes[2][I - ey]
    @test vy(plus) < 0 < vy(minus)
    @test isapprox(vy(plus), -vy(minus); atol=1e-9)
    @test plus.fluxes[1][I] ≈ minus.fluxes[1][I]
    # No work by the skew Coriolis term for constant unit mobility.
    u = plus.fluxes
    power = 0.0
    for J in CartesianIndices(s.mask), d in 1:3
        K = J + PlanetGenesis.AXES3[d]
        checkbounds(Bool, s.mask, K) && s.mask[J] && s.mask[K] || continue
        b =
            c.buoyancy *
            (2J[d] / 33 - 1) *
            ((s.temperature[J] + s.temperature[K]) / 2 - c.initial_temperature)
        power += u[d][J] * b * PlanetGenesis.gravity_scale(rot, J, K, d)
    end
    @test isapprox(power, sum(x -> sum(abs2, x), u); rtol=1e-6)
end

@testset "Rotating controls and evolution" begin
    c = Config(; resolution=16, segregation=0.08, latent_heat=0.3, buoyancy=2)
    model = InteriorModel()
    s = initialize_volume(c)
    r = conduction_reference(c)
    a, b = deepcopy(s), deepcopy(r)
    step_rotating!(a, b, c, model, Rotation(0, 0.5))
    step_interior!(s, r, c, model)
    @test a.temperature == s.temperature && a.metal == s.metal
    @test b.temperature == r.temperature && b.metal == r.metal
    spin = initialize_rotation(s, c, model)
    h = thermal_content(s, c)
    m = sum(s.metal)
    for i in 1:20
        budget = step_rotating!(s, r, c, model, spin; initial_power=1e-4)
        h += budget.radioactive - budget.loss
    end
    rot = rotating_interior(s, c, model, spin)
    @test rot.omega > 0.15
    @test rot.omega * rot.inertia ≈ spin.momentum
    @test h ≈ thermal_content(s, c)
    @test sum(s.metal) ≈ m
    @test minimum(s.metal) >= 0 && maximum(s.metal) <= 1
    c = Config(; resolution=16, segregation=0.08, initial_noise=0, latent_heat=0.3, buoyancy=2)
    s = initialize_volume(c)
    r = conduction_reference(c)
    spin = initialize_rotation(s, c, model)
    for _ in 1:8
        step_rotating!(s, r, c, model, spin; initial_power=1e-4)
    end
    @test s.temperature == r.temperature && s.metal == r.metal
end
