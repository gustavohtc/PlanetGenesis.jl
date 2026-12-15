@testset "Self-gravity and hydrostatics" begin
    c = Config(; resolution=17, initial_noise=0.0, segregation=0.08, latent_heat=0.3, buoyancy=2.0)
    s = initialize_volume(c)
    uniform = InteriorModel(; density_ratio=1.0, expansion=0.0, compressibility=0.0)
    f = interior_fields(s, c, uniform)
    @test f.gravity[s.mask] ≈ s.radius[s.mask]
    @test f.pressure ≈ hydrostatic_fields(s).pressure
    @test f.pressure[9, 9, 9] ≈ 0.5
    @test f.gravity[9, 9, 9] == 0
    @test all(iszero, f.density[.!s.mask])
    s.metal[s.radius .< 0.5] .= 0.9
    s.temperature[10, 9, 9] += 0.1
    f = interior_fields(s, c)
    @test f.density[10, 9, 9] < f.density[8, 9, 9]
    @test f.edge_pressure[1] > 0.5
    @test all(diff(f.edge_pressure) .< 0)
    @test f.edge_gravity[end] ≈ 1
    @test f.edge_gravity[5] > 0.5
    @test f.edge_pressure[end] == 0
    @test_throws ArgumentError interior_fields(s, c, InteriorModel(; compressibility=-1))
    s = initialize_volume(c)
    r = conduction_reference(c)
    for _ in 1:12
        step_interior!(s, r, c; initial_power=0.0001)
    end
    @test s.temperature == r.temperature
    @test s.metal == r.metal
    c = Config(; resolution=16, segregation=0.08, latent_heat=0.3, buoyancy=2.0)
    s = initialize_volume(c)
    r = conduction_reference(c)
    m = sum(s.metal)
    h = thermal_content(s, c)
    for _ in 1:20
        b = step_interior!(s, r, c; initial_power=0.0001)
        h += b.radioactive - b.loss
    end
    @test thermal_content(s, c) ≈ h
    @test sum(s.metal) ≈ m
    @test all(x -> 0 <= x <= 1, s.metal)
end

@testset "Two-layer analytic pressure and feedback" begin
    # Equal radial widths. Mass weights 1/8 and 7/8.
    rho = [1.7, 0.9]
    p = zeros(3)
    g = zeros(3)
    PlanetGenesis.shell_solution!(p, g, rho)
    @test g ≈ [0.0, 0.85, 1.0]
    @test p[2] ≈ 0.9 * (0.9 * 3 / 8 + 0.1)
    @test p[1] ≈ p[2] + 1.7^2 / 8
    c = Config(; resolution=16, segregation=0.08, buoyancy=2)
    s = initialize_volume(c)
    s.metal[s.radius .< 0.5] .= 0.8
    a = deepcopy(s)
    b = deepcopy(s)
    f = interior_fields(s, c)
    @test pressure_projection(s, c).fluxes != pressure_projection(s, c; interior=f).fluxes
    PlanetGenesis.segregation_step!(a, c)
    PlanetGenesis.segregation_step!(b, c, (), f)
    @test diagnostics(b).mean_metal_radius < diagnostics(a).mean_metal_radius
end
