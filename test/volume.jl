@testset "Sphere, conduction and segregation" begin
    @test_throws ArgumentError initialize_volume(Config())
    c = Config(; resolution=33, segregation=0.1, boundary_cooling=0.0, initial_noise=0)
    s = initialize_volume(c)
    @test abs(count(s.mask) / 33^3 - pi / 6) < 0.005
    f = hydrostatic_fields(s)
    @test f.pressure[17, 17, 17] == 0.5
    @test f.gz[17, 17, 25] ≈ -16 / 33
    s.temperature[17, 17, 17] += 1
    start = diagnostics(s)
    @test abs(step_with_balance!(s, c).residual) < 1e-9
    @test s.temperature[17, 17, 17] ≈ 2 - 6c.thermal_diffusion
    @test s.temperature[17, 17, 18] ≈ 1 + c.thermal_diffusion
    simulate!(s, c; steps=20)
    @test diagnostics(s).metal_mass ≈ start.metal_mass
    @test diagnostics(s).mean_metal_radius < start.mean_metal_radius
    @test extrema(s.metal) |> x -> 0 <= x[1] <= x[2] <= 1
end

@testset "3D pressure projection" begin
    c = Config(;
        resolution=17,
        segregation=0,
        mixing=0,
        buoyancy=4,
        initial_noise=0,
        thermal_diffusion=0,
        boundary_cooling=0,
    )
    s = initialize_volume(c)
    @test pressure_projection(s, c).iterations == 0
    s.temperature .= 1 .- 0.25 .* s.radius .^ 2
    @test maximum(u -> maximum(abs, u), convection_fluxes(s, c)) < 1e-9
    for axis in 1:3
        s = initialize_volume(c)
        I = CartesianIndex(9, 9, 9) + 4 * PlanetGenesis.AXES3[axis]
        s.temperature[I] += 0.4
        s.metal[I] = 0.9
        f = pressure_projection(s, c)
        @test f.divergence < 1e-9
        @test f.fluxes[axis][I] > 0
        @test all(u -> all(iszero, u[.!s.mask]), f.fluxes)
        m = sum(s.metal)
        @test abs(step_with_balance!(s, c).residual) < 1e-9
        @test sum(s.metal) ≈ m
        @test s.temperature[I + PlanetGenesis.AXES3[axis]] > 1
        @test s.metal[I + PlanetGenesis.AXES3[axis]] > 0.3
    end
    s.temperature[:, :, 9] .= 0.1
    @test pressure_projection(s, c).divergence < 1e-9
    @test all(iszero, convection_fluxes(s, c)[3][:, :, 8:9])
end

@testset "Restart and radial diffusion benchmark" begin
    c = Config(; resolution=16, segregation=0.08, buoyancy=1)
    s = initialize_volume(c)
    step!(s, c)
    mktempdir() do dir
        t = load_snapshot(save_snapshot(joinpath(dir, "snapshot.jls"), s))
        step!(s, c)
        step!(t, c)
        @test t.temperature == s.temperature
        @test t.metal == s.metal
        @test t.iteration == s.iteration
    end
    errors = Float64[]
    for n in (16, 32, 64)
        # Unit ball, zero Dirichlet boundary, T = sinc(r) exp(-π² t).
        c = Config(;
            resolution=n,
            thermal_diffusion=0.125,
            boundary_cooling=0.125,
            exterior_temperature=0,
            segregation=0,
            mixing=0,
        )
        s = initialize_volume(c)
        initial = sinc.(s.radius[s.mask])
        s.temperature[s.mask] = initial
        steps = n^2 ÷ 128
        for _ in 1:steps
            PlanetGenesis.thermal_exchange!(s, c)
        end
        exact = initial * exp(-pi^2 * steps * 0.125 * (2 / n)^2)
        push!(errors, sqrt(sum(abs2, s.temperature[s.mask] - exact) / sum(abs2, exact)))
    end
    @info "Diffusion relative L2 errors" errors
    @test errors[3] < errors[2] < errors[1]
    @test errors[3] < 0.01
end

@testset "Enthalpy and solidification" begin
    c = Config(;
        resolution=18,
        segregation=0.05,
        buoyancy=2,
        latent_heat=0.3,
        initial_temperature=0.51,
        thermal_diffusion=0.1,
        boundary_cooling=0.1,
    )
    for t in (0.1, 0.35, 0.48, 0.65, 0.9)
        @test PlanetGenesis.temperature_from_enthalpy(PlanetGenesis.enthalpy(t, c), c) ≈ t
    end
    s = initialize_volume(c)
    h = thermal_content(s, c)
    loss = sum(step_with_balance!(s, c).loss for _ in 1:25)
    @test abs(thermal_content(s, c) + loss - h) < 1e-8
    @test thermal_content(s, c) > thermal_content(s)
    @test_throws ArgumentError initialize(c)
    @test_throws ArgumentError initialize_volume(Config(; segregation=0, latent_heat=-1))
end

@testset "Darcy sphere exact velocity" begin
    # b = z (x,y,z), p = z(2r²-1)/5. Then Δp = 4z, ∂p/∂n = z on r=1.
    # u = b - ∇p = (zx,zy,z²+1-2r²)/5 has zero normal velocity.
    errors = Float64[]
    for n in (16, 32, 64)
        c = Config(; resolution=n, segregation=0, initial_noise=0, buoyancy=4)
        s = initialize_volume(c)
        for I in CartesianIndices(s.mask)
            s.mask[I] && (s.temperature[I] += PlanetGenesis.coord(I[3], n) / 4)
        end
        f = pressure_projection(s, c)
        diff = norm = 0.0
        for I in CartesianIndices(s.mask), d in 1:3
            J = I + PlanetGenesis.AXES3[d]
            s.mask[I] && checkbounds(Bool, s.mask, J) && s.mask[J] || continue
            x = ntuple(k -> PlanetGenesis.coord(I[k], n) + (k == d) / n, 3)
            exact = (x[3] * x[d] + (d == 3) * (1 - 2sum(abs2, x))) / 5
            diff += (f.fluxes[d][I] - exact)^2
            norm += exact^2
        end
        push!(errors, sqrt(diff / norm))
    end
    @info "Darcy velocity relative L2 errors" errors
    @test errors[3] < errors[2] < errors[1]
    @test errors[3] < 0.1
end

@testset "Weighted Darcy projection" begin
    c = Config(;
        resolution=17,
        segregation=0.08,
        mobility_floor=0.1,
        buoyancy=2,
        initial_temperature=0.48,
        latent_heat=0.3,
    )
    plain = Config(;
        resolution=17, segregation=0.08, buoyancy=2, initial_temperature=0.48, latent_heat=0.3
    )
    s = initialize_volume(c)
    p = pressure_projection(s, c)
    @test p.divergence < 1e-9
    @test sum(u -> sum(abs2, u), p.fluxes) < sum(u -> sum(abs2, u), convection_fluxes(s, plain))
    @test abs(step_with_balance!(s, c).residual) < 1e-8
    s.temperature .= 0.6 .- 0.2 .* s.radius .^ 2
    @test maximum(u -> maximum(abs, u), convection_fluxes(s, c)) < 1e-9
    s.temperature .= 0.8 .+ 0.02 .* s.metal
    @test convection_fluxes(s, c) == convection_fluxes(s, plain)
    @test_throws ArgumentError initialize_volume(Config(; segregation=0, mobility_floor=0))
end

@testset "Conductive reference" begin
    for noise in (0.0, 0.02)
        c = Config(;
            resolution=16,
            initial_noise=noise,
            segregation=0.08,
            buoyancy=2,
            latent_heat=0.3,
            mobility_floor=0.1,
        )
        s = initialize_volume(c)
        ref = conduction_reference(c)
        h = thermal_content(s, c)
        m = sum(s.metal)
        results = [step_referenced!(s, ref, c) for _ in 1:50]
        @test abs(thermal_content(s, c) - h + sum(x.loss for x in results)) < 1e-8
        @test sum(s.metal) ≈ m
        @test maximum(x.divergence for x in results) < 1e-9
        if noise == 0
            @test all(iszero(x.rms) for x in results)
            @test ref.temperature == s.temperature
        else
            @test first(results).rms > 0
        end
        @test_throws ArgumentError step_referenced!(s, s, c)
    end
end

@testset "Heat source budget" begin
    c = Config(; resolution=16, segregation=0.08, latent_heat=0.3, boundary_cooling=0.0)
    s = initialize_volume(c)
    ref = initialize_volume(c)
    heating_step!(s, c, Heating())
    step!(ref, c)
    @test s.temperature == ref.temperature && s.metal == ref.metal
    h = Heating(; initial_power=0.001, half_life=10, gravity_factor=1)
    s = initialize_volume(c)
    n = diagnostics(s).silicate_mass
    potential(s) = sum(s.metal .* s.radius .^ 2) / 2
    p = potential(s)
    results = [heating_step!(s, c, h) for _ in 1:10]
    @test sum(a.radioactive for a in results) ≈ n * 0.001 * 5 / log(2)
    @test sum(a.gravitational for a in results) ≈ p - potential(s)
    @test p > potential(s)
    @test maximum(abs(a.residual) for a in results) < 1e-9
    @test_throws ArgumentError heating_step!(s, c, Heating(; half_life=-1))
end

@testset "Radiogenic reference" begin
    for noise in (0.0, 0.02)
        c = Config(;
            resolution=16,
            initial_noise=noise,
            segregation=0.08,
            latent_heat=0.3,
            buoyancy=2,
            mobility_floor=0.1,
        )
        s = initialize_volume(c)
        r = conduction_reference(c)
        a = deepcopy(s)
        b = deepcopy(r)
        step_referenced!(a, b, c)
        step_radiogenic!(s, r, c; initial_power=0.0, half_life=20.0)
        @test s.temperature == a.temperature && s.metal == a.metal
        h = thermal_content(s, c)
        results = [step_radiogenic!(s, r, c; initial_power=0.0001, half_life=20.0) for _ in 1:21]
        @test results[end].radioactive ≈ results[1].radioactive / 2
        @test abs(thermal_content(s, c) - h + sum(x.loss - x.radioactive for x in results)) < 1e-8
        if noise == 0
            @test s.temperature == r.temperature
            @test all(iszero(x.rms) for x in results)
        end
        @test_throws ArgumentError step_radiogenic!(s, r, c; initial_power=-1.0, half_life=1.0)
    end
end
