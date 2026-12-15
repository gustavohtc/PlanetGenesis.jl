using Test, PlanetGenesis

@testset "PlanetGenesis prototype" begin
    c = Config(; resolution=32, steps=80)
    s = initialize(c)
    s2 = initialize(c)
    @test s.temperature == s2.temperature
    @test s.metal == s2.metal
    initial = diagnostics(s)
    simulate!(s, c)
    final = diagnostics(s)
    @test s.iteration == 80
    @test isapprox(final.metal_mass, initial.metal_mass; atol=1e-9, rtol=1e-12)
    @test isapprox(final.silicate_mass, initial.silicate_mass; atol=1e-9)
    @test all(x -> -1e-12 <= x <= 1 + 1e-12, s.metal[s.mask])
    @test final.mean_temperature < initial.mean_temperature
    @test final.mean_metal_radius < initial.mean_metal_radius
    @test all(iszero, s.metal[.!s.mask])
    mktempdir() do dir
        path = save_snapshot(joinpath(dir, "state.pgs"), s)
        resumed = load_snapshot(path)
        @test resumed.temperature == s.temperature
        @test resumed.metal == s.metal
        step!(resumed, c)
        step!(s, c)
        @test resumed.temperature == s.temperature
        @test resumed.metal == s.metal
    end
    @test_throws ArgumentError initialize(Config(; thermal_diffusion=0.9))
end

@testset "Hydrostatic equilibrium" begin
    n = 33
    s = initialize(Config(; resolution=n))
    f = hydrostatic_fields(s; surface_gravity=2, density=3)
    @test f.pressure[17, 17] == 3
    @test f.gx[17, 17] == f.gy[17, 17] == 0
    @test all(iszero, f.pressure[.!s.mask])
    @test all(>=(0), f.pressure)
    for (axis, a) in enumerate((f.gx, f.gy))
        d = CartesianIndex(axis == 1, axis == 2)
        interior = [
            I for I in CartesianIndices((2:(n - 1), 2:(n - 1))) if s.mask[I + d] && s.mask[I - d]
        ]
        @test maximum(
            abs((f.pressure[I + d] - f.pressure[I - d]) / (4 / n) - 3 * a[I]) for I in interior
        ) < 1e-12
    end
    @test_throws ArgumentError hydrostatic_fields(s; density=0)
end

@testset "Boundary heat and diffusion" begin
    for exterior in (0.0, 2.0), cooling in (0.0, 0.2)
        c = Config(; resolution=32, exterior_temperature=exterior, boundary_cooling=cooling)
        s = initialize(c)
        ref = initialize(c)
        start = thermal_content(s)
        loss = sum(step_with_balance!(s, c).loss for _ in 1:60)
        @test isapprox(thermal_content(s) + loss, start; atol=1e-10, rtol=0)
        @test cooling == 0 ? loss == 0 : sign(loss) == sign(1 - exterior)
        simulate!(ref, c; steps=60)
        @test ref.temperature == s.temperature && ref.metal == s.metal
    end
    c = Config(; resolution=33, initial_noise=0.0, boundary_cooling=0.0)
    s = initialize(c)
    s.temperature[17, 17] += 1
    b = step_with_balance!(s, c)
    @test abs(b.residual) < 1e-12
    @test s.temperature[17, 17] ≈ 2 - 4 * c.thermal_diffusion
    @test s.temperature[17, 18] ≈ 1 + c.thermal_diffusion
end

@testset "Darcy convection" begin
    c = Config(;
        resolution=33,
        buoyancy=20,
        initial_noise=0,
        thermal_diffusion=0,
        boundary_cooling=0,
        segregation=0,
        mixing=0,
    )
    s = initialize(c)
    @test all(iszero, convection_fluxes(s, c))
    s.temperature .= 1 .- 0.2 .* s.radius .^ 2
    @test all(iszero, convection_fluxes(s, c))
    s = initialize(c)
    s.temperature[25, 17] += 0.5
    s.metal[25, 17] = 1
    u, v = convection_fluxes(s, c)
    @test u[25, 17] > 0
    @test PlanetGenesis.substeps((u, v)) > 1
    @test maximum(abs, u .- circshift(u, (1, 0)) .+ v .- circshift(v, (0, 1))) < 1e-12
    @test all(iszero, u[.!s.mask]) && all(iszero, v[.!s.mask])
    @test all(iszero, u[end, :]) && all(iszero, v[:, end])
    m = sum(s.metal)
    b = step_with_balance!(s, c)
    @test abs(b.residual) < 1e-10
    @test sum(s.metal) ≈ m
    @test s.temperature[26, 17] > 1
    @test s.metal[26, 17] > 0.3
    @test all(x -> 0 <= x <= 1, s.metal)
    @test all(iszero, s.metal[.!s.mask])
    s.temperature .= c.solidus
    s.temperature[25, 17] = 1.5
    @test all(iszero, convection_fluxes(s, c))
    @test_throws ArgumentError initialize(Config(; buoyancy=-1))
    # The transport kernel also accepts three face arrays.
    q = zeros(3, 3, 3)
    q[2, 2, 2] = 1
    f = (zero(q), zero(q), 0.5q)
    dest = similar(q)
    PlanetGenesis.advect!(dest, q, f, PlanetGenesis.substeps(f))
    @test dest[2, 2, 3] == dest[2, 2, 2] == 0.5
end
include("volume.jl")
include("chemistry.jl")
include("interior.jl")
include("rotation.jl")
include("melting.jl")
include("optimization.jl")
include("clock.jl")
include("storage.jl")
include("decay.jl")
include("composition.jl")
include("physical.jl")
