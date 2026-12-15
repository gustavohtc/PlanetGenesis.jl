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
