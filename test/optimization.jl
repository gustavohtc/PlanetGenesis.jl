@testset "Piecewise enthalpy and shell reductions" begin
    # Check overlapping, inverted and disjoint solidus/liquidus orderings.
    errors = Float64[]
    for offset in (-0.28, 0.0, 0.1, 0.35), m in (0.0, 0.3, 1.0), p in (0.0, 0.7)
        a = MeltCurve(0.41, 0.68, 0.12)
        b = MeltCurve(0.41 + offset, 0.68 + offset, 0.23)
        laws = MeltModel(a, b)
        for t in (
            0.0:0.005:1.4...,
            a.solidus + p * a.slope,
            a.liquidus + p * a.slope,
            b.solidus + p * b.slope,
            b.liquidus + p * b.slope,
        )
            h = t + 0.3phase_split(t, p, m, laws).bulk
            push!(errors, abs(PlanetGenesis.phase_temperature(h, p, m, 0.3, laws) - t))
        end
    end
    @test maximum(errors) < 1e-12
    c = Config(; resolution=19, segregation=0.08)
    s = initialize_volume(c)
    s.metal[s.radius .< 0.55] .= 0.95
    model = InteriorModel()
    rot = rotating_interior(s, c, model, initialize_rotation(s, c, model))
    @test rot.inertia ≈ PlanetGenesis.axial_inertia(rot.fields.density) atol = 1e-12
    @test rot.fields.pressure ≈ interior_fields(s, c, model; omega2=rot.omega^2).pressure rtol =
        1e-10
end
