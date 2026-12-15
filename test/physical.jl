@testset "Physical calibration" begin
    p = PhysicalPlanet()
    @test surface_gravity(p) ≈ 9.82 rtol = 0.01
    @test pressure_scale(p) / 1e9 ≈ 345 rtol = 0.01
    φ = metal_volume_fraction(p)
    @test 0.17 < φ < 0.19
    @test cbrt(φ) ≈ 0.568 rtol = 0.01
    laws = physical_melting(p)
    Ts, Ps = p.temperature_scale, pressure_scale(p)
    # Onset in kelvin at 0, the knee and 136 GPa, continuous at the knee.
    onset(a, P) = Ts * PlanetGenesis.melt_onset(a, P / Ps)
    @test onset(laws.silicate, 0.0) ≈ 1400
    @test onset(laws.silicate, 25e9) ≈ 2400
    @test onset(laws.silicate, 136e9) ≈ 2400 + 111e9 * 1.58e-8
    @test onset(laws.silicate, 25e9 - 1) ≈ onset(laws.silicate, 25e9 + 1) rtol = 1e-9
    # Without a knee the curve is the linear one.
    a = MeltCurve(0.4, 0.6, 0.2)
    @test PlanetGenesis.melt_onset(a, 3.0) ≈ 1.0
    @test_throws ArgumentError MeltCurve(0.4, 0.6, 0.2, 0.0, 0.0, -1.0)
    # Volume-fraction densities are additive.
    model = physical_interior(p)
    @test PlanetGenesis.uncompressed_density(model, 1.0, 0.5, 1.0) ≈ (1 + p.density_ratio) / 2
    # Integrated isotope power at formation: ≈ 5x the present BSE value.
    heat = physical_isotopes(p)
    unit = p.silicate_density * SECONDS_PER_YEAR / (PlanetGenesis.volumetric_heat_capacity(p) * Ts)
    @test 20e-12 < sum(first, heat) / unit < 30e-12
    c = physical_config(p, 16)
    s = physical_state(p, c)
    f = interior_fields(s, c, model)
    liquidus(i) = PlanetGenesis.melt_onset(laws.silicate, f.pressure[i]) + p.silicate.width / Ts
    @test all(s.temperature[i] >= liquidus(i) for i in eachindex(s.mask) if s.mask[i])
end

@testset "Volatile equilibrium" begin
    p = PhysicalPlanet()
    water = p.volatiles[1]
    total = 4e21
    # Everything molten: mostly dissolved; nothing molten: degassed except the
    # solid share. Mass balance holds and more melt keeps more dissolved.
    a = degassed_mass(p, water, total, 4e24, 0.0)
    b = degassed_mass(p, water, total, 1e22, 4e24)
    @test 0 < a < b < total
    x = water.solubility * surface_pressure(p, a)^water.exponent
    @test a + x * 4e24 ≈ total rtol = 1e-9
    @test degassed_mass(p, water, 0.0, 1e24, 0.0) == 0
    @test surface_pressure(p, 5.1e18) / 1e5 ≈ 0.98 rtol = 0.02 # Earth's atmosphere
end

@testset "Climate" begin
    c = Climate()
    g = 9.82
    W = 1.4e21 / 5.1e14 # today's ocean, kg/m²
    @test surface_temperature(c, 4.5e9, 0.0, 0.0, W, 40 / g, g) ≈ 288 atol = 1
    @test faint_sun(c, 0.0) < 0.75 * faint_sun(c, 4.5e9) # faint young Sun
    # More CO₂ is warmer; an interior heat flow of 0.1 W/m² barely matters.
    T(p) = surface_temperature(c, 0.0, 0.0, 0.0, W, p / g, g)
    @test T(40) < T(1e4) < T(1e5) < T(1e6)
    @test surface_temperature(c, 4.5e9, 1e-3, 388.0, W, 40 / g, g) - 288 < 1
    # Runaway greenhouse: with an ocean, the outgoing flux has a ceiling.
    limit = maximum(outgoing(c, T, W, 40 / g, g) for T in 200:1:640)
    @test 250 < limit < 320
    @test water_split(c, 700.0, 1e21, 5.1e14, g).ocean == 0 # supercritical
    @test water_split(c, 288.0, 1e21, 5.1e14, g).ocean > 0.99e21
    # Weathering needs liquid water and rises with temperature and CO₂.
    @test weathering_rate(c, 260.0, 40.0, 1.0) == 0
    @test weathering_rate(c, 300.0, 40.0, 0.0) == 0
    @test weathering_rate(c, 288.0, 40.0, 1.0) ≈ c.weathering
    @test weathering_rate(c, 300.0, 40.0, 1.0) > weathering_rate(c, 290.0, 40.0, 1.0)
    @test recycling_rate(c, 1e20, c.reference_heat_flow) ≈ 1e20 / c.recycling_time
end
