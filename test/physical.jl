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
