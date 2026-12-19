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

@testset "Surface tectonics" begin
    R = 6.371e6
    nlat, nlon = 32, 64
    area = map_areas(nlat, nlon, R)
    @test sum(area) ≈ 4π * R^2
    lat = [PlanetGenesis.pixel_latitude(j, nlat) for j in 1:nlat, _ in 1:nlon]
    lon = [PlanetGenesis.pixel_longitude(k, nlon) for _ in 1:nlat, k in 1:nlon]
    # Solid-body rotation about the pole: no divergence, the crust only moves.
    w = 1e-9 # rad/yr
    ve = w * R .* cos.(lat)
    vn = zero(ve)
    @test maximum(abs, map_divergence(ve, vn, R)) < 1e-15
    h = 3e4 .+ 1e4 .* exp.(-((lon .- π) .^ 2 .+ lat .^ 2) ./ 0.1)
    moved = advect_crust(h, ve, vn, π / 2 / w, R, area) # a quarter turn
    @test sum(moved .* area) ≈ sum(h .* area)
    peak = argmax(moved)
    @test abs(lon[peak] - (π + π / 2)) < 0.15
    @test maximum(moved) > 3.8e4 # little numerical spreading
    # Convergence toward the equator thickens it there.
    vc = -1e-2 .* sin.(2 .* lat) # m/yr, toward the equator
    thick = advect_crust(fill(3e4, nlat, nlon), zero(vc), vc, 2e8, R, area)
    @test sum(thick .* area) ≈ 3e4 * sum(area)
    @test thick[nlat ÷ 2, 1] > 4e4 > 3e4 > thick[3, 1]
    # Isostasy, erosion and sea level.
    s = Surface()
    z = isostatic_elevation(thick, zero(thick), s, area)
    @test sum(z .* area) ≈ 0 atol = 1e-6 * sum(area)
    eroded = erode(thick, z, -Inf, s, 1e8, R, area)
    @test sum(eroded .* area) ≈ sum(thick .* area)
    @test maximum(eroded) < maximum(thick)
    volume = 1.4e18
    level = sea_level(z, area, volume)
    @test sum(max.(level .- z, 0) .* area) ≈ volume rtol = 1e-8
    @test any(z .> level) && any(z .< level) # land and sea
end

@testset "Atmospheric escape" begin
    c = Climate()
    R, M = 6.371e6, 5.97e24
    # The young Sun is far brighter in XUV; today's flux is ~4.6 erg/s/cm².
    @test xuv_flux(c, 0.0) > 50 * xuv_flux(c, 4.5e9)
    @test xuv_flux(c, 4.5e9) ≈ 4.4e-3 rtol = 0.1
    # A cold trap keeps the modern loss negligible (< 1 m of ocean per Gyr);
    # a moist greenhouse loses oceans, but no faster than the XUV allows.
    area = 4π * R^2
    today = escape_rate(c, 4.5e9, 288.0, 0.01, R, M) * 1e9 / 1000 / area
    @test today < 1
    hot = escape_rate(c, 1e7, 360.0, 0.3, R, M)
    @test hot > 1e3 * escape_rate(c, 1e7, 288.0, 0.3, R, M)
    @test escape_rate(c, 1e7, 600.0, 0.9, R, M) ≈ escape_rate(c, 1e7, 700.0, 0.9, R, M)
    @test escape_rate(c, 0.0, 400.0, 0.0, R, M) == 0
end

@testset "Continental crust" begin
    s = Surface()
    h = [3e4, 5e4, 9e4, 9e4]
    felsic = [0.0, 0.0, 0.0, 8e4]
    d = differentiate(h, felsic, s, 1e8)
    @test d.felsic[1] == 0 # thin crust stays mafic
    @test d.felsic[2] > 0 # thickened crust remelts into felsic
    @test d.h[3] ≈ s.max_crust # mafic root founders
    @test d.h .+ d.sunk ≈ h # nothing created
    @test d.felsic[4] >= 8e4 && d.h[4] >= 8e4 # continents do not founder
    # At equal thickness felsic crust stands higher.
    z = isostatic_elevation([4e4, 4e4], [0.0, 0.0], s, [1.0, 1.0]; felsic=[4e4, 0.0])
    @test z[1] - z[2] ≈ 4e4 * (s.crust_density - s.felsic_density) / s.mantle_density
end

@testset "Orogenic collapse" begin
    s = Surface()
    area = map_areas(8, 16, 6.371e6)
    h = fill(3e4, 8, 16)
    h[4, 5] = 3e5
    felsic = copy(h)
    c = collapse(h, felsic, s, area)
    @test maximum(c.h) <= s.max_crust * (1 + 1e-6)
    @test sum(c.h .* area) ≈ sum(h .* area)
    @test sum(c.felsic .* area) ≈ sum(felsic .* area)
end

@testset "Map smoothing" begin
    area = map_areas(16, 32, 1.0)
    h = zeros(16, 32)
    h[8, 5] = 1.0
    s = smooth_map(h, 0.2, area)
    @test sum(s .* area) ≈ sum(h .* area)
    @test maximum(s) < 1 && count(>(1e-3), s) > 4
    @test smooth_map(fill(2.0, 16, 32), 0.2, area) ≈ fill(2.0, 16, 32)
end

@testset "Regassing" begin
    s = Surface()
    nlat, nlon, R = 8, 16, 6.371e6
    area = map_areas(nlat, nlon, R)
    div = fill(-1e-8, nlat, nlon) # converging everywhere
    all_wet = trues(nlat, nlon)
    full = regassing_rate(div, all_wet, s, area)
    @test full ≈ 1e-8 * 4π * R^2 * s.hydrated_depth * s.crust_density * s.hydration * s.retention
    # Convergence on land carries no water; divergence carries none either.
    @test regassing_rate(div, falses(nlat, nlon), s, area) == 0
    @test regassing_rate(-div, all_wet, s, area) == 0
    half = [j <= nlat ÷ 2 for j in 1:nlat, _ in 1:nlon]
    @test regassing_rate(div, half, s, area) ≈ full / 2
end

@testset "Subduction" begin
    s = Surface()
    h = fill(2.0e4, 2, 2)
    felsic = [0.0 1.0e4; 0.0 1.0e4]
    div = [-1e-8 -1e-8; 1e-8 0.0]
    b = subduct(h, felsic, div, s, 1e7)
    consumed = 2.0e4 * (1 - exp(-0.1))
    @test b.h[1, 1] ≈ 2.0e4 - consumed * (1 - s.arc_fraction) # oceanic: sinks
    @test b.felsic[1, 1] ≈ s.arc_fraction * consumed # arc crust
    @test b.h[1, 2] ≈ 2.0e4 - 1.0e4 * (1 - exp(-0.1)) * (1 - s.arc_fraction)
    @test b.h[2, :] == h[2, :] # no convergence, no subduction
    @test b.h .+ b.sunk ≈ h # volume: kept or sunk
end

@testset "Sediment subduction" begin
    s = Surface()
    h = fill(2.0e4, 1, 2)
    felsic = fill(1.0e4, 1, 2)
    div = fill(-1e-8, 1, 2)
    b = subduct(h, felsic, div, s, 1e7; wet=[true false])
    lost = 1 - exp(-0.1)
    @test b.felsic[1, 1] ≈ 1.0e4 * (1 - lost) + s.arc_fraction * 1.0e4 * lost # sediment goes down
    @test b.felsic[1, 2] ≈ 1.0e4 + s.arc_fraction * 1.0e4 * lost # mountains stay
    @test b.h .+ b.sunk ≈ h
end

@testset "Collapse of a large plateau" begin
    s = Surface(; collapse_method=:sweep)
    nlat, nlon = 32, 64
    area = map_areas(nlat, nlon, 6.371e6)
    h = fill(1.0e4, nlat, nlon)
    h[10:20, 10:40] .= s.max_crust
    h[15, 25] = 3s.max_crust # a peak inside a wide plateau
    h[5, 50] = 1.5s.max_crust # and a separate one
    felsic = h ./ 2
    c = collapse(h, felsic, s, area)
    @test maximum(c.h) <= s.max_crust * (1 + 1e-9)
    @test sum(c.h .* area) ≈ sum(h .* area)
    @test sum(c.felsic .* area) ≈ sum(felsic .* area)
    @test all(c.felsic .<= c.h .* (1 + 1e-9))
    @test c.h[1, 1] == 1.0e4 # far away, untouched
end

@testset "Denudation" begin
    s = Surface(; denudation_time=1e9)
    area = ones(1, 3)
    h = [6.0e4 1.0e4 1.0e4]
    felsic = [6.0e4 0.0 0.0]
    z = [2000.0 -3000.0 -3000.0]
    wet = z .< 0
    d = denude(h, felsic, z, 0.0, wet, s, s.denudation_time, area)
    f = 1 - s.felsic_density / s.mantle_density
    removed = 2000 / f * (1 - exp(-1))
    @test d.h[1] ≈ 6.0e4 - removed
    @test d.h[2] ≈ 1.0e4 + removed / 2 # sediment on the seafloor
    @test sum(d.h) ≈ sum(h)
    @test sum(d.felsic) ≈ sum(felsic)
    # Sediment keeps the mix of its source: mafic land, then half felsic.
    for source in (0.0, 0.5)
        h = [6.0e4 1.0e4]
        felsic = [source * 6.0e4 0.0]
        d = denude(h, felsic, [2000.0 -3000.0], 0.0, [false true], s, s.denudation_time, ones(1, 2))
        @test sum(d.h) ≈ sum(h)
        @test sum(d.felsic) ≈ sum(felsic) atol = 1e-9
        @test d.felsic[2] ≈ source * (d.h[2] - 1.0e4) atol = 1e-9 # deposited mix
        @test all(0 .<= d.felsic .<= d.h)
    end
end

@testset "Collapse without room" begin
    # Saturation: the whole map above the limit; nothing can move, nothing is lost.
    for method in (:sweep, :relax)
        s = Surface(; collapse_method=method)
        area = ones(2, 3)
        h = fill(71000.0, 2, 3)
        felsic = h ./ 2
        c = collapse(h, felsic, s, area)
        @test sum(c.h .* area) ≈ sum(h .* area)
        @test sum(c.felsic .* area) ≈ sum(felsic .* area)
        @test c.stranded ≈ 6000 # reported, not hidden
    end
    # Partial room: two pixels below the limit take 1500 of the 6000 excess.
    s = Surface(; collapse_method=:sweep)
    area = ones(2, 4)
    h = fill(71500.0, 2, 4)
    h[:, 4] .= 69250.0
    felsic = h ./ 2
    c = collapse(h, felsic, s, area)
    @test sum(c.h) ≈ sum(h)
    @test sum(c.felsic) ≈ sum(felsic)
    @test all(c.h[:, 4] .≈ s.max_crust) # filled to the limit
    @test c.stranded ≈ 6 * 1500 - 2 * 750
    @test all(c.felsic .<= c.h .* (1 + 1e-12))
    # A second plateau two rings away is not drained by the first.
    h = fill(1.0e4, 1, 9)
    h[1, 2] = 80000.0
    h[1, 6] = 75000.0
    c = collapse(h, h ./ 2, s, ones(1, 9))
    @test sum(c.h) ≈ sum(h)
    @test maximum(c.h) <= s.max_crust * (1 + 1e-9)
    @test c.stranded == 0
end

@testset "F2 (#2): collapse stop reasons, replay and room" begin
    # Minimal cases, CPU Float64. Volumes conserved to 1e-12 of the map volume
    # (sums of 8192 pixels: ~1e-16 observed, room for reassociation).
    area = map_areas(64, 128, 6.371e6)
    s = Surface()
    L = s.max_crust
    plateau(thick, rad) =
        [hypot(j - 32, (k - 64) / 2) <= rad ? thick : 3.0e4 for j in 1:64, k in 1:128]
    conserved(a, b) = isapprox(sum(a .* area), sum(b .* area); rtol=1e-12)
    # Small plateau: :relax converges; a positive raw excess below the
    # tolerance (limit * 1e-9) remains, so raw excess alone is no proof of
    # exhaustion.
    h = plateau(7.5e4, 5)
    c = collapse(h, h, s, area; diagnostics=true)
    @test c.reason === :converged && c.passes < 2000
    @test c.excess.tolerant == 0 && 0 < c.excess.raw == c.stranded
    @test c.excess.max <= L * 1e-9
    @test conserved(c.h, h) && conserved(c.felsic, h)
    # Larger plateau: the 2000 passes run out; without the limit :relax
    # converges and :sweep leaves nothing either: exhaustion.
    h = plateau(1.0e5, 20)
    c = collapse(h, h, s, area; diagnostics=true)
    @test c.reason === :passes && c.passes == 2000 && c.excess.tolerant > 0
    r = collapse_replay(h, h, s, area; safety=100_000, stagnation=1000)
    @test r.relax.reason === :converged && r.relax.passes > 2000
    @test r.relax.excess.tolerant == 0 && r.sweep.excess.tolerant == 0
    @test r.capacity > r.input.tolerant
    @test conserved(r.relax.h, h) && conserved(r.sweep.h, h)
    # No room: the excess is larger than the room of the map. :relax
    # stagnates and :sweep keeps exactly the excess minus the room.
    h = plateau(1.2e5, 25)
    r = collapse_replay(h, h, s, area; safety=100_000, stagnation=1000)
    @test r.relax.reason === :stagnated && r.capacity < r.input.raw
    @test r.sweep.excess.raw ≈ r.input.raw - r.capacity rtol = 1e-9
    @test r.relax.excess.tolerant ≈ r.sweep.excess.tolerant rtol = 1e-6
    @test conserved(r.relax.h, h) && conserved(r.sweep.h, h)
    # The default collapse is unchanged by the diagnostics: same maps as
    # with an explicit stagnation check switched off.
    h = plateau(9.0e4, 15)
    c = collapse(h, h, s, area)
    @test c.h == PlanetGenesis.collapse_relax(h, h, s, area; stagnation=0).h
    # Without diagnostics=true the extra map sweeps are skipped.
    @test isnan(c.capacity) && isnothing(c.excess)
    @test c.h == collapse(h, h, s, area; diagnostics=true).h
    # Stagnation every 1 and every 2 passes, counting executed passes only.
    # Saturated map: every pixel above the limit, so no pass lowers the
    # excess; the check before pass 1 + interval stops it after `interval`
    # executed passes.
    sat = fill(L + 1.0e3, 64, 128)
    for every in (1, 2, 5)
        r = PlanetGenesis.collapse_relax(sat, sat, s, area; passes=100, stagnation=every)
        @test r.reason === :stagnated && r.passes == every
        @test conserved(r.h, sat)
    end
    # Convergent cases: the check never stops them (the excess can stay level
    # or rise for a pass while converging, but room is left), and the passes
    # (the last scan that moves nothing included) match the run without
    # checks.
    for (thick, rad) in ((7.5e4, 5), (9.0e4, 15))
        h = plateau(thick, rad)
        plain = PlanetGenesis.collapse_relax(h, h, s, area; passes=100_000)
        @test plain.reason === :converged
        for every in (1, 2)
            r = PlanetGenesis.collapse_relax(h, h, s, area; passes=100_000, stagnation=every)
            @test r.reason === :converged && r.passes == plain.passes && r.h == plain.h
        end
    end
    # No room with short intervals: it stops with the excess :sweep leaves.
    h = plateau(1.2e5, 25)
    sw = PlanetGenesis.collapse_sweep(h, h, s, area; diagnostics=true)
    for every in (1, 2)
        r = PlanetGenesis.collapse_relax(
            h, h, s, area; passes=100_000, stagnation=every, diagnostics=true
        )
        @test r.reason === :stagnated && r.passes < 100_000
        @test r.excess.tolerant ≈ sw.excess.tolerant rtol = 1e-6
        @test conserved(r.h, h)
    end
    # Out of passes: exactly `passes` executed.
    @test PlanetGenesis.collapse_relax(sat, sat, s, area; passes=7).passes == 7
    @test_throws ArgumentError PlanetGenesis.collapse_relax(h, h, s, area; stagnation=-1)
end

@testset "F2 (#2): crust coverage by area, not by pixel count" begin
    # Same pixel count, different latitude: one full row at the equator and
    # one at the pole cover very different areas of the sphere.
    nlat, nlon, R = 64, 128, 6.371e6
    area = map_areas(nlat, nlon, R)
    L = Surface().max_crust
    band(j) = (sin(-π / 2 + j * π / nlat) - sin(-π / 2 + (j - 1) * π / nlat)) / 2
    eq, pole = nlat ÷ 2, 1
    h = fill(L - 1e3, nlat, nlon)
    h[eq, :] .= L # at the limit, no excess
    h[pole, :] .= L + 1e3 # excess
    c = crust_coverage(h, L, area)
    @test c.ceiling_cells == 2nlon && c.excess_cells == nlon
    @test c.excess_fraction ≈ band(pole) rtol = 1e-12
    @test c.ceiling_fraction ≈ band(eq) + band(pole) rtol = 1e-12
    # Swapping the rows keeps the counts and inverts the areas.
    h2 = fill(L - 1e3, nlat, nlon)
    h2[pole, :] .= L
    h2[eq, :] .= L + 1e3
    c2 = crust_coverage(h2, L, area)
    @test (c2.ceiling_cells, c2.excess_cells) == (c.ceiling_cells, c.excess_cells)
    @test c2.excess_fraction ≈ band(eq) rtol = 1e-12
    @test c2.excess_fraction > 20 * c.excess_fraction
    # The tolerance of the collapse: 1e-9 above the limit is not excess,
    # 1e-9 below still counts as at the limit.
    h3 = fill(L * (1 - 0.5e-9), nlat, nlon)
    h3[eq, 1] = L * (1 + 0.5e-9)
    c3 = crust_coverage(h3, L, area)
    @test c3.ceiling_cells == nlat * nlon && c3.excess_cells == 0
    @test c3.ceiling_fraction ≈ 1 rtol = 1e-12
    @test crust_coverage(fill(L - 1, nlat, nlon), L, area).ceiling_fraction == 0
end

@testset "F2 (#2): distance from the excess to room" begin
    # Four-neighbour grid of the :relax collapse: east–west wrap, no step
    # across a pole; km along the grid at each pixel latitude.
    nlat, nlon, R = 64, 128, 6.371e6
    area = map_areas(nlat, nlon, R)
    L = Surface().max_crust
    ns = R * π / nlat / 1e3
    ew(j) = R * cos(PlanetGenesis.pixel_latitude(j, nlat)) * 2π / nlon / 1e3
    # One pixel above the limit, room all around: one step, the shorter of
    # the east–west and north–south steps.
    h = fill(3.0e4, nlat, nlon)
    h[20, 64] = 8.0e4
    d = crust_distance(h, L, area)
    @test d.cells == 1 && d.room == nlat * nlon - 1
    @test d.max_cells == 1
    @test d.mean_cells ≈ 1 rtol = 1e-12
    @test d.max_km ≈ min(ns, ew(20)) rtol = 1e-12
    # A band of 2r + 1 columns at the limit with excess at its centre: r + 1
    # steps east or west; north–south the band spans every row.
    r = 4
    h = fill(3.0e4, nlat, nlon)
    h[:, (64 - r):(64 + r)] .= L
    h[:, 64] .= L + 1.0e3
    d = crust_distance(h, L, area)
    @test d.max_cells == r + 1
    @test d.mean_cells ≈ r + 1 rtol = 1e-12
    # Longest at the equator (widest steps); there east is shorter than any
    # detour through the narrower rows near the poles.
    @test d.max_km ≈ (r + 1) * ew(nlat ÷ 2) rtol = 1e-12
    # East–west wrap: the same band across k = 1 gives the same distances.
    w = circshift(h, (0, 64))
    @test crust_distance(w, L, area).max_cells == r + 1
    # No step across the pole: room only in the other hemisphere's polar row,
    # excess in the first row: the path goes down every row (nlat - 1 steps).
    h = fill(L, nlat, nlon)
    h[1, 1] = L + 1.0e3
    h[nlat, 1] = 3.0e4
    @test crust_distance(h, L, area).max_cells == nlat - 1
    # No room at all: infinite distances.
    d = crust_distance(fill(L + 1.0e3, nlat, nlon), L, area)
    @test d.room == 0 && isinf(d.max_cells) && isinf(d.mean_km)
    # No excess: zero distances.
    d = crust_distance(fill(3.0e4, nlat, nlon), L, area)
    @test d.cells == 0 && d.max_cells == 0 && d.mean_km == 0
end

@testset "F2 (#2): erosion does not create excess above the crust limit" begin
    # Flux-form diffusion of the thickness with non-negative weights: from a
    # map at or below the limit it makes no excess (polar row included), and
    # an excess left above the limit is spread pixel by pixel without growing
    # (total to 1e-12) and without raising the maximum.
    R = 6.371e6
    area = map_areas(64, 128, R)
    s = Surface()
    L = s.max_crust
    for dt in (1e6, 1e7, 1e8)
        h = fill(2.0e4, 64, 128)
        h[32, 20:24] .= L
        h[1, 20:24] .= L
        e = erode(h, h .- 3.5e4, 0.0, s, dt, R, area)
        @test crust_excess(e, L, area).raw == 0
        @test sum(e .* area) ≈ sum(h .* area) rtol = 1e-12
        g = fill(L, 64, 128)
        g[30:34, 60:64] .= L + 2.0e3
        g[1, 1:10] .= L + 1.0e3
        f = erode(g, g .- 3.5e4, 0.0, s, dt, R, area)
        before, after = crust_excess(g, L, area), crust_excess(f, L, area)
        added = sum(max(max(f[i] - L, 0) - max(g[i] - L, 0), 0) * area[i] for i in eachindex(g))
        @test added > 0 # spread to the neighbours...
        @test after.raw <= before.raw * (1 + 1e-12) # ...but not created
        @test maximum(f) <= maximum(g)
        @test sum(f .* area) ≈ sum(g .* area) rtol = 1e-12
    end
end

@testset "Probe accounting" begin
    p = Probe()
    PlanetGenesis.probe_add!(p, :energy, 1.0, 0.5)
    PlanetGenesis.probe_add!(p, :energy, 2.0, 0.0)
    PlanetGenesis.probe_add!(p, Symbol("surface.collapse"), 0.25, 0.0)
    t = probe_table(p)
    @test [r.operation for r in t] == ["energy", "surface.collapse"]
    @test t[1].calls == 2 && t[1].host_seconds == 3.0 && t[1].wait_seconds == 0.5
    @test t[1].seconds == 3.5
    @test isempty(probe_table(probe_reset!(p)))
    @test Probe(; timing=false).timing == false
end
