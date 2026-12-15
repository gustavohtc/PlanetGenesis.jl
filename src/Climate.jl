# Global (0D) climate: a grey atmosphere of water vapour and CO₂ over a
# surface ocean, forced by a faint young Sun and the interior heat flow, with
# the carbonate–silicate cycle. Coefficients are calibrated to two anchors
# (present Earth ≈ 288 K, a Venus-like 90 bar CO₂ atmosphere ≈ 700 K); this is
# a parameterization, not radiative transfer.

"""
Climate parameters. Optical depth τ = ((κ_w m_w^e_w)^q + (κ_c m_c^e_c)^q)^(1/q),
calibrated to 288 K today, a ~290 W/m² runaway limit and ~600 K under 100 bar
CO₂ with the early Sun (an ocean remains). Column masses
(kg/m²) of vapour m_w and CO₂ m_c. With an ocean, the vapour column is
`vapor_scale · humidity · p_sat(T)/g`; above the critical point all water is vapour.
"""
Base.@kwdef struct Climate
    solar_constant::Float64 = 1361.0
    solar_age::Float64 = 4.57e9 # Sun's age today; the planet forms with it
    albedo::Float64 = 0.3
    water_opacity::Float64 = 0.24 # per (kg/m²)^water_exponent
    water_exponent::Float64 = 0.38
    carbon_opacity::Float64 = 0.088 # per (kg/m²)^carbon_exponent
    carbon_exponent::Float64 = 0.45
    overlap::Float64 = 2.0 # τ = (τ_w^q + τ_c^q)^(1/q): overlapping bands
    humidity::Float64 = 0.77
    vapor_scale::Float64 = 0.2
    weathering::Float64 = 1.0e12 # kg CO₂/yr at 288 K and `reference_co2`
    reference_co2::Float64 = 40.0 # Pa
    weathering_temperature::Float64 = 13.7 # K, e-folding of the rate
    weathering_exponent::Float64 = 0.3
    max_weathering_boost::Float64 = 1.0e4 # caps the exponential far from 288 K
    recycling_time::Float64 = 1.0e9 # yr, carbonates returned at today's heat flow
    reference_heat_flow::Float64 = 4.7e13 # W
    freezing::Float64 = 273.15
    critical::Float64 = 647.0
    # Hydrogen escape from water: the smaller of the diffusion limit through
    # the cold trap and the energy limit of the young Sun's XUV.
    stratosphere_water::Float64 = 3.0e-6 # mixing ratio above the cold trap at 288 K
    moist_scale::Float64 = 7.5 # K: e-folding of that ratio (moist greenhouse near 340 K)
    diffusion_limit::Float64 = 2.5e17 # H atoms m⁻² s⁻¹ per unit H mixing ratio
    xuv_efficiency::Float64 = 0.15
end

# Faint young Sun, Gough (1981): S = S⊙ / (1 + 0.4 (1 - age/age⊙)). The planet
# forms 4.5e9 years before today, so at model time t the Sun's age is
# solar_age - 4.5e9 + t.
sun_age(c::Climate, t) = c.solar_age - 4.5e9 + t
faint_sun(c::Climate, t) = c.solar_constant / (1 + 0.4 * (1 - sun_age(c, t) / c.solar_age))

"""
XUV flux (W/m²) at 1 AU at model time `t` years (Ribas et al. 2005):
0.0297 τ^-1.23 with τ the Sun's age in Gyr, saturated below 0.1 Gyr.
"""
xuv_flux(c::Climate, t) = 0.0297 * max(sun_age(c, t) / 1e9, 0.1)^-1.23

molar_mass(name) = get(Dict("H2O" => 0.018, "CO2" => 0.044, "N2" => 0.028), name, 0.03)

"""
Water lost to space (kg/yr) by hydrogen escape, for vapour mole fraction
`vapor` at the surface and surface temperature T, on a planet of `radius` (m)
and `mass` (kg).
"""
function escape_rate(c::Climate, t, T, vapor, radius, mass)
    vapor <= 0 && return 0.0
    above = min(vapor, c.stratosphere_water * exp((T - 288.0) / c.moist_scale))
    hydrogen = 1.6735575e-27
    area = 4π * radius^2
    diffusion = c.diffusion_limit * 2above * area * hydrogen # kg H/s
    energy = c.xuv_efficiency * π * xuv_flux(c, t) * radius^3 / (GRAVITATIONAL_CONSTANT * mass)
    min(diffusion, energy) * 9 * SECONDS_PER_YEAR # water: 9 kg per kg of hydrogen
end

"Saturation vapour pressure of water (Pa), Clausius–Clapeyron with constant L."
saturation_pressure(T) = 610.78 * exp(5420.0 * (1 / 273.16 - 1 / T))

"Water vapour column (kg/m²) at surface temperature T for a total water column W."
function vapor_column(c::Climate, T, W, g)
    T >= c.critical && return W
    min(W, c.vapor_scale * c.humidity * saturation_pressure(T) / g)
end

function optical_depth(c::Climate, vapor, carbon)
    w = c.water_opacity * max(vapor, 0.0)^c.water_exponent
    k = c.carbon_opacity * max(carbon, 0.0)^c.carbon_exponent
    (w^c.overlap + k^c.overlap)^(1 / c.overlap)
end

"Outgoing longwave radiation (W/m²) from a surface at T."
outgoing(c::Climate, T, W, carbon, g) =
    STEFAN_BOLTZMANN * T^4 / (1 + 0.75 * optical_depth(c, vapor_column(c, T, W, g), carbon))

absorbed(c::Climate, t) = faint_sun(c, t) * (1 - c.albedo) / 4

"""
Surface temperature for interior conductance `h` (W/m²/K, area mean) to a
top-cell temperature `Ttop`: h (Ttop - T) = OLR(T) - ASR. The coldest root is
taken, so a temperate state is chosen whenever one exists.
"""
function surface_temperature(c::Climate, t, h, Ttop, W, carbon, g)
    asr = absorbed(c, t)
    f(T) = outgoing(c, T, W, carbon, g) - asr - h * (Ttop - T)
    lo = 50.0
    f(lo) >= 0 && return lo
    # Scan upward for the first sign change, then bisect.
    hi = lo
    while true
        next = hi * 1.02
        if f(next) >= 0 || next > max(Ttop, 5000.0)
            lo, hi = hi, next
            break
        end
        hi = next
    end
    for _ in 1:80
        mid = (lo + hi) / 2
        f(mid) >= 0 ? (hi = mid) : (lo = mid)
    end
    (lo + hi) / 2
end

"Water partition at T: vapour and ocean (kg) for total surface water `total`."
function water_split(c::Climate, T, total, area, g)
    vapor = vapor_column(c, T, total / area, g) * area
    (; vapor, ocean=total - vapor)
end

"""
CO₂ drawn into carbonates (kg/yr): Walker et al. (1981) with liquid water only,
the exponential capped at `max_weathering_boost`.
"""
function weathering_rate(c::Climate, T, pco2, ocean)
    (ocean > 0 && c.freezing <= T < c.critical) || return 0.0
    boost = min(exp((T - 288.0) / c.weathering_temperature), c.max_weathering_boost)
    c.weathering * boost * (max(pco2, 0.0) / c.reference_co2)^c.weathering_exponent
end

"Carbonate return to the atmosphere (kg/yr), faster with a higher heat flow."
recycling_rate(c::Climate, carbonates, heat_flow) =
    carbonates / c.recycling_time * max(heat_flow, 0.0) / c.reference_heat_flow
