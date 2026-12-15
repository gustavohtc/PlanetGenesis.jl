"""
Dimensionless sensitivity study. Initial radioactive power per unit silicate
and half-life in steps. Gravity factor scales the metal/silicate density
contrast times potential, expressed in units of sensible heat.
"""
Base.@kwdef struct Heating
    initial_power::Float64 = 0.0
    half_life::Float64 = 1000.0
    gravity_factor::Float64 = 0.0
end

function heating_step!(s::VolumeState, c::Config, h::Heating)
    h.initial_power >= 0 &&
        isfinite(h.initial_power) &&
        h.half_life > 0 &&
        isfinite(h.half_life) &&
        h.gravity_factor >= 0 &&
        isfinite(h.gravity_factor) || throw(ArgumentError("invalid heat source"))
    c.buoyancy == 0 || throw(ArgumentError("isolated conduction experiment only"))
    before = thermal_content(s, c)
    loss = thermal_exchange!(s, c)
    old = copy(s.metal)
    segregation_step!(s, c)
    power = radiogenic_power(h.initial_power, h.half_life, s.iteration)
    radioactive = 0.0
    delta = 0.0
    metal_sum = 0.0
    for i in eachindex(s.mask)
        s.mask[i] || continue
        delta += 0.5 * (old[i] - s.metal[i]) * s.radius[i]^2
        metal_sum += s.metal[i]
    end
    # Closed-system change in relative gravitational energy. Redistribute
    # globally by metal mass, a diagnostic closure, not local dissipation.
    gravitational = h.gravity_factor * delta
    rate = metal_sum > 0 ? gravitational / metal_sum : 0.0
    for i in eachindex(s.mask)
        s.mask[i] || continue
        q = power * (1 - s.metal[i])
        radioactive += q
        added = q + rate * s.metal[i]
        if added != 0
            s.temperature[i] = temperature_from_enthalpy(enthalpy(s.temperature[i], c) + added, c)
        end
    end
    s.iteration += 1
    after = thermal_content(s, c)
    (;
        before,
        after,
        loss,
        radioactive,
        gravitational,
        residual=after - before + loss - radioactive - gravitational,
    )
end

"Integrated radiogenic heat per unit silicate on [time, time+dt]."
function radiogenic_power(initial_power, half_life, iteration, dt=1.0)
    isfinite(initial_power) &&
        initial_power >= 0 &&
        isfinite(half_life) &&
        half_life > 0 &&
        isfinite(iteration) &&
        iteration >= 0 &&
        isfinite(dt) &&
        dt > 0 || throw(ArgumentError("invalid radioactive decay parameters"))
    lambda = log(2) / half_life
    isfinite(lambda) && lambda > 0 || throw(ArgumentError("invalid decay constant"))
    initial_power * exp(-lambda * iteration) * (-expm1(-lambda * dt) / lambda)
end

function deposit_heat!(s, c, q)
    total = 0.0
    q == 0 && return total
    for i in eachindex(s.mask)
        s.mask[i] || continue
        added = q * (1 - s.metal[i])
        total += added
        s.temperature[i] = temperature_from_enthalpy(enthalpy(s.temperature[i], c) + added, c)
    end
    total
end

"""
Opt-in radiogenic control. Advance the reference metal field by segregation
alone so both backgrounds see identical heating in the zero-noise limit.
Use from step zero, or resume both states from the same experiment.
"""
function step_radiogenic!(
    s::VolumeState, r::VolumeState, c::Config; initial_power::Real, half_life::Real
)
    q = radiogenic_power(initial_power, half_life, s.iteration)
    result = step_referenced!(s, r, c)
    segregation_step!(r, c)
    heat = deposit_heat!(s, c, q)
    deposit_heat!(r, c, q)
    (; result..., radioactive=heat)
end
