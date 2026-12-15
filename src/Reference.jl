"""
Experimental well-balanced background for a homogeneous cooling sphere.
Use only for radial initial conditions plus small thermal perturbations.
The reference is evolved on the identical staircase mask with conduction
alone. Its temperature approximates a radial hydrostatic background.
"""
function conduction_reference(c::Config)
    r = initialize_volume(c)
    r.temperature[r.mask] .= c.initial_temperature
    r.metal[r.mask] .= c.metal_fraction
    r
end

function step_referenced!(s::VolumeState, r::VolumeState, c::Config, tracers::TraceField...)
    s !== r && s.iteration == r.iteration && s.mask == r.mask ||
        throw(ArgumentError("reference must be distinct, synchronous and on the same mesh"))
    check_tracers(s, tracers)
    loss = thermal_exchange!(s, c)
    thermal_exchange!(r, c)
    p = pressure_projection(s, c; reference=r.temperature)
    convect!(s, c, tracers, p.fluxes)
    segregation_step!(s, c, tracers)
    s.iteration += 1
    r.iteration += 1
    rms = sqrt(sum(u -> sum(abs2, u), p.fluxes) / count(s.mask))
    (; loss, rms, divergence=p.divergence)
end
