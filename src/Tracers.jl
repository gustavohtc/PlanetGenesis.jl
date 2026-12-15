"Passive inventory per unit-mass cell. No feedback on bulk phase properties."
mutable struct TraceField
    mass::Array{Float64,3}
    buffer::Array{Float64,3}
    in_metal::Array{Float64,3}
    in_silicate::Array{Float64,3}
    metal_ratio::Float64
    solid_ratio::Float64
end

function TraceField(s::VolumeState; abundance=1e-6, metal_ratio=1.0, solid_ratio=1.0)
    partition_trace(abundance, 0.5, 0.5; metal_ratio, solid_ratio)
    q = Float64(abundance) .* s.mask
    TraceField(q, zero(q), zero(q), zero(q), metal_ratio, solid_ratio)
end

function prepare_trace!(a, s, c)
    copyto!(a.buffer, a.mass)
    for i in eachindex(a.mass)
        s.mask[i] || continue
        m = s.metal[i]
        f = liquid_fraction(s.temperature[i], c)
        # Silicate moves as a bulk mixture in the current exchange model.
        ds = (1 - f) * a.solid_ratio + f
        base = a.mass[i] / (m * a.metal_ratio + (1 - m) * ds)
        a.in_metal[i] = base * a.metal_ratio
        a.in_silicate[i] = base * ds
    end
end

function exchange_trace!(a, i, j, q)
    # Equal masses of metal and silicate move in opposite directions.
    delta = q * (q >= 0 ? a.in_metal[i] - a.in_silicate[j] : a.in_metal[j] - a.in_silicate[i])
    a.buffer[i] -= delta
    a.buffer[j] += delta
end

function check_tracers(s, tracers)
    for (i, a) in enumerate(tracers)
        size(a.mass) == size(s.mask) || throw(DimensionMismatch("trace size"))
        any(j -> tracers[j] === a, 1:(i - 1)) && throw(ArgumentError("duplicate tracer"))
    end
end

function step_traced!(s::VolumeState, c::Config, tracers::TraceField...)
    check_tracers(s, tracers)
    loss = thermal_exchange!(s, c)
    c.buoyancy > 0 && convect!(s, c, tracers)
    segregation_step!(s, c, tracers)
    s.iteration += 1
    loss
end
