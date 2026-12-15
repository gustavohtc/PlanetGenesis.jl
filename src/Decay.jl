"""
    DecayChain(parent, daughter; half_life, heat)

Radioactive parent tracer that decays into a daughter tracer. `half_life` is
in model steps and `heat` is the dimensionless energy released per unit of
decayed parent inventory. Both tracers are ordinary `TraceField`s, so they are
advected and partitioned with their own metal/silicate affinities. Inventories
count atoms in parent-mass units: the mass defect is ignored.
"""
struct DecayChain
    parent::TraceField
    daughter::TraceField
    half_life::Float64
    heat::Float64
    function DecayChain(parent::TraceField, daughter::TraceField; half_life::Real, heat::Real)
        parent !== daughter || throw(ArgumentError("parent and daughter must differ"))
        size(parent.mass) == size(daughter.mass) || throw(DimensionMismatch("tracer sizes"))
        isfinite(half_life) && half_life > 0 || throw(ArgumentError("invalid half-life"))
        isfinite(heat) && heat >= 0 || throw(ArgumentError("invalid decay heat"))
        new(parent, daughter, half_life, heat)
    end
end

"Tracers of the chains, without repetition, in the order they first appear."
function chain_tracers(chains)
    out = TraceField[]
    for ch in chains, t in (ch.parent, ch.daughter)
        any(x -> x === t, out) || push!(out, t)
    end
    Tuple(out)
end

"""
    decay!(s, c, chains...; dt=1.0) -> heat

Decay every parent exactly over `dt` steps, move the decayed inventory to
the daughter and deposit its heat in the same cell as enthalpy. Returns the
total heat added. Apply after a transport step (operator splitting).
"""
function decay!(s::VolumeState, c::Config, chains::DecayChain...; dt::Real=1.0)
    isfinite(dt) && dt > 0 || throw(ArgumentError("invalid decay interval"))
    for ch in chains
        size(ch.parent.mass) == size(s.mask) || throw(DimensionMismatch("tracer size"))
    end
    total = 0.0
    for ch in chains
        fraction = -expm1(-log(2) * dt / ch.half_life)
        P, D = ch.parent.mass, ch.daughter.mass
        for i in eachindex(s.mask)
            s.mask[i] || continue
            decayed = P[i] * fraction
            decayed == 0 && continue
            P[i] -= decayed
            D[i] += decayed
            q = decayed * ch.heat
            if q != 0
                s.temperature[i] = temperature_from_enthalpy(enthalpy(s.temperature[i], c) + q, c)
                total += q
            end
        end
    end
    total
end

"""
    step_decaying!(s, c, chains...; reference=nothing)

One direct-model step (`step_traced!`) followed by `decay!`. With a
conductive `reference` the step uses `step_referenced!`; the reference
receives no decay heat, so heat-driven anomalies count as buoyancy.
Returns the boundary loss and the decay heat.
"""
function step_decaying!(s::VolumeState, c::Config, chains::DecayChain...; reference=nothing)
    tracers = chain_tracers(chains)
    loss = if isnothing(reference)
        step_traced!(s, c, tracers...)
    else
        step_referenced!(s, reference, c, tracers...).loss
    end
    heat = decay!(s, c, chains...)
    (; loss, heat)
end
