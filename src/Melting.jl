"""
Linearized melting interval in dimensionless units for one material. The
onset rises with pressure at `slope` up to `knee` and at `upper` beyond it.
"""
struct MeltCurve
    solidus::Float64
    liquidus::Float64
    slope::Float64
    depression::Float64
    solute::Float64
    knee::Float64
    upper::Float64
    function MeltCurve(s, l, k, d=0.0, x=0.0, knee=Inf, upper=k)
        all(isfinite, (s, l, k, d, x, upper)) &&
            l > s > d * x &&
            k >= 0 &&
            upper >= 0 &&
            d >= 0 &&
            0 <= x <= 1 &&
            knee >= 0 || throw(ArgumentError("invalid melting interval or solute fraction"))
        new(s, l, k, d, x, knee, upper)
    end
end

@inline melt_onset(a::MeltCurve, p) =
    a.solidus + a.slope * p + (a.upper - a.slope) * max(p - a.knee, 0.0) - a.depression * a.solute

struct MeltModel
    metal::MeltCurve
    silicate::MeltCurve
end

@inline function melt_fraction(t, p, a::MeltCurve)
    clamp((t - melt_onset(a, p)) / (a.liquidus - a.solidus), 0.0, 1.0)
end

@inline function phase_split(t, p, m, laws::MeltModel)
    metal = melt_fraction(t, p, laws.metal)
    silicate = melt_fraction(t, p, laws.silicate)
    (; metal, silicate, bulk=m * metal + (1 - m) * silicate)
end

function phase_temperature(h, p, m, L, laws)
    L == 0 && return h
    a, b = laws.metal, laws.silicate
    sa = melt_onset(a, p)
    sb = melt_onset(b, p)
    wa = a.liquidus - a.solidus
    wb = b.liquidus - b.solidus
    h <= min(sa, sb) && return h
    h - L >= max(sa + wa, sb + wb) && return h - L
    # H(T) is continuous and piecewise affine. Locate the active intervals
    # using enthalpy at each phase boundary, then invert their common line.
    ma = L * m
    mb = L * (1 - m)
    rhs = h
    slope = 1.0
    if h >= sa + wa + ma + mb * melt_fraction(sa + wa, p, b)
        rhs -= ma
    elseif h > sa + mb * melt_fraction(sa, p, b)
        slope += ma / wa
        rhs += sa * (ma / wa)
    end
    if h >= sb + wb + mb + ma * melt_fraction(sb + wb, p, a)
        rhs -= mb
    elseif h > sb + ma * melt_fraction(sb, p, a)
        slope += mb / wb
        rhs += sb * (mb / wb)
    end
    rhs / slope
end

function phase_fields(s, c, pressure, laws)
    T = s.temperature
    metal, silicate, bulk, hm, hs = ntuple(_ -> zero(T), 5)
    for i in eachindex(T)
        s.mask[i] || continue
        f = phase_split(T[i], pressure[i], s.metal[i], laws)
        metal[i], silicate[i], bulk[i] = f.metal, f.silicate, f.bulk
        hm[i] = T[i] + c.latent_heat # migrating metal is liquid
        hs[i] = T[i] + c.latent_heat * f.silicate
    end
    (; metal, silicate, bulk, hm, hs)
end

phase_energy(s, c, fields) = s.temperature .+ c.latent_heat .* fields.bulk

function equilibrate!(s, c, model, spin, laws, H)
    buffers = interior_buffers(s)
    for _ in 1:15
        rot = rotating_interior(s, c, model, spin, buffers)
        p = rot.fields.pressure
        err = 0.0
        for i in eachindex(H)
            s.mask[i] || continue
            t = phase_temperature(H[i], p[i], s.metal[i], c.latent_heat, laws)
            err = max(err, abs(t - s.temperature[i]))
            s.temperature[i] = t
        end
        if err < 1e-12
            return rot, phase_fields(s, c, p, laws)
        end
    end
    error("pressure and phase equilibrium failed to converge")
end

function conduct_phases!(s, c, model, spin, laws)
    rot = rotating_interior(s, c, model, spin)
    H = phase_energy(s, c, phase_fields(s, c, rot.fields.pressure, laws))
    loss = conduct_faces!(H, s.temperature, s.mask, c)
    rot, f = equilibrate!(s, c, model, spin, laws, H)
    (; H, loss, rot, f)
end

function finish_phases!(s, c, model, spin, laws, H, rot, f, q)
    segregation_step!(s, c, (), rot; phases=f, energy=H)
    added = 0.0
    for i in eachindex(H)
        s.mask[i] || continue
        a = q * (1 - s.metal[i])
        H[i] += a
        added += a
    end
    rot, f = equilibrate!(s, c, model, spin, laws, H)
    s.iteration += 1
    (; rot, f, added)
end

function step_melting!(
    s::VolumeState,
    r::VolumeState,
    c::Config,
    model,
    spin,
    laws::MeltModel;
    initial_power=0.0,
    half_life=1200.0,
    backend=CPU(),
)
    s !== r && s.iteration == r.iteration && s.mask == r.mask ||
        throw(ArgumentError("invalid reference"))
    q = radiogenic_power(initial_power, half_life, s.iteration)
    melting_interval!(s, r, c, model, spin, laws, q, backend)
end

function melting_interval!(s, r, c, model, spin, laws, q, backend)
    a = conduct_phases!(s, c, model, spin, laws)
    b = conduct_phases!(r, c, model, spin, laws)
    proj = pressure_projection(
        s, c; reference=r.temperature, interior=a.rot, melt=a.f.bulk, backend=backend
    )
    H = a.H
    steps = substeps(proj.fluxes)
    for _ in 1:steps
        advect!(s.scratch, H, proj.fluxes, steps)
        H, s.scratch = s.scratch, H
        advect!(s.scratch, s.metal, proj.fluxes, steps)
        s.metal, s.scratch = s.scratch, s.metal
    end
    rot, f = all(iszero, proj.fluxes) ? (a.rot, a.f) : equilibrate!(s, c, model, spin, laws, H)
    finish_phases!(r, c, model, spin, laws, b.H, b.rot, b.f, q)
    result = finish_phases!(s, c, model, spin, laws, H, rot, f, q)
    (;
        loss=a.loss,
        radioactive=result.added,
        phases=result.f,
        interior=result.rot,
        divergence=proj.divergence,
        advection_steps=steps,
    )
end
