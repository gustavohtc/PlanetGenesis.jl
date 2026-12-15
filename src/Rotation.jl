"Axial angular momentum in units M R² sqrt(G M/R³), with a fixed +z axis."
struct Rotation
    momentum::Float64
    drag_time::Float64
    function Rotation(momentum, drag_time)
        isfinite(momentum) && isfinite(drag_time) && drag_time >= 0 ||
            throw(ArgumentError("invalid angular momentum or drag time"))
        new(momentum, drag_time)
    end
end

function axial_inertia(density)
    n = size(density, 1)
    moment = 0.0
    for I in CartesianIndices(density)
        moment += density[I] * (coord(I[1], n)^2 + coord(I[2], n)^2)
    end
    moment / sum(density)
end

function initialize_rotation(s, c, model=InteriorModel(); omega=0.15, drag_time=0.5)
    f = interior_fields(s, c, model; omega2=omega^2)
    Rotation(omega * axial_inertia(f.density), drag_time)
end

struct RotatingInterior{T}
    fields::T
    inertia::Float64
    omega::Float64
    coriolis::Float64
end

function rotating_interior(s, c, model, spin::Rotation, buffers=interior_buffers(s))
    out = solve_interior(s, c, model, (spin.momentum / 0.4)^2, spin.momentum, buffers)
    omega = spin.momentum / out.inertia
    k = 2omega * spin.drag_time
    abs(k) < 0.8 || throw(ArgumentError("Coriolis iteration requires |2Ωτ| < 0.8"))
    minimum(out.fields.factor[i] for i in eachindex(s.mask) if s.mask[i]) > omega^2 ||
        error("effective gravity reverses at equator")
    RotatingInterior(out.fields, out.inertia, omega, k)
end

@inline function gravity_scale(rot::RotatingInterior, I, J, d)
    gravity_scale(rot.fields, I, J, d) - (d == 3 ? 0.0 : rot.omega^2)
end

# Interpolate each transverse component to a face using the four adjacent
# faces. The two stencils are transposes, so the deflection does no work.
@inline function transverse(U, f, n)
    stride = f.axis == 1 ? n : 1
    v = U[3 - f.axis]
    below = ((f.a - 1) ÷ stride) % n != 0
    (v[f.a] + v[f.b] + (below ? v[f.a - stride] + v[f.b - stride] : 0.0)) / 4
end

# Neumann series of the projected Darcy-Coriolis operator. Every correction
# has zero normal boundary flux and is projected before entering the sum.
function rotating_projection(result, rot::RotatingInterior, faces, n, solver)
    k = rot.coriolis
    k == 0 && return result
    total = result.fluxes
    term = total
    p = result.pressure
    it = result.iterations
    scale = maximum(u -> maximum(abs, u), total)
    scale == 0 && return result
    r = zero(p)
    for _ in 1:100
        fill!(r, 0)
        inc = ntuple(_ -> zero(p), 3)
        for f in faces
            f.axis == 3 && continue
            q = (f.axis == 1 ? k : -k) * f.weight * transverse(term, f, n)
            inc[f.axis][f.a] = q
            r[f.a] += q
            r[f.b] -= q
        end
        correction = project_faces!(inc, r, faces, n, solver)
        it += correction.iterations
        p .+= correction.pressure
        for d in 1:3
            total[d] .+= inc[d]
        end
        term = inc
        if maximum(u -> maximum(abs, u), inc) <= max(1e-11, scale * 1e-6)
            fill!(r, 0)
            for f in faces
                q = total[f.axis][f.a]
                r[f.a] += q
                r[f.b] -= q
            end
            divergence = maximum(abs, r)
            divergence <= 1e-9 || error("divergent rotating flow")
            return (; fluxes=total, pressure=p, iterations=it, divergence)
        end
    end
    error("Darcy-Coriolis iteration failed")
end

function step_rotating!(
    s::VolumeState,
    r::VolumeState,
    c::Config,
    model,
    spin::Rotation;
    initial_power=0.0,
    half_life=1200.0,
    backend=CPU(),
)
    s !== r && s.iteration == r.iteration && s.mask == r.mask ||
        throw(ArgumentError("invalid reference"))
    q = radiogenic_power(initial_power, half_life, s.iteration)
    loss = thermal_exchange!(s, c)
    thermal_exchange!(r, c)
    f = rotating_interior(s, c, model, spin)
    proj = pressure_projection(s, c; reference=r.temperature, interior=f, backend)
    convect!(s, c, (), proj.fluxes)
    segregation_step!(s, c, (), f)
    segregation_step!(r, c, (), rotating_interior(r, c, model, spin))
    heat = deposit_heat!(s, c, q)
    deposit_heat!(r, c, q)
    s.iteration += 1
    r.iteration += 1
    (; loss, radioactive=heat, divergence=proj.divergence, fluxes=proj.fluxes)
end
