# Positive faces of the mobile-cell graph. B maps flux to net outflow.
# Project buoyancy b onto ker(B) via B W B' p = B W b, u = W(b - B' p).
# Here p is the negative of conventional dynamic pressure in cell units.
struct MobileFace
    a::Int
    b::Int
    axis::Int
    weight::Float64
end

function laplacian!(y, x, faces)
    fill!(y, 0.0)
    @inbounds for f in faces
        q = f.weight * (x[f.a] - x[f.b])
        y[f.a] += q
        y[f.b] -= q
    end
end

"Reference Float64 solver, available without GPU packages."
struct CPU end
prepare_pressure(::CPU, faces, n) = nothing

"""
    lateral_anomaly(s, field)

Deviation of `field` from its mean over the cells at exactly the same distance
from the center. Cell centers have integer `n² r²`, so the groups are exact:
a radially symmetric field returns zero everywhere.
"""
function lateral_anomaly(s::VolumeState, field)
    n = size(s.mask, 1)
    key(I) = 1 + sum(d -> (2I[d] - 1 - n)^2, 1:3)
    total = zeros(3n^2 + 1)
    cells = zeros(Int, 3n^2 + 1)
    for I in CartesianIndices(s.mask)
        s.mask[I] || continue
        total[key(I)] += field[I]
        cells[key(I)] += 1
    end
    out = zero(field)
    for I in CartesianIndices(s.mask)
        s.mask[I] || continue
        k = key(I)
        out[I] = field[I] - total[k] / cells[k]
    end
    out
end

function pressure_projection(
    s::VolumeState, c::Config; reference=nothing, interior=nothing, melt=nothing, backend=CPU()
)
    T = s.temperature
    if reference !== nothing
        size(reference) == size(T) || throw(DimensionMismatch("reference temperature"))
    end
    # Composition acts through its deviation from the exact radial mean, so
    # any radially stratified state is in discrete hydrostatic balance.
    excess = c.compositional_buoyancy > 0 ? lateral_anomaly(s, s.metal) : nothing
    mobile(I) = isnothing(melt) ? T[I] > c.solidus : melt[I] > 0
    mobility(I) = isnothing(melt) ? relative_mobility(T[I], c) : c.mobility_floor^(1 - melt[I])
    n = size(T, 1)
    U = ntuple(_ -> zero(T), 3)
    r = zero(T)
    faces = MobileFace[]
    L = LinearIndices(T)
    for I in CartesianIndices(T)
        s.mask[I] && mobile(I) || continue
        for d in 1:3
            J = I + AXES3[d]
            checkbounds(Bool, T, J) && s.mask[J] && mobile(J) || continue
            w = 1.0
            if c.mobility_floor < 1
                # Harmonic average of relative mobilities (fixed permeability).
                a = mobility(I)
                bcell = mobility(J)
                w = 2a * bcell / (a + bcell)
            end
            push!(faces, MobileFace(L[I], L[J], d, w))
            anomaly = if reference === nothing
                (T[I] + T[J]) / 2 - c.initial_temperature
            else
                ((T[I] - reference[I]) + (T[J] - reference[J])) / 2
            end
            g = gravity_scale(interior, I, J, d)
            b = w * c.buoyancy * (2I[d] / n - 1) * anomaly * g
            if c.compositional_buoyancy > 0
                # Metal is denser than silicate: an excess of metal pulls inward.
                e = (excess[I] + excess[J]) / 2
                b -= w * c.compositional_buoyancy * (2I[d] / n - 1) * e * g
            end
            U[d][I] = b
            r[I] += b
            r[J] -= b
        end
    end
    solver = prepare_pressure(backend, faces, n)
    result = project_faces!(U, r, faces, n, solver)
    rotating_projection(result, interior, faces, n, solver)
end

rotating_projection(result, interior, faces, n, solver) = result

function solve_pressure!(::Nothing, r, faces, n)
    T = r
    # Each connected component has zero net RHS. CG from zero fixes its gauge.
    p = zero(T)
    v = copy(r)
    y = similar(v)
    rr = sum(abs2, r)
    tol = max(1e-12, min(1e-9, 1e-10 * sqrt(rr)))
    iterations = 0
    while sqrt(rr) > tol
        iterations += 1
        iterations <= max(500, 20n) || error("Pressure projection did not converge")
        laplacian!(y, v, faces)
        denom = 0.0
        @inbounds @simd for i in eachindex(v)
            denom += v[i] * y[i]
        end
        denom > 0 || error("Degenerate pressure solve")
        alpha = rr / denom
        @. p += alpha * v
        @. r -= alpha * y
        prev = rr
        rr = sum(abs2, r)
        @. v = r + (rr / prev) * v
    end
    p, iterations
end

function project_faces!(U, r, faces, n, solver=nothing)
    p, iterations = solve_pressure!(solver, r, faces, n)
    fill!(r, 0)
    for f in faces
        q = U[f.axis][f.a] - f.weight * (p[f.a] - p[f.b])
        U[f.axis][f.a] = q
        r[f.a] += q
        r[f.b] -= q
    end
    divergence = maximum(abs, r)
    divergence <= 1e-9 || error("Invalid projected divergence $divergence")
    (; fluxes=U, pressure=-p, divergence, iterations)
end

convection_fluxes(s::VolumeState, c::Config) = pressure_projection(s, c).fluxes

# Empirical inverse-viscosity ratio, uniform in the fully molten phase.
@inline relative_mobility(t, c) = c.mobility_floor^(1 - liquid_fraction(t, c))
