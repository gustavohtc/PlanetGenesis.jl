# Darcy–Boussinesq in cell units. Circulation around a square of cell
# centers eliminates the pressure gradient. Positive circulation is CCW.
function streamfunction(s::PlanetState, c::Config)
    T = s.temperature
    n = size(T, 1)
    psi = zeros(n + 1, n + 1)
    rhs = similar(psi)
    active = CartesianIndex{2}[]
    scale = 0.0
    for j in 1:(n - 1), i in 1:(n - 1)
        s.mask[i, j] && s.mask[i + 1, j] && s.mask[i, j + 1] && s.mask[i + 1, j + 1] || continue
        a, b, d, e = T[i, j], T[i + 1, j], T[i, j + 1], T[i + 1, j + 1]
        min(a, b, d, e) > c.solidus || continue
        x, y = 2i / n - 1, 2j / n - 1
        k = CartesianIndex(i + 1, j + 1)
        rhs[k] = 0.5 * c.buoyancy * (x * ((a - d) + (b - e)) + y * ((b - a) + (e - d)))
        scale = max(scale, abs(rhs[k]))
        push!(active, k)
    end
    scale <= 32eps(Float64) * c.buoyancy && return psi
    # SOR for -Laplacian(psi) = curl(buoyancy), zero on fixed boundaries.
    omega = 2 / (1 + sin(pi / n))
    ex, ey = CartesianIndex(1, 0), CartesianIndex(0, 1)
    for sweep in 1:(20n)
        err = 0.0
        for k in active
            r = rhs[k] + psi[k - ex] + psi[k + ex] + psi[k - ey] + psi[k + ey] - 4psi[k]
            psi[k] += omega * r / 4
            err = max(err, abs(r))
        end
        err <= 1e-7 * scale && return psi
    end
    error("Convection solve did not converge")
end

"Outgoing signed face flux in each positive axis direction, in cells per step."
function convection_fluxes(s::PlanetState, c::Config)
    p = streamfunction(s, c)
    return (diff(p[2:end, :]; dims=2), -diff(p[:, 2:end]; dims=1))
end

# Each positive face belongs to its lower-index cell. Exterior flux is zero.
function substeps(fluxes)
    peak = 0.0
    for I in CartesianIndices(first(fluxes))
        out = 0.0
        for (d, F) in enumerate(fluxes)
            out += max(F[I], 0.0)
            if I[d] > 1
                out -= min(F[I - oneunit_axis(I, d)], 0.0)
            end
        end
        peak = max(peak, out)
    end
    isfinite(peak) || error("Nonfinite flow")
    peak <= 0.8 * 256 || throw(StepTooLarge("Excessive flow; reduce buoyancy"))
    return max(1, ceil(Int, peak / 0.8))
end

oneunit_axis(::CartesianIndex{N}, d) where {N} = CartesianIndex(ntuple(i -> Int(i == d), N))

function advect!(dest, field, fluxes, steps)
    copyto!(dest, field)
    for (d, F) in enumerate(fluxes)
        for I in CartesianIndices(F)
            f = F[I] / steps
            iszero(f) && continue
            J = I + oneunit_axis(I, d)
            transfer = f * (f > 0 ? field[I] : field[J])
            dest[I] -= transfer
            dest[J] += transfer
        end
    end
end

function convect!(s, c, tracers=(), fluxes=convection_fluxes(s, c))
    steps = substeps(fluxes)
    c.latent_heat > 0 && convert_field!(s, c, enthalpy)
    for _ in 1:steps
        advect!(s.scratch, s.temperature, fluxes, steps)
        s.temperature, s.scratch = s.scratch, s.temperature
        advect!(s.scratch, s.metal, fluxes, steps)
        s.metal, s.scratch = s.scratch, s.metal
        for trace in tracers
            advect!(trace.buffer, trace.mass, fluxes, steps)
            trace.mass, trace.buffer = trace.buffer, trace.mass
        end
    end
    c.latent_heat > 0 && convert_field!(s, c, temperature_from_enthalpy)
end
