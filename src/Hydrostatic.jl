"""
Equatorial section of a static unit sphere with uniform density.
Acceleration is -surface_gravity * position. Pressure is relative to the
surface. Fields are zero outside the mask and independent of composition.
"""
function hydrostatic_fields(s::PlanetState; surface_gravity::Real=1.0, density::Real=1.0)
    g, rho = Float64(surface_gravity), Float64(density)
    isfinite(g) && g >= 0 || throw(ArgumentError("invalid surface gravity"))
    isfinite(rho) && rho > 0 || throw(ArgumentError("invalid density"))
    gx, gy, pressure = (zeros(size(s.radius)) for _ in 1:3)
    n = size(s.radius, 1)
    for j in 1:n, i in 1:n
        s.mask[i, j] || continue
        gx[i, j] = -g * (2 * (i - 0.5) / n - 1)
        gy[i, j] = -g * (2 * (j - 0.5) / n - 1)
        pressure[i, j] = 0.5 * rho * g * (1 - s.radius[i, j]^2)
    end
    return (; gx, gy, pressure)
end
