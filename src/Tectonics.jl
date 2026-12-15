# Surface tectonics on a latitude × longitude map (pixel centres at
# lat = -π/2 + (j - ½)π/nlat, lon = (k - ½)2π/nlon, as the device crust map).
# The crust is carried by the tangential velocity of the top of the convecting
# mantle: it thickens where the flow converges (mountain belts over
# downwellings) and thins where it diverges. Erosion diffuses relief, Airy
# isostasy turns thickness into elevation and the ocean fills the lowest
# ground up to the level that holds its volume.

"Tectonic and surface parameters."
Base.@kwdef struct Surface
    crust_density::Float64 = 2900.0
    mantle_density::Float64 = 3300.0 # uppermost mantle
    erosion::Float64 = 100.0 # m²/yr, relief diffusivity on land
    submarine_erosion::Float64 = 10.0 # m²/yr below sea level
    thermal_depth::Float64 = 2.0e5 # m, depth over which mantle anomalies lift the surface
    expansivity::Float64 = 3.0e-5
    max_crust::Float64 = 7.0e4 # m: deeper mafic crust turns to eclogite and delaminates
    # Continental (felsic) crust: remelting of thickened mafic crust makes it;
    # it is light and never founders, so continents accumulate.
    felsic_density::Float64 = 2700.0
    rework_thickness::Float64 = 4.0e4 # m
    rework_rate::Float64 = 5.0e-9 # 1/yr, of the mafic crust above that thickness
end

pixel_latitude(j, nlat) = -π / 2 + (j - 0.5) * π / nlat
pixel_longitude(k, nlon) = (k - 0.5) * 2π / nlon

"Pixel areas (m²) of an nlat × nlon map on a sphere of radius R."
function map_areas(nlat, nlon, R)
    band(j) = sin(-π / 2 + j * π / nlat) - sin(-π / 2 + (j - 1) * π / nlat)
    [R^2 * (2π / nlon) * band(j) for j in 1:nlat, _ in 1:nlon]
end

# Bilinear sample at (lat, lon), periodic in longitude; across a pole the
# neighbouring row is the one half a turn away.
function sample_map(h, lat, lon)
    nlat, nlon = size(h)
    y = (lat + π / 2) / π * nlat + 0.5
    x = mod(lon, 2π) / 2π * nlon + 0.5
    j0 = floor(Int, y)
    k0 = floor(Int, x)
    fy, fx = y - j0, x - k0
    function at(j, k)
        if j < 1
            j, k = 1 - j, k + nlon ÷ 2
        elseif j > nlat
            j, k = 2nlat + 1 - j, k + nlon ÷ 2
        end
        h[j, mod1(k, nlon)]
    end
    (1 - fy) * ((1 - fx) * at(j0, k0) + fx * at(j0, k0 + 1)) +
    fy * ((1 - fx) * at(j0 + 1, k0) + fx * at(j0 + 1, k0 + 1))
end

"Horizontal divergence (1/yr) of the east/north velocity (m/yr)."
function map_divergence(ve, vn, R)
    nlat, nlon = size(ve)
    dlat, dlon = π / nlat, 2π / nlon
    d = similar(ve)
    for j in 1:nlat, k in 1:nlon
        c = cos(pixel_latitude(j, nlat))
        east = (ve[j, mod1(k + 1, nlon)] - ve[j, mod1(k - 1, nlon)]) / (2dlon)
        flux(jj) = vn[jj, k] * cos(pixel_latitude(jj, nlat))
        # One-sided at the polar rows, where cos(lat) vanishes beyond them.
        north = if j == 1
            (flux(2) - flux(1)) / dlat
        elseif j == nlat
            (flux(nlat) - flux(nlat - 1)) / dlat
        else
            (flux(j + 1) - flux(j - 1)) / (2dlat)
        end
        d[j, k] = (east + north) / (R * c)
    end
    d
end

"""
Carry the crust thickness `h` (m) for `dt` years with velocity (m/yr): a
semi-Lagrangian step along great circles plus the thickening -h∇·v, then a
rescale that keeps the crust volume exactly.
"""
function advect_crust(h, ve, vn, dt, R, area)
    nlat, nlon = size(h)
    speed = maximum(sqrt.(ve .^ 2 .+ vn .^ 2))
    speed * dt == 0 && return copy(h)
    pixel = π * R / nlat
    steps = max(1, ceil(Int, speed * dt / pixel))
    tau = dt / steps
    div = map_divergence(ve, vn, R)
    volume = sum(h .* area)
    for _ in 1:steps
        next = similar(h)
        for j in 1:nlat, k in 1:nlon
            lat, lon = pixel_latitude(j, nlat), pixel_longitude(k, nlon)
            p = (cos(lat) * cos(lon), cos(lat) * sin(lon), sin(lat))
            e = (-sin(lon), cos(lon), 0.0)
            nv = (-sin(lat) * cos(lon), -sin(lat) * sin(lon), cos(lat))
            v = hypot(ve[j, k], vn[j, k])
            if v == 0
                q = p
            else
                t = (ve[j, k] .* e .+ vn[j, k] .* nv) ./ v
                a = v * tau / R
                q = p .* cos(a) .- t .* sin(a)
            end
            back = sample_map(h, asin(clamp(q[3], -1, 1)), atan(q[2], q[1]))
            next[j, k] = max(back * exp(-div[j, k] * tau), 0.0)
        end
        h = next
    end
    total = sum(h .* area)
    total > 0 ? h .* (volume / total) : h
end

"""
Isostatic elevation (m) relative to the mean, for total crust `h` of which
`felsic` is continental, plus the thermal buoyancy of the mantle below.
"""
function isostatic_elevation(h, theta, s::Surface, area; felsic=zero(h))
    fm = 1 - s.crust_density / s.mantle_density
    ff = 1 - s.felsic_density / s.mantle_density
    z = @. fm * (h - felsic) + ff * felsic
    mean = sum(z .* area) / sum(area)
    @. z - mean + s.expansivity * s.thermal_depth * theta
end

"""
Differentiate and recycle for `dt` years: mafic crust above
`rework_thickness` partly turns felsic; mafic crust beyond `max_crust` founders.
Returns the new total and felsic maps and the delaminated thickness map.
"""
function differentiate(h, felsic, s::Surface, dt)
    mafic = h .- felsic
    made = @. min(mafic, max(h - s.rework_thickness, 0.0) * -expm1(-s.rework_rate * dt))
    felsic = felsic .+ made
    mafic = mafic .- made
    sunk = @. min(max(mafic + felsic - s.max_crust, 0.0), mafic)
    (h=mafic .- sunk .+ felsic, felsic, sunk)
end

"Sea level (m) at which the ocean of `volume` m³ fills the lowest ground."
function sea_level(z, area, volume)
    volume <= 0 && return minimum(z) - 1.0
    stored(level) = sum(max(level - zz, 0.0) * a for (zz, a) in zip(z, area))
    lo, hi = minimum(z), maximum(z) + volume / sum(area)
    for _ in 1:100
        mid = (lo + hi) / 2
        stored(mid) < volume ? (lo = mid) : (hi = mid)
    end
    (lo + hi) / 2
end

"""
Erode for `dt` years: the crust moves down the elevation gradient, faster on
land than below `level`, conserving its volume. Longitude steps are never
shorter than latitude steps, which keeps the polar rows stable.
"""
function erode(h, z, level, s::Surface, dt, R, area)
    nlat, nlon = size(h)
    f = 1 - s.crust_density / s.mantle_density
    dlat = π * R / nlat
    K = [z[j, k] > level ? s.erosion : s.submarine_erosion for j in 1:nlat, k in 1:nlon]
    steps = max(1, ceil(Int, 4 * maximum(K) * f * dt / dlat^2))
    tau = dt / steps
    for _ in 1:steps
        flow = zeros(nlat, nlon)
        for j in 1:nlat, k in 1:nlon
            c = cos(pixel_latitude(j, nlat))
            dlon = max(2π * R * c / nlon, dlat)
            # East face: flux per unit length times face length.
            kk = mod1(k + 1, nlon)
            q = (K[j, k] + K[j, kk]) / 2 * f * (h[j, k] - h[j, kk]) / dlon * dlat
            flow[j, k] -= q
            flow[j, kk] += q
            if j < nlat
                cn = cos(pixel_latitude(j + 0.5, nlat))
                q =
                    (K[j, k] + K[j + 1, k]) / 2 * f * (h[j, k] - h[j + 1, k]) / dlat *
                    (2π * R * cn / nlon)
                flow[j, k] -= q
                flow[j + 1, k] += q
            end
        end
        h = max.(h .+ tau .* flow ./ area, 0.0)
    end
    h
end

"""
Gravitational collapse: crust thicker than `max_crust` (in practice the
felsic crust, which does not founder) spreads to its four neighbours until no
pixel exceeds the limit. Volumes are conserved; felsic crust moves with its
share of the column. Returns the new total and felsic maps.
"""
function collapse(h, felsic, s::Surface, area; passes=200)
    h, felsic = copy(h), copy(felsic)
    nlat, nlon = size(h)
    limit = s.max_crust
    for _ in 1:passes
        maximum(h) <= limit * (1 + 1e-9) && break
        for j in 1:nlat, k in 1:nlon
            excess = h[j, k] - limit
            excess > 0 || continue
            share = felsic[j, k] / h[j, k]
            volume = excess * area[j, k]
            neighbours = ((j, mod1(k - 1, nlon)), (j, mod1(k + 1, nlon)))
            j > 1 && (neighbours = (neighbours..., (j - 1, k)))
            j < nlat && (neighbours = (neighbours..., (j + 1, k)))
            part = volume / length(neighbours)
            for (a, b) in neighbours
                h[a, b] += part / area[a, b]
                felsic[a, b] += share * part / area[a, b]
            end
            h[j, k] = limit
            felsic[j, k] -= share * excess
        end
    end
    (; h, felsic)
end
