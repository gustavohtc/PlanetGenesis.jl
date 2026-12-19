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
    # Regassing: seafloor consumed at convergent zones carries its hydrated
    # crust down (altered basalt and serpentinite); part of the water survives
    # slab dehydration and returns to the mantle.
    hydrated_depth::Float64 = 7.0e3 # m of crust that reacts with seawater
    hydration::Float64 = 0.02 # mass fraction of bound water in it
    retention::Float64 = 0.25 # fraction carried past the arc into the mantle
    # Subduction: dense mafic crust is consumed where the flow converges
    # instead of piling up; the slab's melts add felsic arc crust.
    arc_fraction::Float64 = 0.15 # of the subducted mafic volume
    # Denudation: rivers wear land down toward sea level (continental
    # freeboard); the rock removed is ~0.05 mm/yr for Earth's ~800 m.
    # Inf turns it off (the 6a66ddc control); 1e9 is the variant under study.
    denudation_time::Float64 = Inf # yr, e-folding of the height above sea level
    # Collapse of crust beyond `max_crust`: :relax spreads the excess to the
    # four neighbours, pass after pass (the 6a66ddc control); :sweep pours each
    # plateau's excess into the rings around it in one pass (faster).
    collapse_method::Symbol = :relax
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

"""
Horizontal divergence (1/yr) of the east/north velocity (m/yr), in finite-volume
form: the net outflow through the pixel's faces over its area. The face lengths
vanish at the poles, so the polar pixels stay bounded.
"""
function map_divergence(ve, vn, R)
    nlat, nlon = size(ve)
    dlat, dlon = π / nlat, 2π / nlon
    d = similar(ve)
    for j in 1:nlat, k in 1:nlon
        south = -π / 2 + (j - 1) * dlat
        north = south + dlat
        area = R^2 * dlon * (sin(north) - sin(south))
        side = R * dlat
        east = (ve[j, k] + ve[j, mod1(k + 1, nlon)]) / 2 * side
        west = (ve[j, k] + ve[j, mod1(k - 1, nlon)]) / 2 * side
        up = j < nlat ? (vn[j, k] + vn[j + 1, k]) / 2 * R * dlon * cos(north) : 0.0
        down = j > 1 ? (vn[j, k] + vn[j - 1, k]) / 2 * R * dlon * cos(south) : 0.0
        # Polar filter: the east-west difference is taken over at least a
        # latitude step, or the narrow polar pixels amplify velocity noise.
        width = dlon * (sin(north) - sin(south)) / dlat
        filter = width / max(width, dlat)
        d[j, k] = ((east - west) * filter + up - down) / area
    end
    d
end

"""
Subduction for `dt` years: where the surface flow converges (∇·v < 0) the
mafic crust sinks instead of thickening, undoing the advective thickening of
its share; `arc_fraction` of it returns as felsic arc crust. Buoyant felsic
crust keeps piling up into mountain belts on land, but below sea level (`wet`)
it is eroded sediment riding on the plate and goes down with it. Returns the
new maps and the sunk thickness (m).
"""
function subduct(h, felsic, div, s::Surface, dt; wet=falses(size(h)))
    keep = exp.(min.(div, 0.0) .* dt)
    mafic = max.(h .- felsic, 0.0)
    consumed = mafic .* (1 .- keep)
    sediment = ifelse.(wet, felsic .* (1 .- keep), 0.0)
    arc = s.arc_fraction .* consumed
    felsic = felsic .- sediment .+ arc
    consumed = consumed .+ sediment
    h = h .- consumed .+ arc
    (; h, felsic, sunk=consumed .- arc)
end

"""
Denudation for `dt` years: land loses height above sea level over
`denudation_time` (with isostatic rebound, a thickness (z - level)/f lowers
it by z - level). The debris is spread as an even layer of sediment over the
seafloor (`wet`), where subduction can carry it down. The sediment keeps the
mix of its sources: the felsic volume is conserved as well as the total.
"""
function denude(h, felsic, z, level, wet, s::Surface, dt, area)
    f = 1 - s.felsic_density / s.mantle_density
    above = max.(z .- level, 0.0)
    removed = min.(above ./ f .* (1 - exp(-dt / s.denudation_time)), h)
    share = map((a, b) -> b > 0 ? a / b : 0.0, felsic, h)
    volume = sum(removed .* area)
    seafloor = sum(area[wet])
    (volume == 0 || seafloor == 0) && return (; h, felsic)
    layer = volume / seafloor
    felsic_layer = sum(share .* removed .* area) / seafloor
    h = h .- removed .+ ifelse.(wet, layer, 0.0)
    felsic = felsic .- share .* removed .+ ifelse.(wet, felsic_layer, 0.0)
    (; h, felsic)
end

"""
Water (kg/yr) carried into the mantle by subducting seafloor: the area
consumed where the surface flow converges (∇·v < 0) under the ocean, times
its hydrated crust. Convergence on land carries none, so the ocean regulates
itself through the land it leaves exposed.
"""
function regassing_rate(div, wet, s::Surface, area)
    consumed = sum(max(-div[i], 0.0) * area[i] for i in eachindex(div) if wet[i]; init=0.0)
    consumed * s.hydrated_depth * s.crust_density * s.hydration * s.retention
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
    div = map_divergence(ve, vn, R)
    # Substeps: at most a pixel of travel and a 20% thickness change each.
    steps = clamp(
        max(ceil(Int, speed * dt / pixel), ceil(Int, maximum(abs, div) * dt / 0.2)), 1, 64
    )
    tau = dt / steps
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
    order = sortperm(vec(z))
    zs, as = vec(z)[order], vec(area)[order]
    # Stored volume is piecewise linear in the level: walk up the sorted ground.
    wet, stored = 0.0, 0.0
    for i in eachindex(zs)
        wet += as[i]
        top = i < length(zs) ? zs[i + 1] : Inf
        room = stored + wet * (top - zs[i])
        if room >= volume
            return zs[i] + (volume - stored) / wet
        end
        stored = room
    end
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
            true_dlon = 2π * R * c / nlon
            dlon = max(true_dlon, dlat)
            # East face: flux per unit length times face length, with the
            # polar filter (no longitude step shorter than a latitude step).
            kk = mod1(k + 1, nlon)
            q =
                (K[j, k] + K[j, kk]) / 2 * f * (h[j, k] - h[j, kk]) / dlon *
                dlat *
                (true_dlon / dlon)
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
felsic crust, which does not founder) spreads out of each plateau at the
limit into the nearest ground with room, ring by ring around the plateau.
Volumes are conserved; felsic crust moves with its share of the column.
Returns the new total and felsic maps and `stranded`, the volume (m³) still
above the limit because no ground in reach had room (or, for :relax, the
passes ran out). `s.collapse_method` picks the algorithm (:relax or :sweep).

Diagnostics (F2, #2), which do not change the maps: `passes` (passes
executed; 1 for :sweep) and `reason` (`:converged`, `:passes` when :relax ran
out, `:stagnated` when, over `stagnation` executed passes, the excess did not
fall and no room is left below the limit, or `:sweep`). With `diagnostics=true` also `capacity`
(m³ of room below the limit in the input map) and `excess`, the excess of the
output (see [`crust_excess`](@ref)); by default these extra map sweeps are
skipped (`capacity = NaN`, `excess = nothing`).
"""
function collapse(h, felsic, s::Surface, area; kwargs...)
    s.collapse_method === :sweep && return collapse_sweep(h, felsic, s, area; kwargs...)
    s.collapse_method === :relax && return collapse_relax(h, felsic, s, area; kwargs...)
    throw(ArgumentError("collapse_method must be :relax or :sweep"))
end

"""
    crust_excess(h, limit, area) -> (; raw, tolerant, max, cells)

Crust above `limit`: `raw` is the whole positive excess (m³, what `stranded`
sums), `tolerant` only the pixels the :relax collapse still moves (excess
above `limit * 1e-9`), `max` the largest excess (m) and `cells` the pixels
counted in `tolerant`.
"""
function crust_excess(h, limit, area)
    raw, tolerant, top, cells = 0.0, 0.0, 0.0, 0
    tol = limit * 1e-9
    for i in eachindex(h)
        e = h[i] - limit
        e > 0 || continue
        raw += e * area[i]
        top = max(top, e)
        e > tol && (tolerant += e * area[i]; cells += 1)
    end
    (; raw, tolerant, max=top, cells)
end

"Room below `limit` (m³) in a crust map."
crust_capacity(h, limit, area) = sum(max(limit - h[i], 0.0) * area[i] for i in eachindex(h))

"""
Pixels at the crust limit (h ≥ limit·(1 − 1e-9)) and with excess above its
tolerance (h > limit·(1 + 1e-9)): counts, a property of the grid, and the
fractions of the planet's area they cover, weighted by `area` (a latitude–
longitude map's pixels shrink toward the poles, so counts are not areas).
"""
function crust_coverage(h, limit, area)
    at = [h[i] >= limit * (1 - 1e-9) for i in eachindex(h)]
    over = [h[i] > limit * (1 + 1e-9) for i in eachindex(h)]
    total = sum(area)
    (;
        ceiling_cells=count(at),
        excess_cells=count(over),
        ceiling_fraction=sum(area[i] for i in eachindex(h) if at[i]; init=0.0) / total,
        excess_fraction=sum(area[i] for i in eachindex(h) if over[i]; init=0.0) / total,
    )
end

"""
    crust_distance(h, limit, area) -> (; max_cells, mean_cells, max_km, mean_km, cells, room)

Diagnostics (F2, #2): distance from each pixel with an excess above the
tolerance (`h > limit (1 + 1e-9)`, what the :relax collapse moves) to the
nearest pixel with room (`h < limit (1 - 1e-9)`), along the four-neighbour
grid the :relax collapse uses (east–west wrap, no step across a pole).
`cells` counts the fewest steps (breadth first); `km` is the shortest path
with steps of R cos φ Δλ east–west at the pixel latitude and R Δφ north–south
(Dijkstra; R from the total area). Means are weighted by the excess volume.
`cells` is the number of pixels with excess and `room` the number with room;
without room the distances are `Inf`.
"""
function crust_distance(h, limit, area)
    nlat, nlon = size(h)
    R = sqrt(sum(area) / 4π)
    ew = [R * cos(pixel_latitude(j, nlat)) * 2π / nlon for j in 1:nlat]
    ns = R * π / nlat
    hop = fill(typemax(Int), nlat, nlon)
    km = fill(Inf, nlat, nlon)
    queue = Tuple{Int,Int}[]
    heap = Tuple{Float64,Int,Int}[] # binary min-heap on the distance
    function push_heap!(x)
        push!(heap, x)
        i = length(heap)
        while i > 1 && heap[i >> 1][1] > heap[i][1]
            heap[i >> 1], heap[i] = heap[i], heap[i >> 1]
            i >>= 1
        end
    end
    function pop_heap!()
        top = heap[1]
        last = pop!(heap)
        if !isempty(heap)
            heap[1] = last
            i, n = 1, length(heap)
            while true
                l, r, m = 2i, 2i + 1, i
                l <= n && heap[l][1] < heap[m][1] && (m = l)
                r <= n && heap[r][1] < heap[m][1] && (m = r)
                m == i && break
                heap[m], heap[i] = heap[i], heap[m]
                i = m
            end
        end
        top
    end
    room = 0
    for j in 1:nlat, k in 1:nlon
        if h[j, k] < limit * (1 - 1e-9)
            room += 1
            hop[j, k] = 0
            km[j, k] = 0.0
            push!(queue, (j, k))
            push_heap!((0.0, j, k))
        end
    end
    steps(j, k) = (
        (j, mod1(k - 1, nlon), ew[j]),
        (j, mod1(k + 1, nlon), ew[j]),
        (j - 1, k, ns),
        (j + 1, k, ns),
    )
    i = 1
    while i <= length(queue)
        j, k = queue[i]
        i += 1
        for (a, b, _) in steps(j, k)
            1 <= a <= nlat || continue
            hop[a, b] == typemax(Int) || continue
            hop[a, b] = hop[j, k] + 1
            push!(queue, (a, b))
        end
    end
    while !isempty(heap)
        d, j, k = pop_heap!()
        d > km[j, k] && continue
        for (a, b, w) in steps(j, k)
            1 <= a <= nlat || continue
            d + w < km[a, b] && (km[a, b] = d + w; push_heap!((d + w, a, b)))
        end
    end
    max_cells, max_km, wc, wk, total, cells = 0.0, 0.0, 0.0, 0.0, 0.0, 0
    for j in 1:nlat, k in 1:nlon
        e = h[j, k] - limit
        e > limit * 1e-9 || continue
        cells += 1
        c = hop[j, k] == typemax(Int) ? Inf : Float64(hop[j, k])
        v = e * area[j, k]
        max_cells, max_km = max(max_cells, c), max(max_km, km[j, k] / 1e3)
        wc += v * c
        wk += v * km[j, k] / 1e3
        total += v
    end
    mean_cells = total > 0 ? wc / total : 0.0
    mean_km = total > 0 ? wk / total : 0.0
    (; max_cells, mean_cells, max_km, mean_km, cells, room)
end

# The 6a66ddc control: the excess goes to the four neighbours until no pixel
# exceeds the limit. `stagnation` > 0 (diagnostics only) also stops when no
# room is left: checked before passes 1, 1 + stagnation, 1 + 2stagnation, ...,
# it stops if the raw excess did not fall (by 1e-12 relative) since the last
# check AND the room below the limit is at most 1e-6 of that excess. The
# excess alone is no proof: while converging, both the raw and the tolerant
# excess can stay level or rise for a pass (pixels crossing the tolerance),
# which stopped short intervals (1, 2) on maps that converge.
# `passes` in the result counts executed passes only (the scan that finds
# nothing to move included; a pass stopped by the check is not run).
function collapse_relax(h, felsic, s::Surface, area; passes=2000, stagnation=0, diagnostics=false)
    stagnation >= 0 || throw(ArgumentError("stagnation must be >= 0"))
    capacity = diagnostics ? crust_capacity(h, s.max_crust, area) : NaN
    h, felsic = copy(h), copy(felsic)
    nlat, nlon = size(h)
    limit = s.max_crust
    reason = :passes
    used = 0
    last = Inf
    for pass in 1:passes
        if stagnation > 0 && (pass - 1) % stagnation == 0
            e = crust_excess(h, limit, area).raw
            room = crust_capacity(h, limit, area)
            pass > 1 && e >= last * (1 - 1e-12) && room <= 1e-6 * e && (reason = :stagnated; break)
            last = e
        end
        used = pass
        moved = false
        for j in 1:nlat, k in 1:nlon
            excess = h[j, k] - limit
            excess > limit * 1e-9 || continue
            moved = true
            share = felsic[j, k] / h[j, k]
            neighbours = 2 + (j > 1) + (j < nlat)
            part = excess * area[j, k] / neighbours
            for (a, b) in (
                (j, mod1(k - 1, nlon)),
                (j, mod1(k + 1, nlon)),
                (max(j - 1, 1), k),
                (min(j + 1, nlat), k),
            )
                a == j && b == k && continue # no row beyond the pole
                h[a, b] += part / area[a, b]
                felsic[a, b] += share * part / area[a, b]
            end
            h[j, k] = limit
            felsic[j, k] -= share * excess
        end
        moved || (reason = :converged; break)
    end
    (;
        h,
        felsic,
        stranded=sum(max.(h .- limit, 0.0) .* area),
        passes=used,
        reason,
        capacity,
        excess=diagnostics ? crust_excess(h, limit, area) : nothing,
    )
end

function collapse_sweep(h, felsic, s::Surface, area; diagnostics=false)
    capacity = diagnostics ? crust_capacity(h, s.max_crust, area) : NaN
    h, felsic = copy(h), copy(felsic)
    nlat, nlon = size(h)
    limit = s.max_crust
    full(j, k) = h[j, k] >= limit * (1 - 1e-9)
    function neighbours(j, k)
        a = ((j, mod1(k - 1, nlon)), (j, mod1(k + 1, nlon)))
        b = (j > 1 ? (j - 1, k) : (j, k), j < nlat ? (j + 1, k) : (j, k))
        (a..., b...)
    end
    mark = zeros(Int, nlat, nlon) # plateau that last visited each pixel
    id = 0
    stranded = 0.0 # m³ above the limit with nowhere to go
    settled = falses(nlat, nlon) # plateaus left above the limit: done
    plateau = Tuple{Int,Int}[]
    ring = Tuple{Int,Int}[]
    next = Tuple{Int,Int}[]
    for j0 in 1:nlat, k0 in 1:nlon
        (settled[j0, k0] || h[j0, k0] <= limit * (1 + 1e-9)) && continue
        id += 1
        # The plateau: every pixel at the limit connected to this one.
        empty!(plateau)
        push!(plateau, (j0, k0))
        mark[j0, k0] = id
        excess, fel = 0.0, 0.0
        i = 1
        while i <= length(plateau)
            j, k = plateau[i]
            i += 1
            e = h[j, k] - limit
            if e > 0
                share = felsic[j, k] / h[j, k]
                excess += e * area[j, k]
                fel += share * e * area[j, k]
                felsic[j, k] -= share * e
                h[j, k] = limit
            end
            for (a, b) in neighbours(j, k)
                (mark[a, b] == id || settled[a, b] || !full(a, b)) && continue
                mark[a, b] = id
                push!(plateau, (a, b))
            end
        end
        # Pour the excess into the rings of lower ground around it.
        empty!(ring)
        for (j, k) in plateau, (a, b) in neighbours(j, k)
            mark[a, b] == id || (mark[a, b] = id; push!(ring, (a, b)))
        end
        share = excess > 0 ? fel / excess : 0.0
        while excess > 0 && !isempty(ring)
            # Ground already at or above the limit (another plateau) has no room.
            room = sum(max(limit - h[a, b], 0.0) * area[a, b] for (a, b) in ring)
            fill = room > 0 ? min(excess / room, 1.0) : 1.0
            for (a, b) in ring
                added = max(limit - h[a, b], 0.0) * fill
                h[a, b] += added
                felsic[a, b] += share * added
            end
            excess -= fill * room
            excess <= 0 && break
            empty!(next)
            for (j, k) in ring, (a, b) in neighbours(j, k)
                mark[a, b] == id || (mark[a, b] = id; push!(next, (a, b)))
            end
            ring, next = next, ring
        end
        # No room left anywhere reachable (the whole map at the limit): the
        # excess stays on the plateau as an even layer, and is reported.
        if excess > 0
            spread = sum(area[j, k] for (j, k) in plateau)
            for (j, k) in plateau
                h[j, k] += excess / spread
                felsic[j, k] += share * excess / spread
                settled[j, k] = true
            end
            stranded += excess
        end
    end
    excess = diagnostics ? crust_excess(h, limit, area) : nothing
    (; h, felsic, stranded, passes=1, reason=:sweep, capacity, excess)
end

"""
    collapse_replay(h, felsic, s, area; safety=10^6, stagnation=1000)

Replays the collapse of one input map (diagnostics, F2 #2): :relax without
the 2000-pass limit (stopped by convergence, by stagnation or at `safety`
passes) and :sweep. If either leaves no excess above the tolerance, the
control ran out of passes; if :sweep keeps an excess, compare it with the
room of the input map (`capacity`) before calling it lack of room.
"""
function collapse_replay(h, felsic, s::Surface, area; safety=10^6, stagnation=1000)
    relax = collapse_relax(h, felsic, s, area; passes=safety, stagnation, diagnostics=true)
    sweep = collapse_sweep(h, felsic, s, area; diagnostics=true)
    (; relax, sweep, capacity=relax.capacity, input=crust_excess(h, s.max_crust, area))
end

"""
Smooth a map over an angular scale `sigma` (radians) by conservative
diffusion (the area integral is kept): removes the mosaic of grid cells seen
from the surface, which carry no information below their own size.
"""
function smooth_map(h, sigma, area)
    nlat, nlon = size(h)
    dlat = π / nlat
    steps = max(1, ceil(Int, 2sigma^2 / dlat^2))
    tau = sigma^2 / 2 / steps
    h = copy(h)
    for _ in 1:steps
        flow = zeros(nlat, nlon)
        for j in 1:nlat, k in 1:nlon
            c = cos(pixel_latitude(j, nlat))
            true_dlon = 2π * c / nlon
            dlon = max(true_dlon, dlat)
            kk = mod1(k + 1, nlon)
            # Polar filter: no longitude step shorter than a latitude step.
            q = (h[j, k] - h[j, kk]) / dlon * dlat * (true_dlon / dlon)
            flow[j, k] -= q
            flow[j, kk] += q
            if j < nlat
                q =
                    (h[j, k] - h[j + 1, k]) / dlat *
                    (2π * cos(pixel_latitude(j + 0.5, nlat)) / nlon)
                flow[j, k] -= q
                flow[j + 1, k] += q
            end
        end
        unit = area ./ (sum(area) / (4π)) # pixel solid angles
        h .+= tau .* flow ./ unit
    end
    h
end
