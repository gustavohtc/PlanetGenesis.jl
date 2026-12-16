# Volatiles and crust in the physical mode. While a magma ocean reaches the
# surface, its melt equilibrates with the atmosphere through solubility laws.
# Elsewhere, melt above the retained porosity is extracted: below a magma
# ocean it joins it; otherwise it rises to the surface, builds crust, erupts a
# fraction of its volatiles and carries its heat out (heat pipe).

mutable struct Volatiles{A,C}
    conc::Vector{A} # mass per cell volume of silicate units (tracer masses), per species
    moved::Vector{A} # per-cell scratch
    connected::A # 1 inside the surface magma ocean
    extracted::A # silicate volume fraction extracted this step
    depleted::A # cumulative extracted fraction of the silicate (fertility used)
    zone::A # weight of the extraction zone (buoyant melt outside the magma ocean)
    relative::A # extraction relative to cells at the same radius
    crust::C # crust thickness map (m), latitude × longitude
    increment::C # this step's crust, before normalization
    area::C # pixel areas (m²)
    atmosphere::Vector{Float64} # kg per species
    crust_store::Vector{Float64} # kg per species kept in the crust
    ocean_depth::Float64 # depth of the surface magma ocean (fraction of radius)
    heat_pipe::Float64 # W, last step
    crust_volume::Float64 # m³ extracted to the surface, cumulative
    surface_temperature::Float64 # K
    ocean::Float64 # kg of liquid surface water
    weathered::Float64 # kg CO₂ drawn into carbonates, cumulative
    conductance::Float64 # W/m²/K, interior to surface (area mean)
    top_temperature::Float64 # K, conductance-weighted top cells
    escaped::Float64 # kg of water lost to space (its hydrogen), cumulative
    regassed::Float64 # kg of water returned to the mantle by subduction, cumulative
end

function volatile_state(backend, n, p::PG.PhysicalPlanet, metal, weight, ::Type{F}) where {F}
    z() = KA.zeros(backend, F, n, n, n)
    w = z()
    copyto!(w, F.(weight))
    conc = [(a = z(); a .= F(v.initial) .* (one(F) .- metal) .* w; a) for v in p.volatiles]
    # Richer blobs are also more fertile: negative depletion is extra basalt.
    depleted = z()
    depleted .= F(p.fertility) .* (one(F) .- w)
    Volatiles(
        conc,
        [z() for _ in p.volatiles],
        z(),
        z(),
        depleted,
        z(),
        z(),
        KA.zeros(backend, F, 2n, 4n),
        KA.zeros(backend, F, 2n, 4n),
        pixel_areas(backend, 2n, 4n, p.radius, F),
        zeros(length(p.volatiles)),
        zeros(length(p.volatiles)),
        0.0,
        0.0,
        0.0,
        p.surface_temperature,
        0.0,
        0.0,
        0.0,
        p.surface_temperature,
        0.0,
        0.0,
    )
end

species(p, name) = findfirst(v -> v.name == name, p.volatiles)

"Surface water and CO₂ columns (kg/m²) and their indices."
function surface_columns(p, v)
    area = 4π * p.radius^2
    w, k = species(p, "H2O"), species(p, "CO2")
    W = isnothing(w) ? 0.0 : v.atmosphere[w] / area
    C = isnothing(k) ? 0.0 : v.atmosphere[k] / area
    (; W, C, w, k, area)
end

"""
Carbonate–silicate cycle and water partition after a step of `dt` years.
Weathering is implicit (backward Euler with the surface temperature in
equilibrium with the final CO₂), so steps of millions of years do not oscillate.
"""
function climate_update!(run, dt, heat_flow)
    p = run.physics.planet
    c = p.climate
    v = run.phys.vol
    (isnothing(c) || isnothing(v)) && return nothing
    g = PG.surface_gravity(p)
    col = surface_columns(p, v)
    temperature(carbon) = PG.surface_temperature(
        c, run.time, v.conductance, v.top_temperature, col.W, carbon / col.area, g
    )
    if !isnothing(col.k)
        k = col.k
        a0 = v.atmosphere[k]
        back = min(PG.recycling_rate(c, v.crust_store[k], heat_flow) * dt, v.crust_store[k])
        ocean = PG.water_split(c, v.surface_temperature, col.W * col.area, col.area, g).ocean
        function residual(a)
            T = temperature(a)
            o = PG.water_split(c, T, col.W * col.area, col.area, g).ocean
            a - a0 - back + PG.weathering_rate(c, T, PG.surface_pressure(p, a), o) * dt
        end
        lo, hi = 0.0, a0 + back
        if residual(lo) < 0 # weathering cannot empty the atmosphere
            for _ in 1:60
                mid = (lo + hi) / 2
                residual(mid) > 0 ? (hi = mid) : (lo = mid)
            end
        end
        a = (lo + hi) / 2
        drawn = a0 + back - a
        v.atmosphere[k] = a
        v.crust_store[k] += drawn - back
        v.weathered += drawn
    end
    v.surface_temperature = temperature(isnothing(col.k) ? 0.0 : v.atmosphere[col.k])
    if !isnothing(col.w) && v.atmosphere[col.w] > 0
        # Hydrogen escape; its oxygen is left to oxidize the crust (tallied).
        w = col.w
        T = v.surface_temperature
        vapor = PG.water_split(c, T, v.atmosphere[w], col.area, g).vapor
        moles(i) = (i == w ? vapor : v.atmosphere[i]) / PG.molar_mass(p.volatiles[i].name)
        total = sum(moles, eachindex(p.volatiles))
        fraction = total > 0 ? moles(w) / total : 0.0
        mass = p.mean_density * 4π / 3 * p.radius^3
        lost = min(PG.escape_rate(c, run.time, T, fraction, p.radius, mass) * dt, v.atmosphere[w])
        v.atmosphere[w] -= lost
        v.escaped += lost
    end
    col = surface_columns(p, v)
    v.ocean = PG.water_split(c, v.surface_temperature, col.W * col.area, col.area, g).ocean
    nothing
end

function pixel_areas(backend, nlat, nlon, R, ::Type{F}) where {F}
    band(j) = sin(-π / 2 + j * π / nlat) - sin(-π / 2 + (j - 1) * π / nlat)
    a = [R^2 * (2π / nlon) * band(j) for j in 1:nlat, _ in 1:nlon]
    d = KA.allocate(backend, F, nlat, nlon)
    copyto!(d, F.(a))
    d
end

@kernel function relative_extraction!(E, X, Xbar, mask)
    I = @index(Global, Cartesian)
    F = eltype(E)
    @inbounds E[I] = mask[I] != 0x00 && Xbar[I] > zero(F) ? X[I] / Xbar[I] : zero(F)
end

# Melt above the retained porosity in cells outside the magma ocean, limited
# by percolation: the fraction v dt / depth reaches the surface this step,
# with Kozeny–Carman speed v = a² φ² Δρ g / (1000 η).
@kernel function extract_melt!(
    X, D, Z, ps, M, P, conn, mask, retained, perc, crossover, width, fertility, n
)
    I = @index(Global, Cartesian)
    F = eltype(X)
    # Melt is buoyant above the density crossover; the cut is spread over one
    # cell's pressure span so the voxel staircase does not imprint the grid.
    @inbounds buoyant = clamp((crossover + width - P[I]) / (2width), zero(F), one(F))
    @inbounds Z[I] = mask[I] != 0x00 && conn[I] == zero(F) ? buoyant * (one(F) - M[I]) : zero(F)
    @inbounds if mask[I] != 0x00 && conn[I] == zero(F) && buoyant > zero(F)
        phi = ps[I]
        x = cell_coord(I[1], n, F)
        y = cell_coord(I[2], n, F)
        z = cell_coord(I[3], n, F)
        depth = max(one(F) - sqrt(x * x + y * y + z * z), one(F) / F(n))
        fraction = min(one(F), perc * phi * phi / depth)
        # Only the fertile (basaltic) part of the source can leave.
        share = min(
            buoyant * max(phi - retained, zero(F)) * fraction, max(fertility - D[I], zero(F))
        )
        D[I] += share
        X[I] = (one(F) - M[I]) * share
    else
        X[I] = zero(F)
    end
end

# Volatile mass (per unit cell silicate volume) leaving with the extracted
# melt, batch partition between melt φ and solid.
@kernel function extract_volatile!(moved, C, X, ps, M, mask, D)
    I = @index(Global, Cartesian)
    F = eltype(C)
    @inbounds if mask[I] != 0x00 && X[I] > zero(F)
        phi = ps[I]
        s = one(F) - M[I]
        melt = C[I] / (s * (phi + (one(F) - phi) * D))
        out = min(X[I] * melt, C[I])
        moved[I] = out
        C[I] -= out
    else
        moved[I] = zero(F)
    end
end

# Silicate volatile content of connected cells (for the equilibrium sums).
@kernel function connected_content!(O, C, M, conn, mask)
    I = @index(Global, Cartesian)
    F = eltype(C)
    @inbounds O[I] = mask[I] != 0x00 ? conn[I] * C[I] : zero(F)
end

@kernel function connected_melt!(O, ps, M, conn, mask, D)
    I = @index(Global, Cartesian)
    F = eltype(ps)
    @inbounds O[I] = if mask[I] != 0x00
        s = (one(F) - M[I]) * conn[I]
        s * (ps[I] + (one(F) - ps[I]) * D)
    else
        zero(F)
    end
end

# Connected cells take the equilibrium melt concentration x (solid holds D x).
@kernel function set_equilibrium!(C, ps, M, conn, mask, x, D)
    I = @index(Global, Cartesian)
    F = eltype(C)
    @inbounds if mask[I] != 0x00 && conn[I] != zero(F)
        C[I] = x * (ps[I] + (one(F) - ps[I]) * D) * (one(F) - M[I])
    end
end

# Extracted melt leaves with its latent and sensible heat above the surface.
@kernel function heat_pipe!(H, O, X, T, mask, L, surface)
    I = @index(Global, Cartesian)
    @inbounds if mask[I] != 0x00 && X[I] > zero(eltype(X))
        q = X[I] * (L + T[I] - surface)
        H[I] -= q
        O[I] = q
    else
        O[I] = zero(eltype(O))
    end
end

# Crust thickness: extracted volume integrated along the radius under each
# map pixel, thickness += R Σ X(r) r² Δr.
@kernel function crust_gather!(crust, X, Z, mask, n, R)
    j, k = @index(Global, NTuple)
    F = eltype(crust)
    nlat, nlon = size(crust)
    lat = (F(j) - F(0.5)) / F(nlat) * F(π) - F(π) / 2
    lon = (F(k) - F(0.5)) / F(nlon) * 2 * F(π)
    dx, dy, dz = cos(lat) * cos(lon), cos(lat) * sin(lon), sin(lat)
    steps = 2n
    dr = one(F) / F(steps)
    acc = zero(F)
    zone = zero(F)
    for m in 1:steps
        r = (F(m) - F(0.5)) * dr
        i1 = clamp(
            unsafe_trunc(Int32, floor((r * dx + one(F)) * F(n) / 2)) + Int32(1), Int32(1), Int32(n)
        )
        i2 = clamp(
            unsafe_trunc(Int32, floor((r * dy + one(F)) * F(n) / 2)) + Int32(1), Int32(1), Int32(n)
        )
        i3 = clamp(
            unsafe_trunc(Int32, floor((r * dz + one(F)) * F(n) / 2)) + Int32(1), Int32(1), Int32(n)
        )
        @inbounds if mask[i1, i2, i3] != 0x00
            acc += X[i1, i2, i3] * r * r * dr
            zone += Z[i1, i2, i3] * r * r * dr
        end
    end
    # Mean extracted fraction of the zone this ray samples: how many voxels
    # the ray happens to cross (faces versus corners of the cube) drops out.
    @inbounds crust[j, k] = zone > zero(F) ? acc / zone : zero(F)
end

"Volatile exchange, melt extraction and crust growth for one step."
function volatiles!(run, dt)
    v = run.phys.vol
    isnothing(v) && return 0.0
    p = run.physics.planet
    s, mask, n = run.s, run.mask, run.n
    F = float_type(run)
    q = run.phys.q
    ps = s.phases[2]
    # Surface magma ocean: shells from the top while their mean silicate melt
    # exceeds the rheological transition.
    run.tmp .= ps .* (one(F) .- s.metal)
    run.tmp2 .= one(F) .- s.metal
    launch(
        run,
        group_sums3!,
        run.group_sum,
        run.group_moment,
        run.group_a,
        run.tmp,
        run.tmp2,
        run.tmp2,
        run.perm,
        run.starts;
        ndrange=run.groups,
    )
    melt = Float64.(Array(run.group_sum))
    silicate = Float64.(Array(run.group_moment))
    K = length(run.shell_counts)
    shell = zeros(K)
    weight = zeros(K)
    for g in 1:(run.groups)
        shell[run.group_shell[g]] += melt[g]
        weight[run.group_shell[g]] += silicate[g]
    end
    shell ./= max.(weight, 1e-30) # silicate-weighted mean melt; zero in the core
    bottom = K + 1
    while bottom > 1 && shell[bottom - 1] > p.rheological_transition
        bottom -= 1
    end
    v.ocean_depth = (K + 1 - bottom) / K
    has_ocean = bottom <= K
    copyto!(run.group_a, F[run.group_shell[g] >= bottom ? 1 : 0 for g in 1:(run.groups)])
    launch(
        run,
        scatter_groups!,
        v.connected,
        run.tmp,
        run.group_a,
        run.group_a,
        run.perm,
        run.starts;
        ndrange=run.groups,
    )
    # Melt extraction outside the ocean.
    g = PG.surface_gravity(p)
    perc =
        p.grain_size^2 * p.melt_buoyancy * g / (1000 * p.magma_viscosity) *
        dt *
        PG.SECONDS_PER_YEAR / p.radius
    launch(
        run,
        extract_melt!,
        v.extracted,
        v.depleted,
        v.zone,
        ps,
        s.metal,
        s.pressure,
        v.connected,
        mask,
        F(p.retained_melt),
        F(perc),
        F(p.density_crossover / PG.pressure_scale(p)),
        F(p.silicate_density * PG.surface_gravity(p) * q.dx / PG.pressure_scale(p)),
        F(p.fertility),
        n,
    )
    cell_mass = p.silicate_density * (2p.radius / n)^3
    pipe = 0.0
    if !has_ocean
        launch(
            run,
            heat_pipe!,
            s.H,
            run.tmp,
            v.extracted,
            s.T,
            mask,
            run.params.latent,
            run.params.exterior,
        )
        pipe =
            Float64(sum(run.tmp)) * Float64(q.C) * Float64(q.Ts) * Float64(q.dx)^3 /
            (dt * PG.SECONDS_PER_YEAR)
        volume = Float64(sum(v.extracted)) * Float64(q.dx)^3
        if volume > 0
            # Each cell counts relative to the cells at its exact radius: the
            # radial profile of melting is resolved by only a few voxels, whose
            # radii follow the cube, so only lateral differences shape the map.
            launch(
                run,
                group_sums3!,
                run.group_sum,
                run.group_moment,
                run.group_a,
                v.extracted,
                v.zone,
                v.zone,
                run.perm,
                run.starts;
                ndrange=run.groups,
            )
            xs = Float64.(Array(run.group_sum))
            zs = Float64.(Array(run.group_moment))
            copyto!(run.group_a, F.([z > 0 ? x / z : 0.0 for (x, z) in zip(xs, zs)]))
            launch(
                run,
                scatter_groups!,
                v.relative,
                v.relative,
                run.group_a,
                run.group_a,
                run.perm,
                run.starts;
                ndrange=run.groups,
            )
            launch(run, relative_extraction!, v.relative, v.extracted, v.relative, mask)
            # Radial projection, rescaled so the map holds exactly the volume.
            launch(
                run,
                crust_gather!,
                v.increment,
                v.relative,
                v.zone,
                mask,
                n,
                F(p.radius);
                ndrange=size(v.crust),
            )
            area = Float64.(Array(v.area))
            smooth = PG.smooth_map(Float64.(Array(v.increment)), 2 / n, area)
            copyto!(v.increment, F.(max.(smooth, 0.0)))
            mapped = Float64(dot(v.increment, v.area))
            if mapped > 0
                v.crust .+= F(volume / mapped) .* v.increment
            end
            v.crust_volume += volume
        end
    end
    v.heat_pipe = pipe
    for (i, vol) in enumerate(p.volatiles)
        C = v.conc[i]
        launch(
            run, extract_volatile!, v.moved[i], C, v.extracted, ps, s.metal, mask, F(vol.partition)
        )
        moved = Float64(sum(v.moved[i])) * cell_mass
        if has_ocean
            # Pool the ocean, the melt percolating into it and the atmosphere.
            launch(run, connected_content!, run.tmp, C, s.metal, v.connected, mask)
            dissolved = Float64(sum(run.tmp)) * cell_mass
            launch(run, connected_melt!, run.tmp, ps, s.metal, v.connected, mask, F(1))
            melt_mass = Float64(sum(run.tmp)) * cell_mass
            launch(run, connected_melt!, run.tmp, ps, s.metal, v.connected, mask, F(0))
            liquid = Float64(sum(run.tmp)) * cell_mass
            total = dissolved + moved + v.atmosphere[i]
            A = PG.degassed_mass(p, vol, total, liquid, melt_mass - liquid)
            v.atmosphere[i] = A
            x = vol.solubility * PG.surface_pressure(p, A)^vol.exponent
            launch(run, set_equilibrium!, C, ps, s.metal, v.connected, mask, F(x), F(vol.partition))
        else
            v.atmosphere[i] += p.outgassing * moved
            v.crust_store[i] += (1 - p.outgassing) * moved
        end
    end
    pipe
end
