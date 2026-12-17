# Resolved solid convection and surface tectonics in the physical mode.
#
# The flow is Darcy's law with the physical viscosity, u = (ℓ²/η)(Δρ g - ∇p),
# a Stokes proxy in which ℓ sets the convective velocity scale. Buoyancy is the
# lateral anomaly of potential temperature against its shell mean (a radial
# density profile is a gradient and is removed by the projection anyway).
# Viscosity is floored at `convection_viscosity`: faster (molten) regions keep
# mixing through the eddy diffusivity. Metal-rich cells (the core) do not take
# part (nor its boundary cells, above 10% metal). Where liquid water exists, the lithosphere is weakened to
# `plate_viscosity` (a mobile lid); otherwise it stays a stagnant lid.
#
# Energy is carried as H - Γ (potential enthalpy), so rising material cools
# adiabatically. The surface velocity of the top cells then carries the crust
# map, which erodes and floats isostatically; the ocean fills the lowest ground.

mutable struct TectonicState{A,C}
    thetabar::A # shell-mean potential temperature, per cell
    basalt::A # basalt content (fertility left), relative to cells at the same radius
    ve::C # surface velocity east, cells per step
    vn::C # north
    theta::C # potential-temperature anomaly below the lid
    shell_theta::Vector{Float64}
    substeps::Int
    peak::Float64 # largest cell outflow per step
    elevation::Matrix{Float64} # m, relative to the mean
    level::Float64 # sea level, m
    land::Float64 # land area fraction
    speed::Float64 # rms surface speed, m/yr
    delaminated::Float64 # m³ of crust returned to the mantle (subducted and delaminated)
    felsic::Matrix{Float64} # m of continental crust (part of the crust map)
    stranded::Float64 # m³ left above max_crust by the last collapse (no room in reach)
end

function tectonic_state(backend, n, ::Type{F}) where {F}
    m() = KA.zeros(backend, F, 2n, 4n)
    TectonicState(
        KA.zeros(backend, F, n, n, n),
        KA.zeros(backend, F, n, n, n),
        m(),
        m(),
        m(),
        zeros(n ÷ 2),
        0,
        0.0,
        zeros(2n, 4n),
        0.0,
        1.0,
        0.0,
        0.0,
        zeros(2n, 4n),
        0.0,
    )
end

@inline metal_fade(m) = (x = clamp(one(m) - m / oftype(m, 0.1), zero(m), one(m)); x * x)

@inline function darcy_mobility(logeta, M, I, c, n, weaken)
    F = eltype(M)
    @inbounds le = max(logeta[I], c.log_floor)
    if weaken
        x = cell_coord(I[1], n, F)
        y = cell_coord(I[2], n, F)
        z = cell_coord(I[3], n, F)
        if one(F) - sqrt(x * x + y * y + z * z) < c.plate_depth
            le = min(le, c.log_plate)
        end
    end
    # The core and its boundary cells fade out smoothly with metal (none above
    # 10%), so no cell switches on and off as its metal changes.
    @inbounds f = metal_fade(M[I])
    max(f * c.scale * exp(-le), c.wfloor)
end

@inline function darcy_axis!(
    U, W, T, Gm, Tb, B, logeta, M, G, mask, c, n, omega2, weaken, I, ::Val{d}
) where {d}
    F = eltype(T)
    J = shift(I, d, 1)
    u = zero(F)
    w = zero(F)
    @inbounds if active(mask, I, n) && active(mask, J, n)
        a = darcy_mobility(logeta, M, I, c, n, weaken)
        b = darcy_mobility(logeta, M, J, c, n, weaken)
        w = 2a * b / (a + b)
        # Thermal buoyancy minus the weight of excess basalt (in kelvin of
        # potential temperature, dimensionless).
        anomaly =
            ((T[I] - Gm[I] - Tb[I]) + (T[J] - Gm[J] - Tb[J])) / 2 - c.basalt * (B[I] + B[J]) / 2
        g = face_gravity(G, I, J, d, omega2, true)
        u = w * axis_coord(I[d], n, F) * anomaly * g
    end
    @inbounds U[I] = u
    @inbounds W[I] = w
end

@kernel function darcy_faces!(
    U1, U2, U3, W1, W2, W3, T, Gm, Tb, B, logeta, M, G, mask, c, n, omega2, weaken
)
    I = @index(Global, Cartesian)
    args = (T, Gm, Tb, B, logeta, M, G, mask, c, n, omega2, weaken, I)
    darcy_axis!(U1, W1, args..., Val(1))
    darcy_axis!(U2, W2, args..., Val(2))
    darcy_axis!(U3, W3, args..., Val(3))
end

@kernel function shift_energy!(H, G, mask, sign)
    I = @index(Global, Cartesian)
    @inbounds if mask[I] != 0x00
        H[I] += sign * G[I]
    end
end

@inline ray_index(r, d, n, ::Type{F}) where {F} =
    clamp(unsafe_trunc(Int, floor((r * d + one(F)) * F(n) / 2)) + 1, 1, n)
@inline ray_cell(r, dx, dy, dz, n, ::Type{F}) where {F} =
    CartesianIndex(ray_index(r, dx, n, F), ray_index(r, dy, n, F), ray_index(r, dz, n, F))
@inline function cell_velocity(U, I, n, d)
    K = shift(I, d, -1)
    @inbounds (U[I] + (inside(K, n) ? U[K] : zero(eltype(U)))) / 2
end

# Velocity of the outermost cell under each map pixel (cells per step, east
# and north) and the potential-temperature anomaly a few cells below it.
@kernel function surface_flow!(VE, VN, TH, U1, U2, U3, T, Gm, Tb, mask, n)
    j, k = @index(Global, NTuple)
    F = eltype(VE)
    nlat, nlon = size(VE)
    lat = (F(j) - F(0.5)) / F(nlat) * F(π) - F(π) / 2
    lon = (F(k) - F(0.5)) / F(nlon) * 2 * F(π)
    dx, dy, dz = cos(lat) * cos(lon), cos(lat) * sin(lon), sin(lat)
    step = one(F) / F(2n)
    r = one(F)
    I = ray_cell(r, dx, dy, dz, n, F)
    while mask[I] == 0x00 && r > step
        r -= step
        I = ray_cell(r, dx, dy, dz, n, F)
    end
    vx = cell_velocity(U1, I, n, 1)
    vy = cell_velocity(U2, I, n, 2)
    vz = cell_velocity(U3, I, n, 3)
    @inbounds VE[j, k] = -sin(lon) * vx + cos(lon) * vy
    @inbounds VN[j, k] = -sin(lat) * cos(lon) * vx - sin(lat) * sin(lon) * vy + cos(lat) * vz
    K = ray_cell(max(r - 4step, step), dx, dy, dz, n, F)
    @inbounds TH[j, k] = mask[K] != 0x00 ? T[K] - Gm[K] - Tb[K] : zero(F)
end

convection_on(run) = !isnothing(run.phys.flow) && run.physics.planet.convection_length > 0

@kernel function basalt_content!(B, D, M, mask, fertility)
    I = @index(Global, Cartesian)
    F = eltype(B)
    @inbounds B[I] = mask[I] != 0x00 ? metal_fade(M[I]) * (fertility - D[I]) : zero(F)
end

@kernel function subtract_cells!(B, Bbar, mask)
    I = @index(Global, Cartesian)
    @inbounds mask[I] != 0x00 && (B[I] -= Bbar[I])
end

# Basalt content minus its mean over the cells at the same radius.
function basalt_anomaly!(run)
    t, v, s = run.phys.flow, run.phys.vol, run.s
    F = float_type(run)
    if isnothing(v)
        fill!(t.basalt, zero(F))
        return nothing
    end
    p = run.physics.planet
    launch(run, basalt_content!, t.basalt, v.depleted, s.metal, run.mask, F(p.fertility))
    launch(
        run,
        group_sums3!,
        run.group_sum,
        run.group_moment,
        run.group_a,
        t.basalt,
        t.basalt,
        t.basalt,
        run.perm,
        run.starts;
        ndrange=run.groups,
    )
    sums = Float64.(Array(run.group_sum))
    sizes = diff(Array(run.starts))
    copyto!(run.group_a, F.(sums ./ max.(sizes, 1)))
    launch(
        run,
        scatter_groups!,
        run.tmp,
        run.tmp,
        run.group_a,
        run.group_a,
        run.perm,
        run.starts;
        ndrange=run.groups,
    )
    launch(run, subtract_cells!, t.basalt, run.tmp, run.mask)
    nothing
end

"Darcy fluxes for this step, projected divergence-free; returns the substeps."
function convection_faces!(run, dts)
    convection_on(run) || return 0
    ph, s, n = run.phys, run.s, run.n
    F = float_type(run)
    p = run.physics.planet
    q = ph.q
    t = ph.flow
    copyto!(run.group_a, F.(t.shell_theta[run.group_shell]))
    launch(
        run,
        scatter_groups!,
        t.thetabar,
        run.tmp,
        run.group_a,
        run.group_a,
        run.perm,
        run.starts;
        ndrange=run.groups,
    )
    basalt_anomaly!(run)
    l = p.convection_length
    scale = l^2 * Float64(dts) / Float64(q.dx) * Float64(q.rho * q.alpha * q.gs * q.Ts)
    c = (;
        scale=F(scale),
        log_floor=F(log(p.convection_viscosity)),
        log_plate=F(log(p.plate_viscosity)),
        plate_depth=F(p.plate_thickness / p.radius),
        wfloor=F(scale * 1e-30),
        basalt=F(p.basalt_density_excess / p.expansivity / Float64(q.Ts)),
    )
    v = ph.vol
    weaken = !isnothing(v) && v.ocean > 0
    launch(
        run,
        darcy_faces!,
        run.U...,
        run.W...,
        s.T,
        ph.gamma,
        t.thetabar,
        t.basalt,
        ph.logeta,
        s.metal,
        s.factor,
        run.mask,
        c,
        n,
        F(s.centrifugal),
        weaken,
    )
    update!(run.backend, run.multigrid)
    tally!(run, :pressure, solve_projection!(run, run.pressure, run.U; warm=true))
    launch(run, outflow!, run.tmp, run.U..., n)
    peak = Float64(maximum(run.tmp))
    isfinite(peak) || error("nonfinite mantle flow")
    t.peak = peak
    limit = 0.8 * 64
    if peak > limit # throttle; the adaptive step shrinks for the next one
        for U in run.U
            U .*= F(limit / peak)
        end
        peak = limit
    end
    t.substeps = peak == 0 ? 0 : max(1, ceil(Int, peak / 0.8))
    # Sample the surface now: later stages reuse the face arrays as scratch.
    launch(
        run,
        surface_flow!,
        t.ve,
        t.vn,
        t.theta,
        run.U...,
        s.T,
        ph.gamma,
        t.thetabar,
        run.mask,
        n;
        ndrange=size(t.ve),
    )
    t.substeps
end

"Advect potential enthalpy, metal, tracers and depletion with the Darcy flow."
function convect_physical!(run)
    convection_on(run) || return nothing
    t = run.phys.flow
    k = t.substeps
    k == 0 && return nothing
    s, ph = run.s, run.phys
    F = float_type(run)
    launch(run, shift_energy!, s.H, ph.gamma, run.mask, -one(F))
    fields = [s.H, s.metal, (x.mass for x in s.tracers)...]
    isnothing(ph.vol) || push!(fields, ph.vol.depleted)
    push!(fields, ph.heat)
    for _ in 1:k, Q in fields
        advect_field!(run, Q, F(k))
    end
    launch(run, shift_energy!, s.H, ph.gamma, run.mask, one(F))
    nothing
end

# Silicate in the shallow mantle (radius ≥ rmin, in cells from the centre).
@kernel function shallow_silicate!(W, metal, mask, rmin, n)
    I = @index(Global, Cartesian)
    F = eltype(W)
    i, j, k = Tuple(I)
    h = F(n + 1) / 2
    r = sqrt((i - h)^2 + (j - h)^2 + (k - h)^2)
    @inbounds W[I] = mask[I] != 0x00 && r >= rmin ? one(F) - metal[I] : zero(F)
end

"Return `mass` kg of water to the shallow mantle (down to `depth` m)."
function regas!(run, mass, depth)
    v, s, n = run.phys.vol, run.s, run.n
    p = run.physics.planet
    w = species(p, "H2O")
    (isnothing(w) || mass <= 0) && return 0.0
    F = float_type(run)
    dx = 2p.radius / n
    rmin = (p.radius - depth) / dx # cells from the centre
    launch(run, shallow_silicate!, run.tmp, s.metal, run.mask, F(rmin), n)
    total = Float64(sum(run.tmp))
    total > 0 || return 0.0
    mass = min(mass, v.atmosphere[w])
    cell_mass = p.silicate_density * dx^3
    v.conc[w] .+= F(mass / (total * cell_mass)) .* run.tmp
    v.atmosphere[w] -= mass
    v.regassed += mass
    mass
end

"Carry, erode and float the crust map; place the ocean."
function surface_tectonics!(run, dt)
    convection_on(run) || return nothing
    v = run.phys.vol
    (isnothing(v) || v.ocean_depth > 0) && return nothing
    t, ph, s, n = run.phys.flow, run.phys, run.s, run.n
    p = run.physics.planet
    F = float_type(run)
    unit = Float64(ph.q.dx) / dt # cells per step → m/yr
    ve, vn, theta, area, h = operation(run, :download) do
        (
            Float64.(Array(t.ve)) .* unit,
            Float64.(Array(t.vn)) .* unit,
            Float64.(Array(t.theta)) .* Float64(ph.q.Ts),
            Float64.(Array(v.area)),
            Float64.(Array(v.crust)),
        )
    end
    # Top cells are a mosaic on the map: smooth over one cell.
    ve, vn, theta = operation(run, :smooth) do
        Tuple(PG.smooth_map(x, 2 / n, area) for x in (ve, vn, theta))
    end
    R = p.radius
    surf = p.surface
    t.speed = sqrt(sum((ve .^ 2 .+ vn .^ 2) .* area) / sum(area))
    h, felsic = operation(run, :advect) do
        a = PG.advect_crust(h, ve, vn, dt, R, area)
        (a, min.(PG.advect_crust(t.felsic, ve, vn, dt, R, area), a))
    end
    div = PG.map_divergence(ve, vn, R)
    # Seafloor from the last step: its sediment subducts with the plate.
    wet = isempty(t.elevation) ? falses(size(h)) : t.elevation .< t.level
    b, d = operation(run, :subduct) do
        b = PG.subduct(h, felsic, div, surf, dt; wet)
        (b, PG.differentiate(b.h, b.felsic, surf, dt))
    end
    c = operation(() -> PG.collapse(d.h, d.felsic, surf, area), run, :collapse)
    h, felsic = c.h, c.felsic
    t.stranded = c.stranded
    sunk = sum(d.sunk .* area) + sum(b.sunk .* area)
    t.delaminated += sunk
    if sunk > 0
        # The foundered crust re-fertilizes the shallow mantle it mixes into.
        depth = p.density_crossover / (p.silicate_density * PG.surface_gravity(p))
        shallow = 4π / 3 * (R^3 - (R - depth)^3)
        shallow > 0 && (v.depleted .= max.(v.depleted .- F(sunk / shallow), zero(F)))
    end
    volume = v.ocean / 1000
    h, felsic, z, level = operation(run, :erode) do
        z0 = PG.isostatic_elevation(h, theta, surf, area; felsic)
        eroded = PG.erode(h, z0, PG.sea_level(z0, area, volume), surf, dt, R, area)
        # Erosion mixes the two crusts: felsic follows the total, keeping its volume.
        share = map((a, b) -> b > 0 ? a / b : 0.0, felsic, h)
        mixed = share .* eroded
        total = sum(mixed .* area)
        total > 0 && (mixed .*= sum(c.felsic .* area) / total)
        mixed = min.(mixed, eroded)
        z1 = PG.isostatic_elevation(eroded, theta, surf, area; felsic=mixed)
        (eroded, mixed, z1, PG.sea_level(z1, area, volume))
    end
    if volume > 0 && isfinite(surf.denudation_time) # rivers carry the land to the sea
        h, felsic, z, level = operation(run, :denude) do
            e = PG.denude(h, felsic, z, level, z .< level, surf, dt, area)
            z1 = PG.isostatic_elevation(e.h, theta, surf, area; felsic=e.felsic)
            (e.h, e.felsic, z1, PG.sea_level(z1, area, volume))
        end
    end
    t.felsic = felsic
    operation(() -> copyto!(v.crust, eltype(v.crust).(h)), run, :upload)
    t.elevation = z
    t.level = level
    t.land = sum(area[z .> level]) / sum(area)
    # Subducting seafloor returns water to the shallow mantle.
    if v.ocean > 0
        operation(run, :regas) do
            rate = PG.regassing_rate(div, z .< level, surf, area)
            depth = p.density_crossover / (p.silicate_density * PG.surface_gravity(p))
            regas!(run, min(rate * dt, v.ocean), depth)
        end
    end
    nothing
end
