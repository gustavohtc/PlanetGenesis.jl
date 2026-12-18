# Physically calibrated mode (`device_run(...; physical=PhysicalPlanet())`).
# Time is in years. Heat moves by conduction (per-material conductivity) and
# by a mixing-length eddy diffusivity acting on potential temperature
# θ = T - Γ(P), the parameterized convection of magma oceans and of the
# solid mantle. Metal sinks at the Stokes speed of droplets in the silicate,
# limited per step. The surface loses heat at the smaller of the conductive
# and the (effective) radiative rate. No resolved flow in this mode.

mutable struct PhysicalFields{A,Q}
    k::A # conductivity, W/m/K
    logeta::A # natural log of viscosity, Pa s
    gamma::A # adiabatic offset Γ, dimensionless temperature
    eddy::A # eddy diffusivity, m²/s
    seg::A # segregation coefficient per step
    cool::A # boundary conductance per step
    source::A # adiabatic correction of the eddy flux
    old_T::A
    old_M::A
    q::Q
    shell_eddy::Vector{Float64} # m²/s per radial shell, relaxed between steps
    vol::Any # Volatiles, or nothing without volatile species
    flow::Any # TectonicState, or nothing without resolved convection
    heat::A # heat-producing elements relative to the mean (accretion heterogeneity)
end

physical_constants(p::PG.PhysicalPlanet, n, ::Type{F}) where {F} = (;
    Ts=F(p.temperature_scale),
    C=F(PG.volumetric_heat_capacity(p)),
    dx=F(2p.radius / n),
    R=F(p.radius),
    gs=F(PG.surface_gravity(p)),
    Ps=F(PG.pressure_scale(p)),
    alpha=F(p.expansivity),
    rho=F(p.mean_density),
    ks=F(p.silicate_conductivity),
    km=F(p.metal_conductivity),
    gamma_s=F(p.silicate_adiabat * PG.pressure_scale(p) / p.temperature_scale),
    gamma_m=F(p.metal_adiabat * PG.pressure_scale(p) / p.temperature_scale),
    log_melt=F(log(p.melt_viscosity)),
    log_liquid_metal=F(log(p.liquid_metal_viscosity)),
    log_solid_metal=F(log(p.solid_metal_viscosity)),
    log_solid=F(log(p.solidus_viscosity)),
    log_max=F(log(p.max_viscosity)),
    homologous=F(p.homologous),
    transition=F(p.rheological_transition),
    width=F(p.transition_width),
    stokes=F(
        2 *
        p.silicate_density *
        (p.density_ratio - 1) *
        PG.surface_gravity(p) *
        (p.droplet_radius^2 + p.diapir_radius^2) / 9,
    ),
    radiative=F(p.emissivity * PG.STEFAN_BOLTZMANN),
    Tsurf=F(p.surface_temperature),
    eddy_cap=F(p.eddy_cap),
    core_barrier=!p.eddy_across_core,
    seg_cap=F(p.segregation_cap),
    release=F(
        p.silicate_density * (p.density_ratio - 1) * PG.surface_gravity(p) * 2p.radius / n /
        (PG.volumetric_heat_capacity(p) * p.temperature_scale),
    ),
    floor=F(1e-12),
)

@kernel function add_weighted_heat!(H, M, X, mask, q)
    I = @index(Global, Cartesian)
    @inbounds if mask[I] != 0x00
        H[I] += q * X[I] * (one(q) - M[I])
    end
end

@inline smooth_step(x, w) = (one(x) + tanh(x / w)) / 2

# Conductivity, viscosity, adiabatic offset and segregation coefficient.
@kernel function cell_properties!(K, logeta, G, seg, T, M, P, pm, ps, mask, q, l, dts)
    I = @index(Global, Cartesian)
    F = eltype(T)
    @inbounds if mask[I] != 0x00
        m = M[I]
        TK = max(T[I] * q.Ts, F(100))
        K[I] = (one(F) - m) * q.ks + m * q.km
        # Homologous temperature: viscosity grows with distance below the solidus.
        Tsol = silicate_onset(P[I], l)
        solid = min(q.log_solid + q.homologous * (Tsol / max(T[I], F(0.05)) - one(F)), q.log_max)
        w = smooth_step(ps[I] - q.transition, q.width)
        silicate = w * q.log_melt + (one(F) - w) * solid
        wm = smooth_step(pm[I] - q.transition, q.width)
        metal = wm * q.log_liquid_metal + (one(F) - wm) * q.log_solid_metal
        logeta[I] = (one(F) - m) * silicate + m * metal
        G[I] = ((one(F) - m) * q.gamma_s + m * q.gamma_m) * P[I]
        speed = q.stokes / exp(silicate)
        seg[I] = min(q.seg_cap, speed * dts / q.dx)
    else
        K[I] = zero(F)
        logeta[I] = zero(F)
        G[I] = zero(F)
        seg[I] = zero(F)
    end
end

@inline function theta_slope(T, G, mask, I, n, ::Val{d}) where {d}
    F = eltype(T)
    J = shift(I, d, 1)
    K = shift(I, d, -1)
    a = active(mask, J, n)
    b = active(mask, K, n)
    h = F(2) / F(n)
    @inbounds t0 = T[I] - G[I]
    @inbounds if a && b
        ((T[J] - G[J]) - (T[K] - G[K])) / (2h)
    elseif a
        ((T[J] - G[J]) - t0) / h
    elseif b
        (t0 - (T[K] - G[K])) / h
    else
        zero(F)
    end
end

# Mixing-length eddy diffusivity (viscous and inertial limits, the smaller),
# from the radial superadiabatic gradient. Geometric relaxation with the
# previous value damps the lagged feedback between gradient and diffusivity.
@kernel function eddy!(E, T, G, logeta, factor, mask, q, n)
    I = @index(Global, Cartesian)
    F = eltype(T)
    @inbounds if mask[I] != 0x00
        x = cell_coord(I[1], n, F)
        y = cell_coord(I[2], n, F)
        z = cell_coord(I[3], n, F)
        r = sqrt(x * x + y * y + z * z)
        slope =
            theta_slope(T, G, mask, I, n, Val(1)) * x +
            theta_slope(T, G, mask, I, n, Val(2)) * y +
            theta_slope(T, G, mask, I, n, Val(3)) * z
        slope /= max(r, F(1e-6))
        excess = max(-slope, zero(F)) * q.Ts / q.R # K/m
        g = q.gs * r * factor[I]
        l = q.R * max(min(one(F) - r, r), F(0.5) / F(n))
        nu = exp(logeta[I]) / q.rho
        drive = q.alpha * g * excess
        viscous = drive * l^4 / (18nu)
        inertial = l^2 * sqrt(drive / 16)
        next = max(min(viscous, inertial), q.floor)
        E[I] = sqrt(max(E[I], q.floor) * next)
    else
        E[I] = zero(F)
    end
end

@inline function eddy_weight(E, M, I, J, q, dts)
    F = eltype(E)
    # With the core barrier, no eddy flux between a core and a mantle cell.
    @inbounds if q.core_barrier && ((M[I] > F(0.5)) != (M[J] > F(0.5)))
        return zero(F)
    end
    @inbounds min((E[I] + E[J]) / 2 * dts / (q.dx * q.dx), q.eddy_cap)
end

@inline function physical_face!(W, K, E, M, mask, q, dts, n, I, ::Val{d}) where {d}
    F = eltype(W)
    J = shift(I, d, 1)
    w = zero(F)
    @inbounds if active(mask, I, n) && active(mask, J, n)
        kh = 2K[I] * K[J] / (K[I] + K[J])
        w = kh / q.C * dts / (q.dx * q.dx) + eddy_weight(E, M, I, J, q, dts)
    end
    @inbounds W[I] = w
end

@kernel function physical_faces!(W1, W2, W3, K, E, M, mask, q, dts, n)
    I = @index(Global, Cartesian)
    physical_face!(W1, K, E, M, mask, q, dts, n, I, Val(1))
    physical_face!(W2, K, E, M, mask, q, dts, n, I, Val(2))
    physical_face!(W3, K, E, M, mask, q, dts, n, I, Val(3))
end

# The eddy flux acts on θ = T - Γ: its Γ part is a fixed, conservative source.
@kernel function adiabatic_source!(S, G, E, M, mask, q, dts, n)
    I = @index(Global, Cartesian)
    F = eltype(G)
    acc = zero(F)
    @inbounds if mask[I] != 0x00
        for d in 1:3, s in (-1, 1)
            J = shift(I, d, s)
            if active(mask, J, n)
                acc += eddy_weight(E, M, I, J, q, dts) * (G[I] - G[J])
            end
        end
    end
    @inbounds S[I] = acc
end

# Surface conductance per step: conduction (plus eddy transport) across half a
# cell, limited by grey radiation εσ(T⁴ - Ts⁴), linearized around T.
@kernel function surface_conductance!(cool, T, K, E, exposed, mask, q, dts)
    I = @index(Global, Cartesian)
    F = eltype(T)
    @inbounds if mask[I] != 0x00 && exposed[I] > zero(F)
        TK = T[I] * q.Ts
        conductive = (K[I] + q.C * E[I]) / (q.dx / 2)
        radiative = q.radiative * (TK * TK + q.Tsurf * q.Tsurf) * (TK + q.Tsurf)
        h = min(conductive, radiative)
        cool[I] = exposed[I] * h * dts / (q.C * q.dx)
    else
        cool[I] = zero(F)
    end
end

# Interior conductance to the surface per cell (W/K per face area): conduction
# and eddy transport across half a cell, or the thermal boundary layer of
# vigorous convection, q = 0.089 k ΔT (ρgαΔT/(κη))^(1/3) (Solomatov), which
# controls a magma ocean. ΔT uses the previous surface temperature `Tsurf`.
@kernel function boundary_conductance!(O, K, E, logeta, T, exposed, mask, q, Tsurf)
    I = @index(Global, Cartesian)
    F = eltype(O)
    @inbounds O[I] = if mask[I] != 0x00 && exposed[I] > zero(F)
        bulk = (K[I] + q.C * E[I]) / (q.dx / 2)
        dT = max(T[I] - Tsurf, zero(F)) * q.Ts
        kappa = K[I] / q.C
        layer = F(0.089) * K[I] * cbrt(q.rho * q.gs * q.alpha * dT / (kappa * exp(logeta[I])))
        exposed[I] * max(bulk, layer)
    else
        zero(F)
    end
end

# Conservative update Hn = H - L X - cool (X - exterior), L the face Laplacian.
@kernel function conduct_cells!(Hn, H, L, X, cool, mask, exterior)
    I = @index(Global, Cartesian)
    @inbounds Hn[I] = mask[I] != 0x00 ? H[I] - L[I] - cool[I] * (X[I] - exterior) : H[I]
end

@kernel function heat_loss!(O, X, cool, mask, exterior)
    I = @index(Global, Cartesian)
    @inbounds O[I] = mask[I] != 0x00 ? cool[I] * (X[I] - exterior) : zero(eltype(O))
end

# Potential energy released by metal descent (Δρ g Δr per unit volume moved),
# deposited half in each cell of the face.
@inline function release_axis(Q, G, I, n, omega2, e0, ::Val{d}) where {d}
    F = eltype(Q)
    acc = zero(F)
    K = shift(I, d, -1)
    @inbounds for (A, B) in ((I, shift(I, d, 1)), (K, I))
        inside(A, n) && inside(B, n) || continue
        q = Q[A]
        q == zero(F) && continue
        gravity = (one(F) - F(2A[d]) / F(n)) * face_gravity(G, A, B, d, omega2, true)
        acc += q * gravity * e0 / 2
    end
    acc
end

@kernel function dissipation!(H, Q1, Q2, Q3, G, mask, n, omega2, e0)
    I = @index(Global, Cartesian)
    @inbounds if mask[I] != 0x00
        H[I] +=
            release_axis(Q1, G, I, n, omega2, e0, Val(1)) +
            release_axis(Q2, G, I, n, omega2, e0, Val(2)) +
            release_axis(Q3, G, I, n, omega2, e0, Val(3))
    end
end

# Sums of three fields over each radius group.
@kernel function group_sums3!(a, b, c, X, Y, Z, perm, starts)
    g = @index(Global, Linear)
    F = eltype(X)
    @inbounds begin
        x = zero(F)
        y = zero(F)
        z = zero(F)
        for k in starts[g]:(starts[g + 1] - 1)
            i = perm[k]
            x += X[i]
            y += Y[i]
            z += Z[i]
        end
        a[g] = x
        b[g] = y
        c[g] = z
    end
end

@kernel function potential_temperature!(O, T, G)
    I = @index(Global, Cartesian)
    @inbounds O[I] = T[I] - G[I]
end

# Mixing-length eddy diffusivity from the radial profile of potential
# temperature (shell means), as in 1D magma-ocean models. Each interface uses
# the smaller of the viscous and inertial limits. Geometric relaxation damps the lagged
# feedback between diffusivity and gradient.
function resolved_viscosity(run)
    p = run.physics.planet
    convection_on(run) && !p.eddy_where_resolved ? p.convection_viscosity : Inf
end

# Shell means of potential temperature, log viscosity, gravity factor and
# metal (the radial profile the mixing length works on).
function shell_means(run)
    ph, s = run.phys, run.s
    launch(run, potential_temperature!, run.tmp, s.T, ph.gamma)
    launch(
        run,
        group_sums3!,
        run.group_sum,
        run.group_moment,
        run.group_a,
        run.tmp,
        ph.logeta,
        s.factor,
        run.perm,
        run.starts;
        ndrange=run.groups,
    )
    theta = Float64.(Array(run.group_sum))
    eta = Float64.(Array(run.group_moment))
    factor = Float64.(Array(run.group_a))
    launch(
        run,
        group_sums3!,
        run.group_sum,
        run.group_moment,
        run.group_a,
        s.metal,
        s.metal,
        s.metal,
        run.perm,
        run.starts;
        ndrange=run.groups,
    )
    metal = Float64.(Array(run.group_sum))
    K = length(run.shell_counts)
    t, e, f, m = zeros(K), zeros(K), zeros(K), zeros(K)
    for g in 1:(run.groups)
        k = run.group_shell[g]
        t[k] += theta[g]
        e[k] += eta[g]
        f[k] += factor[g]
        m[k] += metal[g]
    end
    t ./= run.shell_counts
    e ./= run.shell_counts
    f ./= run.shell_counts
    m ./= run.shell_counts
    (; t, e, f, m)
end

# Eddy diffusivity at each interior shell interface (index k + 1 is between
# shells k and k + 1) from the shell means, with the layer boundaries (the
# surface and each radius where the shell-mean metal crosses 1/2), the
# mixing length and the two limits, for the step and for diagnostics.
function shell_interfaces(run, means)
    q = run.phys.q
    t, e, f, m = means.t, means.e, means.f, means.m
    K = length(t)
    edges = [k / K for k in 1:(K - 1) if (m[k] - 0.5) * (m[k + 1] - 0.5) < 0]
    push!(edges, 1.0)
    Ts, R, gs, alpha, rho = Float64.((q.Ts, q.R, q.gs, q.alpha, q.rho))
    interface = zeros(K + 1)
    length_ = zeros(K + 1)
    viscous = zeros(K + 1)
    inertial = zeros(K + 1)
    resolved_ = falses(K + 1)
    for k in 1:(K - 1)
        r = k / K
        excess = max(t[k] - t[k + 1], 0.0) * Ts / (R / K)
        g = gs * r * (f[k] + f[k + 1]) / 2
        nu = exp((e[k] + e[k + 1]) / 2) / rho
        l = R * minimum(abs(r - b) for b in edges)
        drive = alpha * g * excess
        length_[k + 1] = l
        viscous[k + 1] = drive * l^4 / (18nu)
        inertial[k + 1] = l^2 * sqrt(drive / 16)
        interface[k + 1] = min(viscous[k + 1], inertial[k + 1])
        # Where the mantle flow is resolved (solid silicate at or above the
        # Darcy viscosity floor) it carries the heat itself: an eddy flux on
        # top would count convection twice and smear the plumes away.
        resolved = resolved_viscosity(run)
        if (m[k] + m[k + 1]) / 2 < 0.5 && nu * rho >= resolved
            interface[k + 1] = 0.0
            resolved_[k + 1] = true
        end
    end
    (; interface, edges, length=length_, viscous, inertial, resolved=resolved_)
end

function shell_eddy!(run)
    ph = run.phys
    F = float_type(run)
    means = shell_means(run)
    isnothing(ph.flow) || (ph.flow.shell_theta = means.t)
    interface = shell_interfaces(run, means).interface
    K = length(means.t)
    floor = 1e-12
    for k in 1:K
        # Thermal boundary layers: a cell takes the smaller of its interior
        # interfaces, so no eddy flux crosses a layer boundary. The surface
        # interface is excluded: there the radiative limit applies.
        below = k > 1 ? interface[k] : Inf
        above = k < K ? interface[k + 1] : Inf
        next = max(min(below, above), floor)
        ph.shell_eddy[k] = sqrt(max(ph.shell_eddy[k], floor) * next)
    end
    copyto!(run.group_a, F.(ph.shell_eddy[run.group_shell]))
    launch(
        run,
        scatter_groups!,
        ph.eddy,
        run.tmp,
        run.group_a,
        run.group_a,
        run.perm,
        run.starts;
        ndrange=run.groups,
    )
end

function physical_fields(run_backend, n, p::PG.PhysicalPlanet, weight, ::Type{F}) where {F}
    z() = KA.zeros(run_backend, F, n, n, n)
    PhysicalFields(
        z(),
        z(),
        z(),
        z(),
        z(),
        z(),
        z(),
        z(),
        z(),
        physical_constants(p, n, F),
        zeros(n ÷ 2),
        nothing, # volatiles are attached by device_run, which owns the metal field
        p.convection_length > 0 ? tectonic_state(run_backend, n, F) : nothing,
        (a = z(); copyto!(a, F.(weight)); a),
    )
end

function physical_step!(run, limit; hottest::Bool=true)
    s = run.s
    ph = run.phys
    q = ph.q
    F = float_type(run)
    mask, n = run.mask, run.n
    dt = min(run.dt, limit)
    dts = F(dt * PG.SECONDS_PER_YEAR)
    operation(run, :copy_old) do
        copyto!(ph.old_T, s.T)
        copyto!(ph.old_M, s.metal)
    end
    # Transport properties from the equilibrated state.
    operation(run, :properties) do
        launch(
            run,
            cell_properties!,
            ph.k,
            ph.logeta,
            ph.gamma,
            ph.seg,
            s.T,
            s.metal,
            s.pressure,
            s.phases[1],
            s.phases[2],
            mask,
            q,
            run.physics.laws,
            dts,
        )
    end
    operation(() -> shell_eddy!(run), run, :shell_eddy)
    operation(() -> convection_faces!(run, dts), run, :convection_faces)
    mg = run.thermal_multigrid
    W = mg.levels[1].W
    operation(run, :faces) do
        launch(run, physical_faces!, W..., ph.k, ph.eddy, s.metal, mask, q, dts, n)
        launch(run, adiabatic_source!, ph.source, ph.gamma, ph.eddy, s.metal, mask, q, dts, n)
    end
    operation(() -> surface_boundary!(run, dts), run, :boundary)
    # Backward Euler on the two-material energy.
    loss = operation(run, :energy) do
        p = run.params
        # The energy from the temperatures (equal to the stored one up to
        # the tolerance of the last equilibration).
        operation(run, :enthalpy) do
            launch(run, phase_energy!, s.H, s.T, s.phases[3], p.latent)
        end
        operation(run, :conduct) do
            s.H .+= ph.source
            X = run.excess
            copyto!(X, s.T)
            unit = merge(p, (; cooling=one(F)))
            implicit_solve!(
                run,
                X,
                (diag, rhs, x) -> launch(
                    run,
                    newton_phase_system!,
                    diag,
                    rhs,
                    x,
                    s.H,
                    s.pressure,
                    s.metal,
                    ph.cool,
                    mask,
                    unit,
                    run.physics.laws,
                ),
            )
            launch(run, laplace!, run.tmp, X, W..., n)
            launch(run, conduct_cells!, run.tmp2, s.H, run.tmp, X, ph.cool, mask, p.exterior)
            copyto!(s.H, run.tmp2)
            launch(run, heat_loss!, run.tmp, X, ph.cool, mask, p.exterior)
            Float64(sum(run.tmp))
        end
    end
    operation(() -> equilibrate!(run, s), run, :equilibrate)
    if convection_on(run) && ph.flow.substeps > 0
        operation(run, :convection) do
            convect_physical!(run)
            equilibrate!(run, s)
        end
    end
    operation(() -> segregation_step!(run, dts), run, :segregation)
    operation(run, :radiogenic) do
        heat = radiogenic_heat(run, dt)
        heat != 0 && launch(run, add_weighted_heat!, s.H, s.metal, ph.heat, mask, F(heat))
        decay!(run, s; energy=true, dt)
    end
    pipe = operation(() -> volatiles!(run, dt), run, :volatiles)
    operation(() -> equilibrate!(run, s), run, :equilibrate)
    operation(() -> surface_tectonics!(run, dt), run, :surface)
    # Adaptive step: bound the largest change of temperature and metal.
    change_T, change_M = operation(run, :step_control) do
        (
            Float64(mapreduce((a, b) -> abs(a - b), max, s.T, ph.old_T)),
            Float64(mapreduce((a, b) -> abs(a - b), max, s.metal, ph.old_M)),
        )
    end
    limits = (
        temperature=run.target_T / max(change_T, 1e-12),
        metal=run.target_M / max(change_M, 1e-12),
        # Keep the mantle flow within ~8 substeps.
        flow=convection_on(run) ? 6.4 / max(ph.flow.peak, 1e-12) : Inf,
    )
    ratio = minimum(limits)
    # What sets the next step: the tightest process, unless the growth cap
    # (×1.3 per step) or the bounds dt_min/dt_max bind first.
    limiter = keys(limits)[argmin(collect(limits))]
    # A step cut short to land on a requested age (`limit`) leaves the
    # adaptive candidate as it was: the next step resumes the same sequence.
    truncated = dt < run.dt
    if !truncated
        proposed = dt * clamp(ratio, 0.5, 1.3)
        run.dt = clamp(proposed, run.dt_min, run.dt_max)
        limiter = if proposed >= run.dt_max
            :dt_max
        elseif proposed <= run.dt_min
            :dt_min
        elseif ratio > 1.3
            :growth
        else
            limiter
        end
    end
    run.time += dt
    seconds = dt * PG.SECONDS_PER_YEAR
    flow = loss * Float64(q.C) * Float64(q.Ts) * Float64(q.dx)^3 / seconds
    operation(() -> climate_update!(run, dt, flow + pipe), run, :climate)
    # Where the temperature changed most (for diagnosing small steps): two
    # fields come to the host, so callers that do not print it can skip it.
    cell = if hottest
        operation(run, :hottest) do
            Tuple(argmax(abs.(Array(s.T) .- Array(ph.old_T))))
        end
    else
        nothing
    end
    (;
        dt,
        heat_flow=flow + pipe,
        heat_pipe=pipe,
        change_T,
        change_M,
        limiter,
        truncated,
        candidate=run.dt,
        hottest=cell,
    )
end

# Surface boundary: a fixed exterior or the climate's surface temperature.
function surface_boundary!(run, dts)
    s, ph, q, mask = run.s, run.phys, run.phys.q, run.mask
    F = float_type(run)
    planet = run.physics.planet
    if isnothing(planet.climate) || isnothing(ph.vol)
        launch(run, surface_conductance!, ph.cool, s.T, ph.k, ph.eddy, run.exposed, mask, q, dts)
        return nothing
    end
    # Surface temperature from the climate: conduction from the top cells
    # balances outgoing minus absorbed radiation.
    launch(
        run,
        boundary_conductance!,
        ph.cool,
        ph.k,
        ph.eddy,
        ph.logeta,
        s.T,
        run.exposed,
        mask,
        q,
        F(ph.vol.surface_temperature / Float64(q.Ts)),
    )
    face = Float64(q.dx)^2
    G = Float64(sum(ph.cool)) * face
    GT = Float64(dot(ph.cool, s.T)) * face * Float64(q.Ts)
    col = surface_columns(planet, ph.vol)
    Ttop = G > 0 ? GT / G : planet.surface_temperature
    Tsurf = PG.surface_temperature(
        planet.climate, run.time, G / col.area, Ttop, col.W, col.C, PG.surface_gravity(planet)
    )
    ph.vol.surface_temperature = Tsurf
    ph.vol.conductance = G / col.area
    ph.vol.top_temperature = Ttop
    # Linearize the loss in the top temperature: the interior conductance h
    # in series with the radiative response r = d(OLR)/dT, around the
    # current balance F0 = h (Ttop - Tsurf). The implicit solve then sees
    # h r/(h + r) (T - T_ext), which keeps large h stable.
    g = PG.surface_gravity(planet)
    olr(T) = PG.outgoing(planet.climate, T, col.W, col.C, g)
    r = max((olr(Tsurf + 1) - olr(max(Tsurf - 1, 1.0))) / 2, 1e-3)
    h = G / col.area
    if h > 0
        effective = h * r / (h + r)
        outside = Ttop - h * (Ttop - Tsurf) / effective
        ph.cool .*= F(effective / h)
        run.params = merge(run.params, (; exterior=F(outside / Float64(q.Ts))))
    else
        run.params = merge(run.params, (; exterior=F(Tsurf / Float64(q.Ts))))
    end
    ph.cool .*= dts / (q.C * q.dx)
    nothing
end

# Metal descent at the Stokes speed, limited per step.
function segregation_step!(run, dts)
    s, ph, q, mask, n = run.s, run.phys, run.phys.q, run.mask, run.n
    F = float_type(run)
    launch(
        run,
        cell_properties!,
        ph.k,
        ph.logeta,
        ph.gamma,
        ph.seg,
        s.T,
        s.metal,
        s.pressure,
        s.phases[1],
        s.phases[2],
        mask,
        q,
        run.physics.laws,
        dts,
    )
    peak = Float64(maximum(ph.seg))
    if peak > 0
        launch(run, face_gravity_bound!, run.tmp, s.factor, mask, n, F(s.centrifugal), true)
        k = max(1, ceil(Int, 6peak * Float64(maximum(run.tmp)) - 1e-12))
        run.segregation_substeps = k
        sub = merge(run.params, (; mixing=zero(F), segregation=F(1 / k)))
        for _ in 1:k
            segregate_once!(run, s, sub, true; bulk=ph.seg, release=q.release)
        end
    end
    nothing
end
