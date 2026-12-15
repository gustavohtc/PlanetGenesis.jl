# Device kernels. Every face kernel is written in gather form: a face
# quantity is evaluated by the same expression from both adjacent cells, so
# each exchange is antisymmetric and conserves totals up to rounding. Kernels
# that touch the three face arrays call a per-axis helper three times with a
# compile-time axis: GPU compilers reject a runtime choice between arrays.

# ---------------------------------------------------------------- helpers

@inline shift(I, d, s) =
    CartesianIndex(I[1] + (d == 1) * s, I[2] + (d == 2) * s, I[3] + (d == 3) * s)
@inline inside(I, n) = 1 <= I[1] <= n && 1 <= I[2] <= n && 1 <= I[3] <= n
@inline active(mask, I, n) = inside(I, n) && mask[I] != 0x00

@inline melt(t, p) = clamp((t - p.solidus) / (p.liquidus - p.solidus), zero(t), one(t))
@inline enthalpy(t, p) = t + p.latent * melt(t, p)
@inline function temperature(h, p)
    h <= p.solidus && return h
    h >= p.liquidus + p.latent && return h - p.latent
    p.solidus + (h - p.solidus) / (one(h) + p.latent / (p.liquidus - p.solidus))
end
@inline mobility(t, p) = p.floor^(one(t) - melt(t, p))
# Face coordinate along an axis, as in the host code (2I/n - 1).
@inline axis_coord(i, n, ::Type{F}) where {F} = F(2i) / F(n) - one(F)
# Cell-centre coordinate, as PG.coord.
@inline cell_coord(i, n, ::Type{F}) where {F} = F(2i - 1 - n) / F(n)

# Gravity scale of a face, as PG.gravity_scale: one without self-gravity,
# the mean radial factor of the two cells otherwise, minus the centrifugal
# term on horizontal faces when the sphere rotates.
@inline function face_gravity(G, I, J, d, omega2, use)
    use || return one(omega2)
    @inbounds g = (G[I] + G[J]) / 2
    d == 3 ? g : g - omega2
end

# ---------------------------------------------------------------- melting laws

# MeltModel as a flat tuple: metal (m*) and silicate (s*) linear intervals.
device_laws(l::PG.MeltModel, ::Type{F}) where {F} = (;
    ms=F(l.metal.solidus),
    ml=F(l.metal.liquidus),
    mk=F(l.metal.slope),
    md=F(l.metal.depression),
    mx=F(l.metal.solute),
    mq=F(l.metal.knee),
    mu=F(l.metal.upper),
    ss=F(l.silicate.solidus),
    sl=F(l.silicate.liquidus),
    sk=F(l.silicate.slope),
    sd=F(l.silicate.depression),
    sx=F(l.silicate.solute),
    sq=F(l.silicate.knee),
    su=F(l.silicate.upper),
)
@inline metal_onset(p, l) = l.ms + l.mk * p + (l.mu - l.mk) * max(p - l.mq, zero(p)) - l.md * l.mx
@inline silicate_onset(p, l) =
    l.ss + l.sk * p + (l.su - l.sk) * max(p - l.sq, zero(p)) - l.sd * l.sx
@inline metal_fraction(t, p, l) = clamp((t - metal_onset(p, l)) / (l.ml - l.ms), zero(t), one(t))
@inline silicate_fraction(t, p, l) =
    clamp((t - silicate_onset(p, l)) / (l.sl - l.ss), zero(t), one(t))

# PG.phase_temperature: invert the piecewise-affine H(T).
@inline function phase_temperature(h, p, m, L, l)
    L == zero(L) && return h
    sa = metal_onset(p, l)
    sb = silicate_onset(p, l)
    wa = l.ml - l.ms
    wb = l.sl - l.ss
    h <= min(sa, sb) && return h
    h - L >= max(sa + wa, sb + wb) && return h - L
    ma = L * m
    mb = L * (one(m) - m)
    rhs = h
    slope = one(h)
    if h >= sa + wa + ma + mb * silicate_fraction(sa + wa, p, l)
        rhs -= ma
    elseif h > sa + mb * silicate_fraction(sa, p, l)
        slope += ma / wa
        rhs += sa * (ma / wa)
    end
    if h >= sb + wb + mb + ma * metal_fraction(sb + wb, p, l)
        rhs -= mb
    elseif h > sb + ma * metal_fraction(sb, p, l)
        slope += mb / wb
        rhs += sb * (mb / wb)
    end
    rhs / slope
end

@kernel function phase_fields!(pm, ps, bulk, hm, hs, T, P, M, mask, l, L)
    I = @index(Global, Cartesian)
    @inbounds if mask[I] != 0x00
        t = T[I]
        a = metal_fraction(t, P[I], l)
        b = silicate_fraction(t, P[I], l)
        m = M[I]
        pm[I] = a
        ps[I] = b
        bulk[I] = m * a + (one(m) - m) * b
        hm[I] = t + L
        hs[I] = t + L * b
    else
        z = zero(eltype(pm))
        pm[I] = z
        ps[I] = z
        bulk[I] = z
        hm[I] = z
        hs[I] = z
    end
end

@kernel function phase_energy!(H, T, bulk, L)
    I = @index(Global, Cartesian)
    @inbounds H[I] = T[I] + L * bulk[I]
end

@kernel function invert_phases!(T, err, H, P, M, mask, l, L)
    I = @index(Global, Cartesian)
    @inbounds if mask[I] != 0x00
        t = phase_temperature(H[I], P[I], M[I], L, l)
        err[I] = abs(t - T[I])
        T[I] = t
    else
        err[I] = zero(eltype(err))
    end
end

# ---------------------------------------------------------------- heat

@kernel function to_enthalpy!(H, T, mask, p)
    I = @index(Global, Cartesian)
    @inbounds H[I] = mask[I] != 0x00 ? enthalpy(T[I], p) : T[I]
end

@kernel function from_enthalpy!(T, H, mask, p)
    I = @index(Global, Cartesian)
    @inbounds T[I] = mask[I] != 0x00 ? temperature(H[I], p) : H[I]
end

# Explicit conduction of enthalpy H driven by temperature T.
@kernel function conduct!(Hn, H, T, mask, p, n)
    I = @index(Global, Cartesian)
    @inbounds if mask[I] != 0x00
        acc = H[I]
        t = T[I]
        for d in 1:3, s in (-1, 1)
            J = shift(I, d, s)
            if active(mask, J, n)
                acc -= p.diffusion * (t - T[J])
            else
                acc -= p.cooling * (t - p.exterior)
            end
        end
        Hn[I] = acc
    else
        Hn[I] = H[I]
    end
end

# Implicit conduction: constant face conductances and exposed-face counts.
@kernel function conduction_setup!(W1, W2, W3, exposed, mask, p, n)
    I = @index(Global, Cartesian)
    F = eltype(exposed)
    count = zero(F)
    @inbounds for d in 1:3, s in (-1, 1)
        active(mask, I, n) && !active(mask, shift(I, d, s), n) && (count += one(F))
    end
    @inbounds begin
        exposed[I] = count
        W1[I] = active(mask, I, n) && active(mask, shift(I, 1, 1), n) ? p.diffusion : zero(F)
        W2[I] = active(mask, I, n) && active(mask, shift(I, 2, 1), n) ? p.diffusion : zero(F)
        W3[I] = active(mask, I, n) && active(mask, shift(I, 3, 1), n) ? p.diffusion : zero(F)
    end
end

# Newton linearization of H(T) + K T = H_old around T: diagonal and RHS.
# Inactive cells get the identity, so they keep the exterior temperature.
@kernel function newton_system!(diagonal, rhs, T, Hold, exposed, mask, p)
    I = @index(Global, Cartesian)
    F = eltype(T)
    @inbounds if mask[I] != 0x00
        t = T[I]
        inside_interval = p.latent > zero(F) && p.solidus < t < p.liquidus
        c = inside_interval ? one(F) + p.latent / (p.liquidus - p.solidus) : one(F)
        k = p.cooling * exposed[I]
        diagonal[I] = c + k
        rhs[I] = Hold[I] - enthalpy(t, p) + c * t + k * p.exterior
    else
        diagonal[I] = one(F)
        rhs[I] = T[I]
    end
end

# The same for the two-material energy H = T + L (m f_metal + (1-m) f_silicate).
@kernel function newton_phase_system!(diagonal, rhs, T, Hold, P, M, exposed, mask, p, l)
    I = @index(Global, Cartesian)
    F = eltype(T)
    @inbounds if mask[I] != 0x00
        t = T[I]
        q = P[I]
        m = M[I]
        L = p.latent
        a = metal_onset(q, l)
        b = silicate_onset(q, l)
        c = one(F)
        a < t < a + (l.ml - l.ms) && (c += L * m / (l.ml - l.ms))
        b < t < b + (l.sl - l.ss) && (c += L * (one(F) - m) / (l.sl - l.ss))
        h = t + L * (m * metal_fraction(t, q, l) + (one(F) - m) * silicate_fraction(t, q, l))
        k = p.cooling * exposed[I]
        diagonal[I] = c + k
        rhs[I] = Hold[I] - h + c * t + k * p.exterior
    else
        diagonal[I] = one(F)
        rhs[I] = T[I]
    end
end

# PG.deposit_heat!: radioactive heat per unit silicate, through the enthalpy.
@kernel function deposit_heat!(T, M, mask, p, q)
    I = @index(Global, Cartesian)
    @inbounds if mask[I] != 0x00
        T[I] = temperature(enthalpy(T[I], p) + q * (one(q) - M[I]), p)
    end
end

# Melting mode: the same source added to the two-material energy.
@kernel function add_silicate_heat!(H, M, mask, q)
    I = @index(Global, Cartesian)
    @inbounds if mask[I] != 0x00
        H[I] += q * (one(q) - M[I])
    end
end

@kernel function decay_cells!(T, P, D, mask, p, fraction, heat)
    I = @index(Global, Cartesian)
    @inbounds if mask[I] != 0x00
        x = P[I] * fraction
        if x != zero(x)
            P[I] -= x
            D[I] += x
            q = x * heat
            if q != zero(q)
                T[I] = temperature(enthalpy(T[I], p) + q, p)
            end
        end
    end
end

# Melting mode: decay heat goes to the two-material energy.
@kernel function decay_energy!(H, P, D, mask, fraction, heat)
    I = @index(Global, Cartesian)
    @inbounds if mask[I] != 0x00
        x = P[I] * fraction
        if x != zero(x)
            P[I] -= x
            D[I] += x
            H[I] += x * heat
        end
    end
end

# ---------------------------------------------------------------- buoyancy and projection

# Face buoyancy and weights for the face I -> I+e_d (stored at I). Mobility
# follows the single solidus or, in melting mode, the bulk melt fraction.
@inline function assemble_axis!(
    U, W, T, Tref, E, G, melt_frac, mask, p, n, use_ref, omega2, use_gravity, use_melt, I, ::Val{d}
) where {d}
    F = eltype(T)
    J = shift(I, d, 1)
    u = zero(F)
    w = zero(F)
    @inbounds if active(mask, I, n) && active(mask, J, n)
        mobile = if use_melt
            melt_frac[I] > zero(F) && melt_frac[J] > zero(F)
        else
            T[I] > p.solidus && T[J] > p.solidus
        end
        if mobile
            w = one(F)
            if p.floor < one(F)
                a = use_melt ? p.floor^(one(F) - melt_frac[I]) : mobility(T[I], p)
                b = use_melt ? p.floor^(one(F) - melt_frac[J]) : mobility(T[J], p)
                w = 2a * b / (a + b)
            end
            anomaly = if use_ref
                ((T[I] - Tref[I]) + (T[J] - Tref[J])) / 2
            else
                (T[I] + T[J]) / 2 - p.initial
            end
            g = face_gravity(G, I, J, d, omega2, use_gravity)
            x = axis_coord(I[d], n, F)
            u = w * p.buoyancy * x * anomaly * g
            if p.composition > zero(F)
                u -= w * p.composition * x * ((E[I] + E[J]) / 2) * g
            end
        end
    end
    @inbounds U[I] = u
    @inbounds W[I] = w
end

@kernel function assemble!(
    U1,
    U2,
    U3,
    W1,
    W2,
    W3,
    T,
    Tref,
    E,
    G,
    melt_frac,
    mask,
    p,
    n,
    use_ref,
    omega2,
    use_gravity,
    use_melt,
)
    I = @index(Global, Cartesian)
    args = (T, Tref, E, G, melt_frac, mask, p, n, use_ref, omega2, use_gravity, use_melt, I)
    assemble_axis!(U1, W1, args..., Val(1))
    assemble_axis!(U2, W2, args..., Val(2))
    assemble_axis!(U3, W3, args..., Val(3))
end

# Net outflow through the faces of axis d: U[I] - U[I-e_d].
@inline function net_axis(U, I, n, ::Val{d}) where {d}
    K = shift(I, d, -1)
    @inbounds inside(K, n) ? U[I] - U[K] : U[I]
end

@kernel function divergence!(r, U1, U2, U3, n)
    I = @index(Global, Cartesian)
    @inbounds r[I] =
        net_axis(U1, I, n, Val(1)) + net_axis(U2, I, n, Val(2)) + net_axis(U3, I, n, Val(3))
end

@kernel function apply_faces!(dst, src, Q1, Q2, Q3, n)
    I = @index(Global, Cartesian)
    @inbounds dst[I] =
        src[I] - net_axis(Q1, I, n, Val(1)) - net_axis(Q2, I, n, Val(2)) -
        net_axis(Q3, I, n, Val(3))
end

@inline function laplace_axis(x, W, I, n, ::Val{d}) where {d}
    acc = zero(eltype(x))
    J = shift(I, d, 1)
    K = shift(I, d, -1)
    @inbounds inside(J, n) && (acc += W[I] * (x[I] - x[J]))
    @inbounds inside(K, n) && (acc += W[K] * (x[I] - x[K]))
    acc
end

# Weighted graph Laplacian y = B W B' x.
@kernel function laplace!(y, x, W1, W2, W3, n)
    I = @index(Global, Cartesian)
    @inbounds y[I] =
        laplace_axis(x, W1, I, n, Val(1)) +
        laplace_axis(x, W2, I, n, Val(2)) +
        laplace_axis(x, W3, I, n, Val(3))
end

@inline function weight_axis(W, I, n, ::Val{d}) where {d}
    K = shift(I, d, -1)
    @inbounds inside(K, n) ? W[I] + W[K] : W[I]
end

@kernel function inverse_diagonal!(D, W1, W2, W3, n)
    I = @index(Global, Cartesian)
    acc =
        weight_axis(W1, I, n, Val(1)) +
        weight_axis(W2, I, n, Val(2)) +
        weight_axis(W3, I, n, Val(3))
    @inbounds D[I] = acc > zero(acc) ? inv(acc) : zero(acc)
end

@inline function correct_axis!(U, W, P, I, ::Val{d}) where {d}
    @inbounds if W[I] != zero(eltype(W))
        U[I] -= W[I] * (P[I] - P[shift(I, d, 1)])
    end
end

@kernel function correct!(U1, U2, U3, W1, W2, W3, P, n)
    I = @index(Global, Cartesian)
    correct_axis!(U1, W1, P, I, Val(1))
    correct_axis!(U2, W2, P, I, Val(2))
    correct_axis!(U3, W3, P, I, Val(3))
end

@inline function outflow_axis(U, I, n, ::Val{d}) where {d}
    K = shift(I, d, -1)
    @inbounds out = max(U[I], zero(eltype(U)))
    @inbounds inside(K, n) && (out -= min(U[K], zero(eltype(U))))
    out
end

@kernel function outflow!(O, U1, U2, U3, n)
    I = @index(Global, Cartesian)
    @inbounds O[I] =
        outflow_axis(U1, I, n, Val(1)) +
        outflow_axis(U2, I, n, Val(2)) +
        outflow_axis(U3, I, n, Val(3))
end

# Coriolis increment, as PG.rotating_projection: each horizontal face gets
# ±k w times the mean of the four surrounding faces of the other component.
@kernel function coriolis!(I1, I2, I3, X1, X2, W1, W2, k, n)
    I = @index(Global, Cartesian)
    F = eltype(I1)
    @inbounds begin
        q = zero(F)
        J = shift(I, 1, 1)
        if W1[I] != zero(F) && inside(J, n)
            v = X2[I] + X2[J]
            if I[2] > 1
                v += X2[shift(I, 2, -1)] + X2[shift(J, 2, -1)]
            end
            q = k * W1[I] * (v / 4)
        end
        I1[I] = q
        q = zero(F)
        J = shift(I, 2, 1)
        if W2[I] != zero(F) && inside(J, n)
            v = X1[I] + X1[J]
            if I[1] > 1
                v += X1[shift(I, 1, -1)] + X1[shift(J, 1, -1)]
            end
            q = -k * W2[I] * (v / 4)
        end
        I2[I] = q
        I3[I] = zero(F)
    end
end

# ---------------------------------------------------------------- radial groups

# Deviation from the mean over cells at exactly the same radius.
@kernel function radial_anomaly!(E, M, perm, starts)
    g = @index(Global, Linear)
    @inbounds begin
        a = starts[g]
        b = starts[g + 1] - 1
        total = zero(eltype(M))
        for k in a:b
            total += M[perm[k]]
        end
        mean = total / (b - a + 1)
        for k in a:b
            E[perm[k]] = M[perm[k]] - mean
        end
    end
end

# Per radius group: sum of the uncompressed density and of its axial moment
# (PG.solve_interior), with metal as additive specific volume.
@kernel function group_density!(
    sums, moments, T, M, perm, starts, alpha, T0, D, n, rotating, volume
)
    g = @index(Global, Linear)
    F = eltype(T)
    @inbounds begin
        acc = zero(F)
        mom = zero(F)
        for k in starts[g]:(starts[g + 1] - 1)
            c = perm[k]
            m = M[c]
            mix = volume ? one(F) - m + m * D : one(F) / (one(F) - m + m / D)
            d = exp(-alpha * (T[c] - T0)) * mix
            acc += d
            if rotating
                i = (c - 1) % n + 1
                j = ((c - 1) ÷ n) % n + 1
                mom += d * (cell_coord(i, n, F)^2 + cell_coord(j, n, F)^2)
            end
        end
        sums[g] = acc
        moments[g] = mom
    end
end

# Radial fields depend only on the radius: write each group's value to its cells.
@kernel function scatter_groups!(A, B, a, b, perm, starts)
    g = @index(Global, Linear)
    @inbounds for k in starts[g]:(starts[g + 1] - 1)
        A[perm[k]] = a[g]
        B[perm[k]] = b[g]
    end
end

# ---------------------------------------------------------------- transport

# Value carried through the face K -> K+e_d by the signed flux f (cells/substep).
@inline function face_value(Q, mask, K, d, f, n, limited)
    J = shift(K, d, 1)
    if !limited
        return f > zero(f) ? Q[K] : Q[J]
    end
    if f > zero(f)
        c0, down = Q[K], Q[J]
        B = shift(K, d, -1)
        up = active(mask, B, n) ? Q[B] : c0
        a = f
    else
        c0, down = Q[J], Q[K]
        B = shift(J, d, 1)
        up = active(mask, B, n) ? Q[B] : c0
        a = -f
    end
    l, r = c0 - up, down - c0
    slope = l * r > zero(l) ? 2l * r / (l + r) : zero(l)
    c0 + (one(a) - a) * slope / 2
end

@inline function advect_axis(Q, U, mask, substeps, n, limited, I, ::Val{d}) where {d}
    acc = zero(eltype(Q))
    @inbounds f = U[I] / substeps
    if f != zero(f)
        acc -= f * face_value(Q, mask, I, d, f, n, limited)
    end
    K = shift(I, d, -1)
    if inside(K, n)
        @inbounds g = U[K] / substeps
        if g != zero(g)
            acc += g * face_value(Q, mask, K, d, g, n, limited)
        end
    end
    acc
end

@kernel function advect!(dst, Q, U1, U2, U3, mask, substeps, n, limited)
    I = @index(Global, Cartesian)
    @inbounds dst[I] =
        Q[I] +
        advect_axis(Q, U1, mask, substeps, n, limited, I, Val(1)) +
        advect_axis(Q, U2, mask, substeps, n, limited, I, Val(2)) +
        advect_axis(Q, U3, mask, substeps, n, limited, I, Val(3))
end

# ---------------------------------------------------------------- segregation

# Metal exchanged through the face I -> I+e_d (positive: metal moves to I+e_d),
# as PG.segregation_step!. With phases, only molten metal moves and the face
# carries its enthalpy minus that of the returning silicate (array H).
@inline function segregation_axis!(
    Q, H, M, T, G, pm, bulk, hm, hs, mask, p, n, omega2, use_gravity, use_phases, I, ::Val{d}
) where {d}
    F = eltype(M)
    J = shift(I, d, 1)
    q = zero(F)
    heat = zero(F)
    @inbounds if active(mask, I, n) && active(mask, J, n)
        m = use_phases ? min(bulk[I], bulk[J]) : min(melt(T[I], p), melt(T[J], p))
        gravity = (one(F) - F(2I[d]) / F(n)) * face_gravity(G, I, J, d, omega2, use_gravity)
        donor = gravity > zero(F) ? M[I] * (one(F) - M[J]) : M[J] * (one(F) - M[I])
        q = m * (p.mixing * (M[I] - M[J]) + p.segregation * gravity * donor)
        if use_phases
            if q > zero(F)
                q *= pm[I]
                heat = q * (hm[I] - hs[J])
            else
                q *= pm[J]
                heat = q * (hm[J] - hs[I])
            end
        end
    end
    @inbounds Q[I] = q
    @inbounds H[I] = heat
end

@kernel function segregation_faces!(
    Q1, Q2, Q3, H1, H2, H3, M, T, G, pm, bulk, hm, hs, mask, p, n, omega2, use_gravity, use_phases
)
    I = @index(Global, Cartesian)
    args = (M, T, G, pm, bulk, hm, hs, mask, p, n, omega2, use_gravity, use_phases, I)
    segregation_axis!(Q1, H1, args..., Val(1))
    segregation_axis!(Q2, H2, args..., Val(2))
    segregation_axis!(Q3, H3, args..., Val(3))
end

# Largest |gravity| over a cell's positive faces, for the six-face bound.
@inline function gravity_axis(G, mask, n, omega2, use_gravity, I, ::Val{d}) where {d}
    F = eltype(G)
    J = shift(I, d, 1)
    active(mask, I, n) && active(mask, J, n) || return zero(F)
    abs((one(F) - F(2I[d]) / F(n)) * face_gravity(G, I, J, d, omega2, use_gravity))
end

@kernel function face_gravity_bound!(O, G, mask, n, omega2, use_gravity)
    I = @index(Global, Cartesian)
    @inbounds O[I] = max(
        gravity_axis(G, mask, n, omega2, use_gravity, I, Val(1)),
        gravity_axis(G, mask, n, omega2, use_gravity, I, Val(2)),
        gravity_axis(G, mask, n, omega2, use_gravity, I, Val(3)),
    )
end

# Tracer split between metal and silicate. Melt is the single-curve fraction
# or, in melting mode, the silicate phase fraction.
@kernel function trace_split!(Cm, Cs, A, M, T, ps, mask, p, metal_ratio, solid_ratio, use_phases)
    I = @index(Global, Cartesian)
    @inbounds if mask[I] != 0x00
        m = M[I]
        f = use_phases ? ps[I] : melt(T[I], p)
        ds = (one(f) - f) * solid_ratio + f
        base = A[I] / (m * metal_ratio + (one(m) - m) * ds)
        Cm[I] = base * metal_ratio
        Cs[I] = base * ds
    end
end

@inline function trace_axis!(D, Q, Cm, Cs, I, ::Val{d}) where {d}
    @inbounds q = Q[I]
    if q == zero(q)
        @inbounds D[I] = q
    else
        J = shift(I, d, 1)
        @inbounds D[I] = q * (q >= zero(q) ? Cm[I] - Cs[J] : Cm[J] - Cs[I])
    end
end

@kernel function trace_faces!(D1, D2, D3, Q1, Q2, Q3, Cm, Cs, n)
    I = @index(Global, Cartesian)
    trace_axis!(D1, Q1, Cm, Cs, I, Val(1))
    trace_axis!(D2, Q2, Cm, Cs, I, Val(2))
    trace_axis!(D3, Q3, Cm, Cs, I, Val(3))
end
