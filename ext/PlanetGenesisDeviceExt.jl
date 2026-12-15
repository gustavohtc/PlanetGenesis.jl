module PlanetGenesisDeviceExt
# Device-resident direct volume model. Every kernel is written in gather form:
# a face quantity is evaluated by the same expression from both adjacent cells,
# so each exchange is antisymmetric and conserves the totals up to rounding.

import PlanetGenesis as PG
using PlanetGenesis: Config, VolumeState, DecayChain, TraceField
import KernelAbstractions as KA
using KernelAbstractions: @kernel, @index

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
# Cell-centre coordinate along an axis, as in the host code (2I/n - 1).
@inline axis_coord(i, n, ::Type{F}) where {F} = F(2i) / F(n) - one(F)

# ---------------------------------------------------------------- kernels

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

# Kernels that touch the three face arrays call a per-axis helper three times
# with a compile-time axis: GPU compilers reject runtime choice between arrays.

@inline function assemble_axis!(U, W, T, Tref, E, mask, p, n, use_ref, I, ::Val{d}) where {d}
    F = eltype(T)
    J = shift(I, d, 1)
    u = zero(F)
    w = zero(F)
    @inbounds if active(mask, I, n) && active(mask, J, n) && T[I] > p.solidus && T[J] > p.solidus
        w = one(F)
        if p.floor < one(F)
            a = mobility(T[I], p)
            b = mobility(T[J], p)
            w = 2a * b / (a + b)
        end
        anomaly = if use_ref
            ((T[I] - Tref[I]) + (T[J] - Tref[J])) / 2
        else
            (T[I] + T[J]) / 2 - p.initial
        end
        x = axis_coord(I[d], n, F)
        u = w * p.buoyancy * x * anomaly
        if p.composition > zero(F)
            u -= w * p.composition * x * ((E[I] + E[J]) / 2)
        end
    end
    @inbounds U[I] = u
    @inbounds W[I] = w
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

# Face buoyancy and weights for the face I -> I+e_d (stored at I).
@kernel function assemble!(U1, U2, U3, W1, W2, W3, T, Tref, E, mask, p, n, use_ref)
    I = @index(Global, Cartesian)
    assemble_axis!(U1, W1, T, Tref, E, mask, p, n, use_ref, I, Val(1))
    assemble_axis!(U2, W2, T, Tref, E, mask, p, n, use_ref, I, Val(2))
    assemble_axis!(U3, W3, T, Tref, E, mask, p, n, use_ref, I, Val(3))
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

# Metal exchanged through the face I -> I+e_d (positive: metal moves to I+e_d).
@inline function segregation_axis!(Q, M, T, mask, p, n, I, ::Val{d}) where {d}
    F = eltype(M)
    J = shift(I, d, 1)
    q = zero(F)
    @inbounds if active(mask, I, n) && active(mask, J, n)
        m = min(melt(T[I], p), melt(T[J], p))
        gravity = one(F) - F(2I[d]) / F(n)
        donor = gravity > zero(F) ? M[I] * (one(F) - M[J]) : M[J] * (one(F) - M[I])
        q = m * (p.mixing * (M[I] - M[J]) + p.segregation * gravity * donor)
    end
    @inbounds Q[I] = q
end

@kernel function segregation_faces!(Q1, Q2, Q3, M, T, mask, p, n)
    I = @index(Global, Cartesian)
    segregation_axis!(Q1, M, T, mask, p, n, I, Val(1))
    segregation_axis!(Q2, M, T, mask, p, n, I, Val(2))
    segregation_axis!(Q3, M, T, mask, p, n, I, Val(3))
end

@kernel function trace_split!(Cm, Cs, A, M, T, mask, p, metal_ratio, solid_ratio)
    I = @index(Global, Cartesian)
    @inbounds if mask[I] != 0x00
        m = M[I]
        f = melt(T[I], p)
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

include("device/multigrid.jl")

# ---------------------------------------------------------------- state

struct DeviceTracer{A,F}
    mass::A
    buffer::A
    metal_ratio::F
    solid_ratio::F
end

mutable struct DeviceRun{B,F,A,M,V,P,G}
    backend::B
    n::Int
    config::Config
    params::P
    limited::Bool
    decay_dt::Float64
    mask::M
    T::A
    Tref::Union{Nothing,A}
    metal::A
    tmp::A
    tmp2::A
    excess::A
    U::NTuple{3,A}
    W::NTuple{3,A}
    Q::NTuple{3,A}
    pressure::A
    r::A
    z::A
    d::A
    Ad::A
    Dinv::A
    perm::V
    starts::V
    groups::Int
    tracers::Vector{DeviceTracer{A,F}}
    chains::Vector{Tuple{Int,Int,Float64,Float64}}
    iteration::Int
    host_tracers::Vector{TraceField}
    multigrid::G
    solver::Symbol
    implicit::Bool
    thermal_multigrid::G
    exposed::A
    segregation_substeps::Int
    thermal_iterations::Int
    newton::Int
    thermal_solver::Symbol
end

device_params(c::Config, ::Type{F}) where {F} = (;
    solidus=F(c.solidus),
    liquidus=F(c.liquidus),
    latent=F(c.latent_heat),
    floor=F(c.mobility_floor),
    diffusion=F(c.thermal_diffusion),
    cooling=F(c.boundary_cooling),
    exterior=F(c.exterior_temperature),
    initial=F(c.initial_temperature),
    buoyancy=F(c.buoyancy),
    composition=F(c.compositional_buoyancy),
    mixing=F(c.mixing),
    segregation=F(c.segregation),
)

# Cells grouped by exact n²r², as in PG.lateral_anomaly.
function radius_groups(s::VolumeState)
    n = size(s.mask, 1)
    L = LinearIndices(s.mask)
    keys = Int[]
    cells = Int32[]
    for I in CartesianIndices(s.mask)
        s.mask[I] || continue
        push!(keys, sum(d -> (2I[d] - 1 - n)^2, 1:3))
        push!(cells, L[I])
    end
    order = sortperm(keys)
    keys, cells = keys[order], cells[order]
    starts = Int32[1]
    for k in 2:length(keys)
        keys[k] != keys[k - 1] && push!(starts, k)
    end
    push!(starts, length(keys) + 1)
    cells, starts
end

function PG.device_run(
    backend::KA.Backend,
    s::VolumeState,
    c::Config,
    chains::DecayChain...;
    eltype::Type{F}=Float32,
    reference::Bool=false,
    advection::Symbol=:upwind,
    decay_dt::Real=1.0,
    solver::Symbol=:multigrid,
    conduction::Symbol=:explicit,
    newton::Integer=2,
    thermal_solver::Symbol=:multigrid,
) where {F<:AbstractFloat}
    conduction in (:explicit, :implicit) ||
        throw(ArgumentError("conduction must be :explicit or :implicit"))
    implicit = conduction === :implicit
    # Diffusive and segregation coefficients are checked here: implicit
    # conduction and subcycled segregation accept larger steps.
    fields = (k => getfield(c, k) for k in fieldnames(Config))
    PG.validate(
        Config(;
            fields..., thermal_diffusion=0.1, boundary_cooling=0.1, segregation=0.0, mixing=0.0
        ),
    )
    coefficients = (c.thermal_diffusion, c.boundary_cooling, c.segregation, c.mixing)
    all(x -> isfinite(x) && x >= 0, coefficients) || throw(ArgumentError("invalid coefficients"))
    implicit ||
        max(c.thermal_diffusion, c.boundary_cooling) <= 1 / 6 ||
        throw(
            ArgumentError(
                "explicit conduction requires coefficients <= 1/6; use conduction=:implicit"
            ),
        )
    solver in (:multigrid, :jacobi) || throw(ArgumentError("solver must be :multigrid or :jacobi"))
    advection in (:upwind, :limited) ||
        throw(ArgumentError("advection must be :upwind or :limited"))
    n = size(s.mask, 1)
    size(s.mask) == ntuple(_ -> c.resolution, 3) || throw(DimensionMismatch("config"))
    segregation_substeps = max(1, ceil(Int, (c.mixing + c.segregation * (1 - 2 / n)) * 6 - 1e-12))
    dev(a) = (b = KA.allocate(backend, F, size(a)); copyto!(b, F.(a)); b)
    zeros_dev() = KA.zeros(backend, F, n, n, n)
    mask = KA.allocate(backend, UInt8, size(s.mask))
    copyto!(mask, UInt8.(s.mask))
    perm, starts = radius_groups(s)
    dperm = KA.allocate(backend, Int32, length(perm))
    copyto!(dperm, perm)
    dstarts = KA.allocate(backend, Int32, length(starts))
    copyto!(dstarts, starts)
    T = dev(s.temperature)
    host = TraceField[PG.chain_tracers(chains)...]
    tracers = DeviceTracer{typeof(T),F}[
        DeviceTracer(dev(t.mass), zeros_dev(), F(t.metal_ratio), F(t.solid_ratio)) for t in host
    ]
    index(t) = findfirst(x -> x === t, host)
    links = Tuple{Int,Int,Float64,Float64}[
        (index(ch.parent), index(ch.daughter), ch.half_life, ch.heat) for ch in chains
    ]
    Tref = if reference
        dev(ifelse.(s.mask, c.initial_temperature, c.exterior_temperature))
    else
        nothing
    end
    W = ntuple(_ -> zeros_dev(), 3)
    run = DeviceRun(
        backend,
        n,
        c,
        device_params(c, F),
        advection == :limited,
        Float64(decay_dt),
        mask,
        T,
        Tref,
        dev(s.metal),
        zeros_dev(),
        zeros_dev(),
        zeros_dev(),
        ntuple(_ -> zeros_dev(), 3),
        W,
        ntuple(_ -> zeros_dev(), 3),
        zeros_dev(),
        zeros_dev(),
        zeros_dev(),
        zeros_dev(),
        zeros_dev(),
        zeros_dev(),
        dperm,
        dstarts,
        length(starts) - 1,
        tracers,
        links,
        s.iteration,
        host,
        Multigrid(backend, F, n, W, zeros_dev()),
        solver,
        implicit,
        Multigrid(backend, F, n, ntuple(_ -> zeros_dev(), 3), zeros_dev()),
        zeros_dev(),
        segregation_substeps,
        0,
        Int(newton),
        thermal_solver,
    )
    if implicit
        mg = run.thermal_multigrid
        launch(run, conduction_setup!, mg.levels[1].W..., run.exposed, mask, run.params, n)
    end
    run
end

# ---------------------------------------------------------------- operators

launch(run, kernel, args...; ndrange=(run.n, run.n, run.n)) =
    kernel(run.backend, 256)(args...; ndrange)

function thermal!(run, T)
    p, mask, n = run.params, run.mask, run.n
    H, Hn = run.tmp, run.tmp2
    if p.latent > 0
        launch(run, to_enthalpy!, H, T, mask, p)
    else
        copyto!(H, T)
    end
    if run.implicit
        # Backward Euler. Newton on the piecewise-linear H(T), then a
        # conservative update from the solved temperatures, so the energy
        # balance is exact even if Newton stops early.
        mg = run.thermal_multigrid
        a = mg.levels[1]
        X = run.excess # scratch: excess is rebuilt before each projection
        copyto!(X, T)
        F = eltype(T)
        for _ in 1:(p.latent > 0 ? run.newton : 1)
            launch(run, newton_system!, a.shift, Hn, X, H, run.exposed, mask, p)
            if run.thermal_solver === :jacobi
                update_fine!(run.backend, mg)
            else
                update!(run.backend, mg)
            end
            run.thermal_iterations += mg_pcg!(
                run.backend,
                mg,
                X,
                Hn,
                run.r,
                run.z,
                run.d,
                run.Ad;
                rtol=F == Float32 ? 1e-6 : 1e-12,
                preconditioner=run.thermal_solver,
            )
        end
        launch(run, conduct!, Hn, H, X, mask, p, n)
    else
        launch(run, conduct!, Hn, H, T, mask, p, n)
    end
    if p.latent > 0
        launch(run, from_enthalpy!, T, Hn, mask, p)
    else
        copyto!(T, Hn)
    end
end

dot(a, b) = mapreduce(*, +, a, b)

# Jacobi-preconditioned CG on the weighted graph Laplacian, warm-started from
# the previous pressure. Each connected component has a consistent RHS.
function project!(run)
    run.solver === :jacobi && return project_jacobi!(run)
    n = run.n
    F = eltype(run.T)
    launch(run, divergence!, run.tmp, run.U..., n)
    update!(run.backend, run.multigrid)
    iterations = mg_pcg!(
        run.backend,
        run.multigrid,
        run.pressure,
        run.tmp,
        run.r,
        run.z,
        run.d,
        run.Ad;
        rtol=F == Float32 ? 1e-5 : 1e-11,
    )
    launch(run, correct!, run.U..., run.W..., run.pressure, n)
    iterations
end

# Reference solver: Jacobi-preconditioned CG.
function project_jacobi!(run)
    n = run.n
    F = eltype(run.T)
    U, W = run.U, run.W
    P, r, z, d, Ad, Dinv = run.pressure, run.r, run.z, run.d, run.Ad, run.Dinv
    launch(run, divergence!, run.tmp, U..., n)
    rhs = run.tmp
    norm_rhs = sqrt(dot(rhs, rhs))
    norm_rhs == 0 && (fill!(P, zero(F)); return 0)
    launch(run, inverse_diagonal!, Dinv, W..., n)
    launch(run, laplace!, Ad, P, W..., n)
    @. r = rhs - Ad
    @. z = Dinv * r
    copyto!(d, z)
    rz = dot(r, z)
    # Stop on the preconditioned residual relative to that of the RHS: two
    # host synchronizations per iteration.
    @. Ad = Dinv * rhs
    scale = dot(rhs, Ad)
    tol2 = (F == Float32 ? 1e-5 : 1e-11)^2 * scale
    iterations = 0
    checkpoint = rz
    while rz > tol2 && iterations < 40n
        iterations += 1
        launch(run, laplace!, Ad, d, W..., n)
        dAd = dot(d, Ad)
        dAd > 0 || break
        alpha = rz / dAd
        @. P += alpha * d
        @. r -= alpha * Ad
        @. z = Dinv * r
        next = dot(r, z)
        @. d = z + (next / rz) * d
        rz = next
        # Float32 can stall above the tolerance: stop when 50 iterations gain < 4x.
        if iterations % 50 == 0
            rz > checkpoint / 16 && break
            checkpoint = rz
        end
    end
    launch(run, correct!, U..., W..., P, n)
    iterations
end

function advect_field!(run, Q, substeps)
    launch(run, advect!, run.tmp2, Q, run.U..., run.mask, substeps, run.n, run.limited)
    copyto!(Q, run.tmp2)
end

function convect!(run)
    p, n = run.params, run.n
    F = eltype(run.T)
    if p.composition > 0
        launch(
            run, radial_anomaly!, run.excess, run.metal, run.perm, run.starts; ndrange=run.groups
        )
    end
    Tref = isnothing(run.Tref) ? run.T : run.Tref
    launch(
        run,
        assemble!,
        run.U...,
        run.W...,
        run.T,
        Tref,
        run.excess,
        run.mask,
        p,
        n,
        !isnothing(run.Tref),
    )
    iterations = project!(run)
    launch(run, outflow!, run.tmp, run.U..., n)
    peak = Float64(maximum(run.tmp))
    isfinite(peak) || error("nonfinite flow")
    peak <= 0.8 * 256 || throw(PG.StepTooLarge("Excessive flow; reduce buoyancy"))
    substeps = max(1, ceil(Int, peak / 0.8))
    if p.latent > 0
        copyto!(run.tmp, run.T)
        launch(run, to_enthalpy!, run.T, run.tmp, run.mask, p)
    end
    for _ in 1:substeps
        advect_field!(run, run.T, F(substeps))
        advect_field!(run, run.metal, F(substeps))
        for t in run.tracers
            advect_field!(run, t.mass, F(substeps))
        end
    end
    if p.latent > 0
        copyto!(run.tmp, run.T)
        launch(run, from_enthalpy!, run.T, run.tmp, run.mask, p)
    end
    (; substeps, iterations)
end

function segregate!(run)
    k = run.segregation_substeps
    base = run.params
    p = merge(base, (; mixing=base.mixing / k, segregation=base.segregation / k))
    for _ in 1:k
        segregate_once!(run, p)
    end
end

function segregate_once!(run, p)
    n, mask = run.n, run.mask
    Q = run.Q
    launch(run, segregation_faces!, Q..., run.metal, run.T, mask, p, n)
    for t in run.tracers
        launch(
            run,
            trace_split!,
            run.tmp,
            run.tmp2,
            t.mass,
            run.metal,
            run.T,
            mask,
            p,
            t.metal_ratio,
            t.solid_ratio,
        )
        launch(run, trace_faces!, run.U..., Q..., run.tmp, run.tmp2, n)
        launch(run, apply_faces!, t.buffer, t.mass, run.U..., n)
        copyto!(t.mass, t.buffer)
    end
    launch(run, apply_faces!, run.tmp, run.metal, Q..., n)
    copyto!(run.metal, run.tmp)
end

function PG.device_step!(run::DeviceRun)
    F = eltype(run.T)
    run.thermal_iterations = 0
    thermal!(run, run.T)
    isnothing(run.Tref) || thermal!(run, run.Tref)
    flow = if PG.flows(run.config) || !isnothing(run.Tref)
        convect!(run)
    else
        (; substeps=0, iterations=0)
    end
    segregate!(run)
    for (a, b, half_life, heat) in run.chains
        fraction = F(-expm1(-log(2) * run.decay_dt / half_life))
        launch(
            run,
            decay_cells!,
            run.T,
            run.tracers[a].mass,
            run.tracers[b].mass,
            run.mask,
            run.params,
            fraction,
            F(heat),
        )
    end
    run.iteration += 1
    KA.synchronize(run.backend)
    (;
        substeps=flow.substeps,
        pressure_iterations=flow.iterations,
        thermal_iterations=run.thermal_iterations,
    )
end

function PG.device_fetch(run::DeviceRun)
    KA.synchronize(run.backend)
    c = run.config
    host(a) = Float64.(Array(a))
    s = PG.rebuild_state("sphere", run.n, host(run.T), host(run.metal), run.iteration)
    tracers = map(zip(run.host_tracers, run.tracers)) do (h, t)
        out = TraceField(s; metal_ratio=h.metal_ratio, solid_ratio=h.solid_ratio)
        copyto!(out.mass, host(t.mass))
        out
    end
    reference = if isnothing(run.Tref)
        nothing
    else
        metal = ifelse.(s.mask, c.metal_fraction, 0.0)
        PG.rebuild_state("sphere", run.n, host(run.Tref), metal, run.iteration)
    end
    (; state=s, tracers, reference)
end

end
