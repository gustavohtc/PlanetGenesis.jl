# Aggregation multigrid for A x = shift .* x + L_W x, where L_W is the graph
# Laplacian with face weights W on an m³ grid (zero weight: no connection).
# Coarse cells aggregate 2×2×2 blocks. With piecewise-constant prolongation P,
# the Galerkin operator Pᵀ A P is again of this form: coarse face weights sum
# the fine faces between two blocks and coarse shifts sum the block shifts.
# A symmetric V-cycle (red-black Gauss–Seidel, reversed on the way up) is a
# symmetric preconditioner for conjugate gradients.

struct Level{A}
    m::Int
    W::NTuple{3,A}
    shift::A
    invd::A
    x::A
    b::A
    r::A
end

struct Multigrid{A}
    levels::Vector{Level{A}}
    coarse_sweeps::Int
    smoothing::Int
    over_correction::Float64
end

@kernel function shift_diagonal!(invd, shift, W1, W2, W3, m)
    I = @index(Global, Cartesian)
    acc =
        shift[I] +
        weight_axis(W1, I, m, Val(1)) +
        weight_axis(W2, I, m, Val(2)) +
        weight_axis(W3, I, m, Val(3))
    @inbounds invd[I] = acc > zero(acc) ? inv(acc) : zero(acc)
end

@inline function neighbours(x, W, I, m, ::Val{d}) where {d}
    acc = zero(eltype(x))
    J = shift(I, d, 1)
    K = shift(I, d, -1)
    @inbounds inside(J, m) && (acc += W[I] * x[J])
    @inbounds inside(K, m) && (acc += W[K] * x[K])
    acc
end

# One color of red-black Gauss–Seidel. The launch covers only that color:
# thread id -> (y, z) row and every other x, in Int32 arithmetic.
@kernel function gauss_seidel!(x, b, W1, W2, W3, invd, m, color)
    id = Int32(@index(Global, Linear)) - Int32(1)
    m32 = Int32(m)
    half = (m32 + Int32(1)) >> 1
    yz = id ÷ half
    y = yz % m32
    z = yz ÷ m32
    xx = Int32(2) * (id % half) + ((Int32(color) + y + z + Int32(1)) & Int32(1))
    I = CartesianIndex(Int(xx) + 1, Int(y) + 1, Int(z) + 1)
    @inbounds if xx < m32 && invd[I] != zero(eltype(invd))
        s =
            b[I] +
            neighbours(x, W1, I, m, Val(1)) +
            neighbours(x, W2, I, m, Val(2)) +
            neighbours(x, W3, I, m, Val(3))
        x[I] = invd[I] * s
    end
end

@kernel function shifted_residual!(r, b, x, shift, W1, W2, W3, m)
    I = @index(Global, Cartesian)
    @inbounds r[I] =
        b[I] - shift[I] * x[I] - laplace_axis(x, W1, I, m, Val(1)) -
        laplace_axis(x, W2, I, m, Val(2)) - laplace_axis(x, W3, I, m, Val(3))
end

@kernel function shifted_apply!(y, x, shift, W1, W2, W3, m)
    I = @index(Global, Cartesian)
    @inbounds y[I] =
        shift[I] * x[I] +
        laplace_axis(x, W1, I, m, Val(1)) +
        laplace_axis(x, W2, I, m, Val(2)) +
        laplace_axis(x, W3, I, m, Val(3))
end

@inline children(c, m) = (2c - 1):min(2c, m)

@kernel function restrict!(bc, r, mf)
    C = @index(Global, Cartesian)
    acc = zero(eltype(bc))
    @inbounds for k in children(C[3], mf), j in children(C[2], mf), i in children(C[1], mf)
        acc += r[i, j, k]
    end
    @inbounds bc[C] = acc
end

@kernel function prolong_add!(x, xc, scale)
    I = @index(Global, Cartesian)
    @inbounds x[I] += scale * xc[(I[1] + 1) >> 1, (I[2] + 1) >> 1, (I[3] + 1) >> 1]
end

@inline function coarse_axis(W, C, mf, ::Val{d}) where {d}
    # Fine faces leaving the top layer of block C along d.
    acc = zero(eltype(W))
    top = 2C[d]
    top < mf || return acc
    r1 = d == 1 ? (top:top) : children(C[1], mf)
    r2 = d == 2 ? (top:top) : children(C[2], mf)
    r3 = d == 3 ? (top:top) : children(C[3], mf)
    @inbounds for k in r3, j in r2, i in r1
        acc += W[i, j, k]
    end
    acc
end

@kernel function coarsen!(Wc1, Wc2, Wc3, sc, W1, W2, W3, s, mf)
    C = @index(Global, Cartesian)
    acc = zero(eltype(sc))
    @inbounds for k in children(C[3], mf), j in children(C[2], mf), i in children(C[1], mf)
        acc += s[i, j, k]
    end
    @inbounds begin
        sc[C] = acc
        Wc1[C] = coarse_axis(W1, C, mf, Val(1))
        Wc2[C] = coarse_axis(W2, C, mf, Val(2))
        Wc3[C] = coarse_axis(W3, C, mf, Val(3))
    end
end

"""
Levels down to at most 4³ cells. Level 1 shares the caller's weights.
Piecewise-constant prolongation underestimates the coarse correction, so it is
scaled by `over_correction` (< 2 keeps the preconditioner positive definite).
On the 128³ Darcy problem 1.9 cut the PCG iterations from 12 to 4.
"""
function Multigrid(
    backend, ::Type{F}, n, W, shift; smoothing=2, coarse_sweeps=8, over_correction=1.9
) where {F}
    alloc(m) = KA.zeros(backend, F, m, m, m)
    levels = Level{typeof(shift)}[]
    m = n
    while true
        weights = isempty(levels) ? W : ntuple(_ -> alloc(m), 3)
        s = isempty(levels) ? shift : alloc(m)
        push!(levels, Level(m, weights, s, alloc(m), alloc(m), alloc(m), alloc(m)))
        m <= 4 && break
        m = cld(m, 2)
    end
    Multigrid(levels, coarse_sweeps, smoothing, Float64(over_correction))
end

# Coarsest level (at most 4³ cells): one thread runs symmetric Gauss–Seidel
# sweeps (lexicographic forward, then backward) in a single launch.
@inline function relax!(x, b, W1, W2, W3, invd, m, i, j, k)
    I = CartesianIndex(i, j, k)
    @inbounds if invd[I] != zero(eltype(invd))
        s =
            b[I] +
            neighbours(x, W1, I, m, Val(1)) +
            neighbours(x, W2, I, m, Val(2)) +
            neighbours(x, W3, I, m, Val(3))
        x[I] = invd[I] * s
    end
end

@kernel function coarse_solve!(x, b, W1, W2, W3, invd, m, sweeps)
    @inbounds for _ in 1:sweeps
        for k in 1:m, j in 1:m, i in 1:m
            relax!(x, b, W1, W2, W3, invd, m, i, j, k)
        end
        for k in m:-1:1, j in m:-1:1, i in m:-1:1
            relax!(x, b, W1, W2, W3, invd, m, i, j, k)
        end
    end
end

"Recompute only the fine-level inverse diagonal (enough for Jacobi)."
function update_fine!(backend, mg::Multigrid)
    a = mg.levels[1]
    shift_diagonal!(backend, 64)(a.invd, a.shift, a.W..., a.m; ndrange=(a.m, a.m, a.m))
end

"Rebuild the coarse operators after the level-1 weights or shift changed."
function update!(backend, mg::Multigrid)
    L = mg.levels
    for l in eachindex(L)
        a = L[l]
        if l > 1
            f = L[l - 1]
            coarsen!(backend, 64)(a.W..., a.shift, f.W..., f.shift, f.m; ndrange=(a.m, a.m, a.m))
        end
        shift_diagonal!(backend, 64)(a.invd, a.shift, a.W..., a.m; ndrange=(a.m, a.m, a.m))
    end
end

function smooth!(backend, a::Level, sweeps, order)
    k = gauss_seidel!(backend, 64)
    for _ in 1:sweeps, color in order
        k(a.x, a.b, a.W..., a.invd, a.m, color; ndrange=cld(a.m, 2) * a.m * a.m)
    end
end

function vcycle!(backend, mg::Multigrid, l=1)
    a = mg.levels[l]
    fill!(a.x, zero(eltype(a.x)))
    if l == length(mg.levels)
        smooth!(backend, a, mg.coarse_sweeps, (0, 1))
        smooth!(backend, a, mg.coarse_sweeps, (1, 0))
        return nothing
    end
    smooth!(backend, a, mg.smoothing, (0, 1))
    shifted_residual!(backend, 64)(a.r, a.b, a.x, a.shift, a.W..., a.m; ndrange=(a.m, a.m, a.m))
    c = mg.levels[l + 1]
    restrict!(backend, 64)(c.b, a.r, a.m; ndrange=(c.m, c.m, c.m))
    vcycle!(backend, mg, l + 1)
    prolong_add!(backend, 64)(a.x, c.x, eltype(a.x)(mg.over_correction); ndrange=(a.m, a.m, a.m))
    smooth!(backend, a, mg.smoothing, (1, 0))
end

function precondition!(backend, mg, z, r, kind)
    a = mg.levels[1]
    if kind === :jacobi
        @. z = a.invd * r
    else
        copyto!(a.b, r)
        vcycle!(backend, mg)
        copyto!(z, a.x)
    end
end

"""
Multigrid-preconditioned CG for A x = rhs, warm-started from x. Stops when the
residual norm falls below `rtol` times that of `rhs`, or stalls. Returns the
iteration count. Work arrays r, z, d, q have the fine-grid size.
"""
function mg_pcg!(
    backend, mg::Multigrid, x, rhs, r, z, d, q; rtol, maxiter=200, preconditioner=:multigrid
)
    a = mg.levels[1]
    m = a.m
    nd = (m, m, m)
    apply = shifted_apply!(backend, 64)
    norm_rhs = sqrt(dot(rhs, rhs))
    norm_rhs == 0 && (fill!(x, zero(eltype(x))); return 0)
    apply(q, x, a.shift, a.W..., m; ndrange=nd)
    @. r = rhs - q
    tol2 = (rtol * norm_rhs)^2
    rr = dot(r, r)
    rr <= tol2 && return 0
    precondition!(backend, mg, z, r, preconditioner)
    copyto!(d, z)
    rz = dot(r, z)
    iterations = 0
    best = rr
    while iterations < maxiter
        iterations += 1
        apply(q, d, a.shift, a.W..., m; ndrange=nd)
        dq = dot(d, q)
        dq > 0 || break
        alpha = rz / dq
        @. x += alpha * d
        @. r -= alpha * q
        rr = dot(r, r)
        rr <= tol2 && break
        # Float32 can stall: stop after 8 iterations without a 2x gain.
        if iterations % 8 == 0
            rr > best / 4 && break
            best = rr
        end
        precondition!(backend, mg, z, r, preconditioner)
        next = dot(r, z)
        @. d = z + (next / rz) * d
        rz = next
    end
    iterations
end
