module PlanetGenesisMetalExt
import PlanetGenesis as PG
import Metal
using KernelAbstractions: @kernel, @index

# Red and black updates have disjoint writes. Each thread reads only the
# opposite color. Ghost cells outside the cube are padded with zero weight.
@kernel function sweep!(p, rhs, wx, wy, wz, invd, n, side, parity, omega)
    id = Int32(@index(Global, Linear)) - Int32(1)
    half = (n + Int32(1)) ÷ Int32(2)
    yz = id ÷ half
    y = yz % n
    z = yz ÷ n
    x = Int32(2) * (id % half) + ((y + z + parity) & Int32(1))
    if x < n
        a = Int32(2) + x + side * ((y + Int32(1)) + side * (z + Int32(1)))
        b = side * side
        @inbounds begin
            q =
                rhs[a] +
                wx[a] * p[a + 1] +
                wx[a - 1] * p[a - 1] +
                wy[a] * p[a + side] +
                wy[a - side] * p[a - side] +
                wz[a] * p[a + b] +
                wz[a - b] * p[a - b]
            p[a] += omega * (invd[a] * q - p[a])
        end
    end
end

struct Workspace{A}
    weights::NTuple{3,A}
    invd::A
    p::A
    rhs::A
    host::Array{Float32,3}
end

function PG.prepare_pressure(::Metal.MetalBackend, faces, n)
    side = n + 2
    host = zeros(Float32, side, side, side)
    weights = ntuple(_ -> zero(host), 3)
    diag = zero(host)
    idx = CartesianIndices((n, n, n))
    offset = CartesianIndex(1, 1, 1)
    for f in faces
        a = idx[f.a] + offset
        b = idx[f.b] + offset
        weights[f.axis][a] = f.weight
        diag[a] += f.weight
        diag[b] += f.weight
    end
    for i in eachindex(diag)
        diag[i] > 0 && (diag[i] = inv(diag[i]))
    end
    Workspace(
        map(Metal.MtlArray, weights),
        Metal.MtlArray(diag),
        Metal.MtlArray(host),
        Metal.MtlArray(host),
        host,
    )
end

function smooth!(w, r, n, passes)
    host = w.host
    inner = @view host[2:(end - 1), 2:(end - 1), 2:(end - 1)]
    inner .= r
    copyto!(w.rhs, host)
    fill!(w.p, 0.0f0)
    omega = Float32(2 / (1 + sin(pi / n) * 0.85))
    kernel = sweep!(Metal.MetalBackend(), 256)
    for _ in 1:passes, parity in (Int32(0), Int32(1))
        kernel(
            w.p,
            w.rhs,
            w.weights...,
            w.invd,
            Int32(n),
            Int32(n + 2),
            parity,
            omega;
            ndrange=cld(n, 2) * n * n,
        )
    end
    Metal.synchronize()
    copyto!(host, w.p)
    inner
end

# Mixed precision iterative refinement. Compute the defect with the original
# Float64 face weights, and finish in Float64 if smoothing stalls.
function PG.solve_pressure!(w::Workspace, r, faces, n)
    p = zero(r)
    err = sqrt(sum(abs2, r))
    tol = clamp(1e-10 * err, 1e-12, 1e-9)
    err <= tol && return p, 0
    b = copy(r)
    passes = 2n
    total = 0
    for _ in 1:5
        delta = smooth!(w, r, n, passes)
        p .+= delta
        total += passes
        PG.laplacian!(r, p, faces)
        @. r = b - r
        next = sqrt(sum(abs2, r))
        isfinite(next) || error("nonfinite Metal pressure correction")
        next <= tol && return p, total
        next >= 0.25err && break
        err = next
    end
    correction, it = PG.solve_pressure!(nothing, r, faces, n)
    p .+= correction
    p, total + it
end
end
