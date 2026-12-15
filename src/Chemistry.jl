"""
Partition a dilute tracer among metal, solid silicate and liquid silicate.
Ratios are C_metal/C_liquid and C_solid/C_liquid. All inputs are mass-based.
Returns inventories, so an absent phase receives zero even at an endpoint.
"""
function partition_trace(total::Real, metal::Real, melt::Real; metal_ratio::Real, solid_ratio::Real)
    q, m, f, dm, ds = Float64.((total, metal, melt, metal_ratio, solid_ratio))
    all(isfinite, (q, m, f, dm, ds)) && q >= 0 && 0 <= m <= 1 && 0 <= f <= 1 && dm > 0 && ds > 0 ||
        throw(ArgumentError("invalid partition inputs"))
    wm = m * dm
    ws = (1 - m) * (1 - f) * ds
    wl = (1 - m) * f
    norm = max(wm, ws, wl)
    weights = (wm / norm, ws / norm, wl / norm)
    amounts = map(w -> q * (w / sum(weights)), weights)
    (; metal=amounts[1], solid=amounts[2], liquid=amounts[3])
end

"""
Balanced reactions in molar units. Rows of atoms are elements and columns
are species. Each column of changes represents one reaction.
"""
struct ReactionNetwork
    atoms::Matrix{Int}
    changes::Matrix{Int}
    function ReactionNetwork(atoms::AbstractMatrix{<:Integer}, changes::AbstractMatrix{<:Integer})
        size(atoms, 2) == size(changes, 1) || throw(DimensionMismatch("species count"))
        !isempty(atoms) && !isempty(changes) || throw(ArgumentError("empty network"))
        all(>=(0), atoms) && all(j -> any(>(0), j), eachcol(atoms)) ||
            throw(ArgumentError("invalid atom counts"))
        all(j -> any(<(0), j) && any(>(0), j), eachcol(changes)) ||
            throw(ArgumentError("invalid reaction"))
        all(iszero, big.(atoms) * big.(changes)) || throw(ArgumentError("unbalanced reaction"))
        new(Matrix{Int}(atoms), Matrix{Int}(changes))
    end
end

"""
Apply requested forward extents to one closed cell. Competing reactions share
each limiting reagent proportionally. Products become available next call.
Extents are supplied by the caller, not inferred from temperature or pressure.
"""
function react(net::ReactionNetwork, inventory::AbstractVector, requested::AbstractVector)
    A = net.changes
    length(inventory) == size(A, 1) && length(requested) == size(A, 2) ||
        throw(DimensionMismatch("reaction or species count"))
    n = Float64.(inventory)
    x = Float64.(requested)
    all(t -> isfinite(t) && t >= 0, n) && all(t -> isfinite(t) && t >= 0, x) ||
        throw(ArgumentError("invalid inventory or extent"))
    demand = max.(-Float64.(A), 0) * x
    all(isfinite, demand) || throw(OverflowError("reaction demand"))
    for j in eachindex(x)
        scale = 1.0
        for i in eachindex(n)
            if A[i, j] < 0 && demand[i] > n[i]
                scale = min(scale, n[i] / demand[i])
            end
        end
        x[j] *= scale
    end
    final = n + A * x
    for i in eachindex(n)
        isfinite(final[i]) && final[i] >= -32eps(n[i]) || error("invalid reaction result")
        final[i] = max(final[i], 0.0)
    end
    (; inventory=final, extents=x)
end
