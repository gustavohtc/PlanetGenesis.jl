"Toy conservative metal/silicate exchange. This is NOT a fluid or momentum solver."
function segregation_step!(s::PlanetState, c::Config)
    M, next = s.metal, s.scratch
    copyto!(next, M)
    nx, ny = size(M)
    # Process each face once; all fluxes use the old state.
    for j in 1:ny, i in 1:nx
        s.mask[i, j] || continue
        for (di, dj) in ((1, 0), (0, 1))
            a, b = i + di, j + dj
            1 <= a <= nx && 1 <= b <= ny && s.mask[a, b] || continue
            mobility = min(
                liquid_fraction(s.temperature[i, j], c), liquid_fraction(s.temperature[a, b], c)
            )
            ma, mb = M[i, j], M[a, b]
            # Positive flux means metal moves from (i,j) to (a,b).
            inward = s.radius[i, j] - s.radius[a, b]
            directed = if inward > 0
                ma * (1 - mb)
            elseif inward < 0
                -mb * (1 - ma)
            else
                0.0
            end
            flux = mobility * (c.mixing * (ma - mb) + c.segregation * directed)
            next[i, j] -= flux
            next[a, b] += flux
        end
    end
    s.metal, s.scratch = s.scratch, s.metal
    return s
end
