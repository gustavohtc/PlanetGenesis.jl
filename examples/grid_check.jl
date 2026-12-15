using PlanetGenesis
function grid_check(n)
    c = Config(;
        resolution=n,
        segregation=0,
        mixing=0,
        thermal_diffusion=0.125,
        boundary_cooling=0.125,
        exterior_temperature=0,
    )
    s = initialize_volume(c)
    s.temperature[s.mask] = sinc.(s.radius[s.mask])
    h = thermal_content(s)
    steps = n^2 ÷ 128
    loss = 0.0
    elapsed = @elapsed for i in 1:steps
        loss += PlanetGenesis.thermal_exchange!(s, c)
    end
    residual = abs(thermal_content(s) + loss - h) / h
    exact = sinc.(s.radius[s.mask]) * exp(-pi^2 / 256)
    rel = sqrt(sum(abs2, s.temperature[s.mask] - exact) / sum(abs2, exact))
    @assert residual < 1e-9
    return (; n, active=count(s.mask), cell_km=12742 / n, steps, elapsed, rel, residual)
end
function main()
    previous = Inf
    for n in (16, 32, 64, 128)
        row = grid_check(n)
        @assert row.rel < previous
        previous = row.rel
        n == 16 && println(join(keys(row), ','))
        println(join(values(row), ','))
    end
end
main()
