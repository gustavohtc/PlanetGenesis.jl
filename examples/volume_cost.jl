using PlanetGenesis
function benchmark(n, limit)
    c = Config(;
        resolution=n,
        segregation=0.08,
        thermal_diffusion=0.12,
        boundary_cooling=0.12,
        latent_heat=0.3,
        buoyancy=2,
        mobility_floor=0.1,
    )
    s = initialize_volume(c)
    r = conduction_reference(c)
    h = thermal_content(s, c)
    m = sum(s.metal)
    for i in 1:8
        time() > limit && break
        result = @timed step_referenced!(s, r, c)
        h -= result.value.loss
        @assert abs(thermal_content(s, c) - h) / h < 1e-9
        @assert abs(sum(s.metal) / m - 1) < 1e-9
        println(join((n, i, result.time, result.bytes, result.value.divergence), ','))
        flush(stdout)
    end
end
println("n,iteration,seconds,allocated_bytes,divergence")
limit = time() + 90
benchmark(64, limit)
benchmark(128, limit)
