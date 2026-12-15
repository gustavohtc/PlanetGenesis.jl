using PlanetGenesis
function measure(f)
    c = Config(;
        resolution=64,
        seed=42,
        thermal_diffusion=0.12 / f,
        boundary_cooling=0.12 / f,
        segregation=0.08 / f,
        mixing=0.01 / f,
        buoyancy=2 / f,
        latent_heat=0.3,
        mobility_floor=0.1,
    )
    s = initialize_volume(c)
    r = conduction_reference(c)
    h = thermal_content(s, c)
    m = sum(s.metal)
    loss = 0.0
    for _ in 1:(240f)
        result = step_referenced!(s, r, c)
        loss += result.loss
        @assert abs(sum(s.metal) - m) < m * 1e-9
        @assert abs(thermal_content(s, c) - h + loss) < h * 1e-9
    end
    d = diagnostics(s)
    (;
        factor=f,
        temperature=d.mean_temperature,
        metal_radius=d.mean_metal_radius,
        liquid=sum(liquid_fraction.(s.temperature[s.mask], Ref(c))) / count(s.mask),
    )
end
path = only(ARGS)
ispath(path) && error("Choose a new CSV")
open(path, "w") do io
    for f in (1, 2, 4)
        row = measure(f)
        f == 1 && println(io, join(keys(row), ','))
        println(io, join(values(row), ','))
        flush(io)
    end
end
