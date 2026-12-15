using PlanetGenesis, TOML
function reference_run(root, seed, noise)
    cfg = TOML.parsefile("configurations/cooling.toml")
    cfg["seed"] = seed
    cfg["initial_noise"] = noise
    dir = joinpath(root, "seed_$(seed)_noise_$noise")
    ispath(dir) && error("Choose a new directory")
    mkpath(joinpath(dir, "snapshots"))
    mkpath(joinpath(dir, "reference"))
    path = joinpath(dir, "configuration.toml")
    open(path, "w") do io
        TOML.print(io, cfg)
    end
    c = load_config(path)
    s = initialize_volume(c)
    r = conduction_reference(c)
    m, h = sum(s.metal), thermal_content(s, c)
    loss = 0.0
    open(joinpath(dir, "metrics.csv"), "w") do io
        println(
            io,
            "step,temperature,reference_temperature,metal_radius,liquid,rms,divergence,heat_error,mass_error",
        )
        for i in 0:(c.steps)
            result = i == 0 ? (; loss=0.0, rms=0.0, divergence=0.0) : step_referenced!(s, r, c)
            loss += result.loss
            @assert noise > 0 || result.rms == 0
            dh = abs(thermal_content(s, c) - h + loss) / h
            dm = abs(sum(s.metal) - m) / m
            @assert dh < 1e-9 && dm < 1e-9
            @assert minimum(s.metal) >= -1e-8 && maximum(s.metal) <= 1 + 1e-8
            if i % c.snapshot_interval == 0
                d = diagnostics(s)
                liq = sum(liquid_fraction.(s.temperature[s.mask], Ref(c))) / count(s.mask)
                println(
                    io,
                    join(
                        (
                            i,
                            d.mean_temperature,
                            diagnostics(r).mean_temperature,
                            d.mean_metal_radius,
                            liq,
                            result.rms,
                            result.divergence,
                            dh,
                            dm,
                        ),
                        ',',
                    ),
                )
                flush(io)
                name = "state_" * lpad(i, 8, '0') * ".jls"
                save_snapshot(joinpath(dir, "snapshots", name), s)
                save_snapshot(joinpath(dir, "reference", name), r)
            end
        end
    end
end
for (seed, noise) in ((42, 0.0), (42, 0.02), (43, 0.02), (44, 0.02))
    @time reference_run(only(ARGS), seed, noise)
end
