using PlanetGenesis
function run_volume(config_path, out)
    c = load_config(config_path)
    s = initialize_volume(c)
    ispath(out) && error("Choose a new output directory")
    mkpath(joinpath(out, "snapshots"))
    cp(config_path, joinpath(out, "configuration.toml"))
    h, m = thermal_content(s, c), sum(s.metal)
    loss = 0.0
    open(joinpath(out, "metrics.csv"), "w") do io
        println(io, "step,temperature,metal_radius,metal_error,heat_error")
        for i in 0:(c.steps)
            if i > 0
                loss += step_with_balance!(s, c).loss
            end
            d = diagnostics(s)
            dm = d.metal_mass - m
            dh = thermal_content(s, c) - h + loss
            @assert abs(dm) < 1e-9 * m + 1e-10 && abs(dh) < 1e-9 * h + 1e-10
            @assert minimum(s.metal) >= -1e-8 && maximum(s.metal) <= 1 + 1e-8
            println(io, join((i, d.mean_temperature, d.mean_metal_radius, dm, dh), ','))
            flush(io)
            if i % c.snapshot_interval == 0 || i == c.steps
                save_snapshot(joinpath(out, "snapshots", "state_" * lpad(i, 8, '0') * ".jls"), s)
            end
        end
    end
end
@time run_volume(ARGS[1], ARGS[2])
