using PlanetGenesis, TOML
function run(dir)
    ispath(dir) && error("choose a new directory")
    mkpath(joinpath(dir, "snapshots"))
    mkpath(joinpath(dir, "reference"))
    for (src, dest) in
        (("cooling", "configuration"), ("interior", "interior"), ("radiogenic", "radiogenic"))
        cp("configurations/$src.toml", joinpath(dir, "$dest.toml"))
    end
    config = joinpath(dir, "configuration.toml")
    cfg = TOML.parsefile(config)
    cfg["steps"] = 120
    cfg["snapshot_interval"] = 10
    open(io -> TOML.print(io, cfg), config, "w")
    c = load_config(joinpath(dir, "configuration.toml"))
    h = TOML.parsefile(joinpath(dir, "radiogenic.toml"))
    model = InteriorModel(;
        (Symbol(k) => v for (k, v) in TOML.parsefile(joinpath(dir, "interior.toml")))...
    )
    s = initialize_volume(c)
    r = conduction_reference(c)
    m = sum(s.metal)
    energy = thermal_content(s, c)
    open(joinpath(dir, "metrics.csv"), "w") do io
        println(
            io,
            "step,central_pressure,peak_gravity,central_density,temperature,metal_radius,energy_error,mass_error",
        )
        for i in 0:(c.steps)
            if i > 0
                result = step_interior!(
                    s, r, c, model; initial_power=h["initial_power"], half_life=h["half_life"]
                )
                energy += result.radioactive - result.loss
            end
            @assert abs(thermal_content(s, c) / energy - 1) < 1e-9 &&
                abs(sum(s.metal) / m - 1) < 1e-9
            @assert minimum(s.metal) >= -1e-8 && maximum(s.metal) <= 1 + 1e-8
            if i % 10 == 0
                f = interior_fields(s, c, model)
                d = diagnostics(s)
                println(
                    io,
                    join(
                        (
                            i,
                            f.edge_pressure[1],
                            maximum(f.edge_gravity),
                            f.shell_density[1],
                            d.mean_temperature,
                            d.mean_metal_radius,
                            thermal_content(s, c) / energy - 1,
                            sum(s.metal) / m - 1,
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
run(only(ARGS))
