using PlanetGenesis, TOML
function run(dir)
    ispath(dir) && error("choose a new directory")
    mkpath(joinpath(dir, "snapshots"))
    mkpath(joinpath(dir, "reference"))
    for (src, dest) in (
        ("rotation", "rotation"),
        ("cooling", "configuration"),
        ("interior", "interior"),
        ("radiogenic", "radiogenic"),
    )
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
    params = TOML.parsefile(joinpath(dir, "rotation.toml"))
    spin = initialize_rotation(s, c, model; omega=params["omega"], drag_time=params["drag_time"])
    open(
        io -> TOML.print(io, Dict("momentum" => spin.momentum, "drag_time" => spin.drag_time)),
        joinpath(dir, "spin.toml"),
        "w",
    )
    m = sum(s.metal)
    energy = thermal_content(s, c)
    open(joinpath(dir, "metrics.csv"), "w") do io
        println(
            io,
            "step,central_pressure,peak_gravity,central_density,temperature,metal_radius,energy_error,mass_error,omega,inertia,momentum,equator_gravity,divergence",
        )
        div = 0.0
        for i in 0:(c.steps)
            if i > 0
                result = step_rotating!(
                    s, r, c, model, spin; initial_power=h["initial_power"], half_life=h["half_life"]
                )
                div = max(div, result.divergence)
                energy += result.radioactive - result.loss
            end
            @assert abs(thermal_content(s, c) / energy - 1) < 1e-9 &&
                abs(sum(s.metal) / m - 1) < 1e-9
            @assert minimum(s.metal) >= -1e-8 && maximum(s.metal) <= 1 + 1e-8
            if i % 10 == 0
                rot = rotating_interior(s, c, model, spin)
                f = rot.fields
                @assert abs(rot.omega * rot.inertia - spin.momentum) < 1e-12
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
                            rot.omega,
                            rot.inertia,
                            rot.omega * rot.inertia,
                            1 - rot.omega^2,
                            div,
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
