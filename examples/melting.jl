using PlanetGenesis, TOML
include("melt_context.jl")
function run_melting(dir, backend=CPU(); resolution=nothing, steps=120)
    ispath(dir) && error("choose a new directory")
    mkpath(joinpath(dir, "snapshots"))
    mkpath(joinpath(dir, "reference"))
    for (src, dest) in (
        ("melting", "melting"),
        ("rotation", "rotation"),
        ("cooling", "configuration"),
        ("interior", "interior"),
        ("radiogenic", "radiogenic"),
    )
        cp("configurations/$src.toml", joinpath(dir, "$dest.toml"))
    end
    config = joinpath(dir, "configuration.toml")
    cfg = TOML.parsefile(config)
    cfg["steps"] = steps
    isnothing(resolution) || (cfg["resolution"] = resolution)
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
    laws = melt_context(dir)
    rot = rotating_interior(s, c, model, spin)
    phases = phase_fields(s, c, rot.fields.pressure, laws)
    energy = sum(phase_energy(s, c, phases)[s.mask])
    started = time_ns()
    open(joinpath(dir, "metrics.csv"), "w") do io
        println(
            io,
            "step,central_pressure,peak_gravity,central_density,temperature,metal_radius,energy_error,mass_error,omega,inertia,momentum,equator_gravity,divergence,liquid_metal,liquid_silicate,liquid_total",
        )
        div = 0.0
        for i in 0:(c.steps)
            if i > 0
                result = step_melting!(
                    s,
                    r,
                    c,
                    model,
                    spin,
                    laws;
                    backend,
                    initial_power=h["initial_power"],
                    half_life=h["half_life"],
                )
                phases = result.phases
                div = max(div, result.divergence)
                energy += result.radioactive - result.loss
            end
            @assert abs(sum(phase_energy(s, c, phases)[s.mask]) / energy - 1) < 1e-9 &&
                abs(sum(s.metal) / m - 1) < 1e-9
            @assert minimum(s.metal) >= -1e-8 && maximum(s.metal) <= 1 + 1e-8
            if i % c.snapshot_interval == 0 || i == c.steps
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
                            sum(phase_energy(s, c, phases)[s.mask]) / energy - 1,
                            sum(s.metal) / m - 1,
                            rot.omega,
                            rot.inertia,
                            rot.omega * rot.inertia,
                            1 - rot.omega^2,
                            div,
                            sum(s.metal .* phases.metal) / m,
                            sum((1 .- s.metal) .* phases.silicate) / (count(s.mask) - m),
                            sum(phases.bulk) / count(s.mask),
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
    elapsed = (time_ns() - started) / 1e9
    open(joinpath(dir, "timing.toml"), "w") do io
        TOML.print(
            io,
            Dict(
                "backend" => string(typeof(backend)),
                "seconds" => elapsed,
                "julia" => string(VERSION),
            ),
        )
    end
    println("Simulation with snapshots: ", elapsed, " s")
end
abspath(PROGRAM_FILE) == (@__FILE__) && run_melting(only(ARGS))
