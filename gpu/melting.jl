# Long melting run on the device: same configuration and directory layout as
# examples/melting.jl, so examples/view_volume.jl renders it unchanged.
# Usage: ./gpu/julia gpu/melting.jl OUTPUT [steps] [snapshot_interval] [compositional_buoyancy]
using PlanetGenesis, TOML, Metal, KernelAbstractions
include(joinpath(@__DIR__, "..", "examples", "melt_context.jl"))

function run_device_melting(
    dir; steps=1500, interval=50, compositional_buoyancy=0.0, backend=MetalBackend()
)
    ispath(dir) && error("choose a new directory")
    mkpath(joinpath(dir, "snapshots"))
    mkpath(joinpath(dir, "reference"))
    root = joinpath(@__DIR__, "..", "configurations")
    for (src, dest) in (
        ("melting", "melting"),
        ("rotation", "rotation"),
        ("cooling", "configuration"),
        ("interior", "interior"),
        ("radiogenic", "radiogenic"),
    )
        cp(joinpath(root, "$src.toml"), joinpath(dir, "$dest.toml"))
    end
    config = joinpath(dir, "configuration.toml")
    cfg = TOML.parsefile(config)
    cfg["steps"] = steps
    cfg["snapshot_interval"] = interval
    cfg["compositional_buoyancy"] = compositional_buoyancy
    open(io -> TOML.print(io, cfg), config, "w")
    c = load_config(config)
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
    laws = melt_context(dir)
    m0 = sum(s.metal)
    run = device_run(
        backend,
        s,
        c;
        reference=r,
        interior=model,
        rotation=spin,
        melting=laws,
        radiogenic=(; initial_power=h["initial_power"], half_life=h["half_life"]),
    )
    started = time_ns()
    open(joinpath(dir, "metrics.csv"), "w") do io
        println(
            io,
            "step,seconds,temperature,metal_radius,mass_error,omega,liquid_metal,liquid_silicate,liquid_total",
        )
        for i in 0:steps
            i > 0 && device_step!(run)
            if i % interval == 0 || i == steps
                f = device_fetch(run)
                a, b = f.state, f.reference
                rot = rotating_interior(a, c, model, spin)
                ph = phase_fields(a, c, rot.fields.pressure, laws)
                d = diagnostics(a)
                m = sum(a.metal)
                line = (
                    i,
                    (time_ns() - started) / 1e9,
                    d.mean_temperature,
                    d.mean_metal_radius,
                    m / m0 - 1,
                    rot.omega,
                    sum(a.metal .* ph.metal) / m,
                    sum((1 .- a.metal) .* ph.silicate) / (count(a.mask) - m),
                    sum(ph.bulk) / count(a.mask),
                )
                println(io, join(line, ','))
                flush(io)
                println(join(round.(line; digits=4), "  "))
                name = snapshot_name(i)
                save_snapshot(joinpath(dir, "snapshots", name), a)
                save_snapshot(joinpath(dir, "reference", name), b)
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

if abspath(PROGRAM_FILE) == (@__FILE__)
    dir = ARGS[1]
    steps = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 1500
    interval = length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 50
    compositional_buoyancy = length(ARGS) >= 4 ? parse(Float64, ARGS[4]) : 0.0
    run_device_melting(dir; steps, interval, compositional_buoyancy)
end
