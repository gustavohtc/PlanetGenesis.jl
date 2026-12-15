using PlanetGenesis, TOML
function compare_runs(a, b)
    for file in ("configuration", "melting", "rotation", "interior", "radiogenic")
        TOML.parsefile(joinpath(a, file * ".toml")) ==
        TOML.parsefile(joinpath(b, file * ".toml")) || error("mismatched $file")
    end
    c = load_config(joinpath(a, "configuration.toml"))
    println("step,temperature_abs,metal_abs,reference_temperature_abs,reference_metal_abs")
    for i in unique([collect(0:(c.snapshot_interval):(c.steps)); c.steps])
        errors = Float64[]
        for dir in ("snapshots", "reference")
            file = "state_" * lpad(i, 8, '0') * ".jls"
            x = load_snapshot(joinpath(a, dir, file))
            y = load_snapshot(joinpath(b, dir, file))
            @assert x.iteration == y.iteration == i && x.mask == y.mask
            append!(
                errors,
                (maximum(abs, x.temperature .- y.temperature), maximum(abs, x.metal .- y.metal)),
            )
        end
        @assert maximum(errors) < 1e-7
        println(join((i, errors...), ','))
    end
end
compare_runs(ARGS...)
