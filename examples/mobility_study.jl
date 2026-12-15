include("validate_volume.jl")
function mobility_study(dir, deadline)
    base = TOML.parsefile("configurations/mobility.toml")
    ispath(dir) && error("Choose a new directory")
    mkpath(dir)
    cp("configurations/mobility.toml", joinpath(dir, "base.toml"))
    open(joinpath(dir, "results.csv"), "w") do io
        println(
            io,
            "seed,mobility_floor,temperature,metal_radius,liquid,heat_loss,heat_error,mass_error",
        )
        flush(io)
        for seed in 42:51, floor in (1.0, 0.5, 0.25, 0.1)
            time() >= deadline && return nothing
            cfg = merge(base, Dict{String,Any}("seed" => seed, "mobility_floor" => floor))
            c = Config(; (Symbol(k) => v for (k, v) in cfg)...)
            result = trial(c, deadline)
            isnothing(result) && return nothing
            println(io, join((seed, floor, result...), ','))
            flush(io)
        end
    end
end
mobility_study(ARGS[1], parse(Float64, ARGS[2]))
