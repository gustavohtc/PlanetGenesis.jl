using PlanetGenesis, TOML, Dates
# Sequential paired runs. A wall-clock limit never promotes a partial result.
function trial(c, deadline)
    s = initialize_volume(c)
    h, m = thermal_content(s, c), sum(s.metal)
    loss = 0.0
    maxheat = maxmass = 0.0
    for k in 1:(c.steps)
        time() >= deadline && return nothing
        loss += step_with_balance!(s, c).loss
        maxmass = max(maxmass, abs(sum(s.metal) - m) / m)
        maxheat = max(maxheat, abs(thermal_content(s, c) + loss - h) / h)
        @assert maxheat < 1e-9 && maxmass < 1e-9
        @assert minimum(s.temperature) >= c.exterior_temperature - 1e-7
        @assert maximum(s.temperature) <= c.initial_temperature + c.initial_noise + 1e-7
        @assert minimum(s.metal) >= -1e-8 && maximum(s.metal) <= 1 + 1e-8
    end
    d = diagnostics(s)
    liq = sum(liquid_fraction.(s.temperature[s.mask], Ref(c))) / count(s.mask)
    return (d.mean_temperature, d.mean_metal_radius, liq, loss / count(s.mask), maxheat, maxmass)
end
function ensemble(dir, deadline)
    base = TOML.parsefile("configurations/enthalpy.toml")
    ispath(dir) && error("Choose a new directory")
    mkpath(dir)
    cp("configurations/enthalpy.toml", joinpath(dir, "base.toml"))
    open(joinpath(dir, "results.csv"), "w") do io
        println(
            io,
            "seed,steps,buoyancy,latent_heat,segregation,temperature,metal_radius,liquid,heat_loss,heat_error,mass_error",
        )
        for seed in 42:1000
            for (b, l, g) in (
                (2.0, 0.3, 0.08),
                (0.0, 0.3, 0.08),
                (2.0, 0.0, 0.08),
                (2.0, 0.3, 0.0),
                (0.0, 0.0, 0.08),
            )
                time() >= deadline && return nothing
                cfg = merge(
                    base,
                    Dict(
                        "seed" => seed,
                        "buoyancy" => b,
                        "latent_heat" => l,
                        "segregation" => g,
                        "steps" => 240,
                    ),
                )
                c = Config(; (Symbol(k) => v for (k, v) in cfg)...)
                result = trial(c, deadline)
                isnothing(result) && return nothing
                row = join((seed, c.steps, b, l, g, result...), ',')
                println(io, row)
                flush(io)
                println(now(), " ", row)
            end
        end
    end
end
abspath(PROGRAM_FILE) == (@__FILE__) && ensemble(ARGS[1], parse(Float64, ARGS[2]))
