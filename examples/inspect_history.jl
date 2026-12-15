using PlanetGenesis
function inspect(dir)
    files = sort(filter(x -> endswith(x, ".jls"), readdir(joinpath(dir, "snapshots"); join=true)))
    c = load_config(joinpath(dir, "configuration.toml"))
    open(joinpath(dir, "flow.csv"), "w") do io
        println(
            io, "step,liquid_fraction,mobile_fraction,mean_square_flux_root,peak_flux,divergence"
        )
        for file in files
            s = load_snapshot(file)
            p = pressure_projection(s, c)
            f = liquid_fraction.(s.temperature[s.mask], Ref(c))
            rms = sqrt(sum(u -> sum(abs2, u), p.fluxes) / length(f))
            peak = maximum(u -> maximum(abs, u), p.fluxes)
            println(
                io,
                join(
                    (
                        s.iteration,
                        sum(f) / length(f),
                        count(>(0), f) / length(f),
                        rms,
                        peak,
                        p.divergence,
                    ),
                    ',',
                ),
            )
        end
    end
end
inspect(only(ARGS))
