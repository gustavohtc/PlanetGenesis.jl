using PlanetGenesis
function radial_budget(dir)
    c = load_config(joinpath(dir, "configuration.toml"))
    files = sort(filter(x -> endswith(x, ".jls"), readdir(joinpath(dir, "snapshots"); join=true)))
    open(joinpath(dir, "radial.csv"), "w") do io
        println(io, "step,rmin,rmax,temperature,liquid,metal_fraction,share_of_total_metal")
        for file in files
            s = load_snapshot(file)
            m = sum(s.metal)
            for (lo, hi) in ((0.0, 0.1), (0.1, 0.25), (0.25, 0.5), (0.5, 0.75), (0.75, 1.0))
                zone = (lo .<= s.radius .< hi) .& s.mask
                t = s.temperature[zone]
                z = sum(s.metal[zone])
                println(
                    io,
                    join(
                        (
                            s.iteration,
                            lo,
                            hi,
                            sum(t) / length(t),
                            sum(liquid_fraction.(t, Ref(c))) / length(t),
                            z / length(t),
                            z / m,
                        ),
                        ',',
                    ),
                )
            end
        end
    end
end
foreach(radial_budget, ARGS)
