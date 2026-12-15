using PlanetGenesis, Base64
function thermal_comparison(root)
    dirs = ["reference64/seed_42_noise_0.02", "radiogenic64"]
    c = load_config(joinpath(root, first(dirs), "configuration.toml"))
    n = c.resolution
    steps = collect(0:(c.snapshot_interval):(c.steps))
    data = UInt8[]
    stats = Float64[]
    for step in steps, dir in dirs
        path = joinpath(root, dir, "snapshots", "state_" * lpad(step, 8, '0') * ".jls")
        s = load_snapshot(path)
        @assert s.iteration == step
        k = n ÷ 2 + 1
        f = liquid_fraction.(s.temperature, Ref(c))
        for field in (
            s.temperature[:, :, k] / (c.initial_temperature + c.initial_noise),
            s.metal[:, :, k],
            f[:, :, k],
        )
            append!(
                data, vec(ifelse.(s.mask[:, :, k], round.(UInt8, 254 .* clamp.(field, 0, 1)), 0xff))
            )
        end
        center = s.radius .<= 0.1
        append!(
            stats,
            [
                sum(s.temperature[center]) / count(center),
                sum(f[s.mask]) / count(s.mask),
                sum(s.metal[s.radius .> 0.5]) / sum(s.metal),
            ],
        )
    end
    template = read(joinpath(@__DIR__, "thermal_comparison.html"), String)
    write(
        joinpath(root, "calor.html"),
        replace(
            template,
            "@BYTES@" => base64encode(data),
            "@N@" => string(n),
            "@STEPS@" => string(steps),
            "@STATS@" => string(stats),
        ),
    )
end
thermal_comparison(only(ARGS))
