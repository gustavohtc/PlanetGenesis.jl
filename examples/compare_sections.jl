using PlanetGenesis, Base64
function compare_sections(root)
    dirs = ["cooling64", "reference64/seed_42_noise_0.02", "reference64/seed_42_noise_0.0"]
    c = load_config(joinpath(root, first(dirs), "configuration.toml"))
    n = c.resolution
    data = UInt8[]
    steps = collect(0:(c.snapshot_interval):(c.steps))
    k = n ÷ 2 + 1
    for step in steps, dir in dirs
        name = "state_" * lpad(step, 8, '0') * ".jls"
        s = load_snapshot(joinpath(root, dir, "snapshots", name))
        @assert s.iteration == step && size(s.mask) == (n, n, n)
        for field in (
            s.temperature[:, :, k] / (c.initial_temperature + c.initial_noise),
            s.metal[:, :, k],
            liquid_fraction.(s.temperature[:, :, k], Ref(c)),
        )
            append!(
                data, vec(ifelse.(s.mask[:, :, k], round.(UInt8, 254 .* clamp.(field, 0, 1)), 0xff))
            )
        end
    end
    html = read(joinpath(@__DIR__, "comparison.html"), String)
    if isfile(joinpath(root, "rotation64", "rotacao.html"))
        html = replace(
            html, "<footer>" => "<footer><a href='rotation64/rotacao.html'>Rotação e correntes</a>"
        )
    end
    if isfile(joinpath(root, "melting64", "fusao.html"))
        html = replace(
            html, "<footer>" => "<footer><a href='melting64/fusao.html'>Fusão por material</a>"
        )
    end
    write(
        joinpath(root, "index.html"),
        replace(
            html, "@BYTES@" => base64encode(data), "@N@" => string(n), "@STEPS@" => string(steps)
        ),
    )
end
compare_sections(only(ARGS))
