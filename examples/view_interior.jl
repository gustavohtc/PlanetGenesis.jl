using PlanetGenesis, Base64, TOML
include("interior_context.jl")
function viewer(dir)
    c = load_config(joinpath(dir, "configuration.toml"))
    model, spin = interior_context(dir)
    files = sort(filter(x -> endswith(x, ".jls"), readdir(joinpath(dir, "snapshots"); join=true)))
    frames = map(files) do path
        s = load_snapshot(path)
        result = background(s, c, model, spin)
        f = isnothing(spin) ? result : result.fields
        (; fields=(f.density, f.gravity, f.pressure), mask=s.mask, step=s.iteration)
    end
    lo = [floor(minimum(minimum(x.fields[1][x.mask]) for x in frames); digits=2), 0.0, 0.0]
    hi = [ceil(maximum(maximum(x.fields[j]) for x in frames); digits=2) for j in 1:3]
    data = UInt8[]
    for x in frames, j in 1:3
        level = (x.fields[j] .- lo[j]) ./ (hi[j] - lo[j])
        append!(data, vec(ifelse.(x.mask, round.(UInt8, 254 .* clamp.(level, 0, 1)), 0xff)))
    end
    template = read(joinpath(@__DIR__, "volume.html"), String)
    html = replace(
        template,
        "Interior planetário" => "Estrutura interna",
        "Temperatura" => "Densidade relativa",
        "Fração metálica" => "Gravidade radial",
        "Fração líquida" => "Pressão hidrostática",
        "Passos e temperatura adimensionais." => "Grandezas adimensionais. Densidade média e gravidade na superfície valem 1. Pressão nula na superfície.",
        "<aside>0" => "<aside><b id='lo'></b>",
        "sel.selectedIndex?'1':'@MAX@'" => "$hi[sel.selectedIndex].toLocaleString('pt-BR');document.getElementById('lo').textContent=$lo[sel.selectedIndex].toLocaleString('pt-BR')",
        "@N@" => string(c.resolution),
        "@STEPS@" => string([x.step for x in frames]),
        "@DATA@" => base64encode(data),
    )
    isnothing(spin) || (
        html = replace(
            html,
            "Pressão hidrostática" => "Pressão média nas cascas",
            "Gravidade radial" => "Gravidade sem centrífuga",
        )
    )
    write(joinpath(dir, "estrutura.html"), html)
end
viewer(only(ARGS))
