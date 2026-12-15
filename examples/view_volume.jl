using PlanetGenesis, Base64
include("interior_context.jl")
include("melt_context.jl")
function viewer(dir)
    model, spin = interior_context(dir)
    laws = isfile(joinpath(dir, "melting.toml")) ? melt_context(dir) : nothing
    c = load_config(joinpath(dir, "configuration.toml"))
    files = snapshot_files(joinpath(dir, "snapshots"))
    n = c.resolution
    data = UInt8[]
    steps = Int[]
    # Temperature scale: the initial maximum, or the hottest snapshot if higher.
    tmax = max(
        c.initial_temperature + c.initial_noise,
        maximum(maximum(load_snapshot(f).temperature) for f in files),
    )
    for file in files
        s = load_snapshot(file)
        push!(steps, s.iteration)
        liquid = if isnothing(laws)
            liquid_fraction.(s.temperature, Ref(c))
        else
            f = background(s, c, model, spin)
            phase_fields(s, c, isnothing(spin) ? f.pressure : f.fields.pressure, laws).bulk
        end
        for field in (s.temperature ./ tmax, s.metal, liquid)
            append!(data, vec(ifelse.(s.mask, round.(UInt8, 254 .* clamp.(field, 0, 1)), 0xff)))
        end
    end
    template = read(joinpath(@__DIR__, "volume.html"), String)
    mode = isdir(joinpath(dir, "reference")) ? "Referência condutiva" : "Modelo direto"
    isfile(joinpath(dir, "radiogenic.toml")) && (mode = "Calor radioativo")
    isnothing(laws) || (mode = "Fusão por material")
    template = replace(template, "Interior planetário" => "Interior planetário · " * mode)
    write(
        joinpath(dir, "planeta.html"),
        replace(
            template,
            "@DATA@" => base64encode(data),
            "@N@" => string(n),
            "@STEPS@" => string(steps),
            "@MAX@" => string(tmax),
        ),
    )
end
viewer(only(ARGS))
