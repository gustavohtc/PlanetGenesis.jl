using PlanetGenesis, TOML, Base64
include("../examples/melt_context.jl")
include("../examples/interior_context.jl")

function dashboard(cpu, hybrid)
    for name in ("configuration", "interior", "spin", "melting", "radiogenic", "rotation")
        params(dir) = TOML.parsefile(joinpath(dir, name * ".toml"))
        params(cpu) == params(hybrid) || error("different parameter set: $name")
    end
    c = load_config(joinpath(cpu, "configuration.toml"))
    model, spin = interior_context(cpu)
    laws = melt_context(cpu)
    n = c.resolution
    k = n ÷ 2 + 1
    data = UInt8[]
    errors = Float64[]
    steps = unique([collect(0:(c.snapshot_interval):(c.steps)); c.steps])
    function fields(dir, i)
        s = load_snapshot(joinpath(dir, "snapshots", "state_" * lpad(i, 8, '0') * ".jls"))
        @assert s.iteration == i && size(s.mask) == (n, n, n)
        p = rotating_interior(s, c, model, spin).fields.pressure
        f = phase_fields(s, c, p, laws)
        (s.temperature, s.metal, f.bulk), s.mask
    end
    for i in steps
        a, mask = fields(cpu, i)
        b, other = fields(hybrid, i)
        @assert mask == other
        for j in 1:3
            err = abs.(a[j] .- b[j])
            push!(errors, maximum(err))
            upper = j == 1 ? 1.04 : 1.0
            for (field, scale) in ((a[j], upper), (b[j], upper), (err, 1e-10))
                values = clamp.(field[:, :, k] ./ scale, 0, 1)
                append!(data, vec(ifelse.(mask[:, :, k], round.(UInt8, 254 .* values), 0xff)))
            end
        end
    end
    @assert maximum(errors) < 1e-7
    seconds(dir) = TOML.parsefile(joinpath(dir, "timing.toml"))["seconds"]
    html = read(joinpath(@__DIR__, "dashboard.html"), String)
    write(
        joinpath(hybrid, "comparacao.html"),
        replace(
            html,
            "@N@" => string(n),
            "@DATA@" => base64encode(data),
            "@STEPS@" => string(steps),
            "@ERRORS@" => string(errors),
            "@CPU@" => string(seconds(cpu)),
            "@METAL@" => string(seconds(hybrid)),
        ),
    )
    println("Peak absolute errors: ", [maximum(errors[j:3:end]) for j in 1:3])
end
dashboard(ARGS...)
