using PlanetGenesis, Base64
include("interior_context.jl")
include("melt_context.jl")
function compare(control, dir)
    for file in ("configuration", "rotation", "radiogenic", "interior", "spin")
        params(path) = TOML.parsefile(joinpath(path, file * ".toml"))
        params(control) == params(dir) || error("parameter mismatch: $file")
    end
    c = load_config(joinpath(dir, "configuration.toml"))
    model, spin = interior_context(dir)
    laws = melt_context(dir)
    n = c.resolution
    data = UInt8[]
    stats = Float64[]
    steps = collect(0:(c.snapshot_interval):(c.steps))
    for i in steps
        file = "state_" * lpad(i, 8, '0') * ".jls"
        s = load_snapshot(joinpath(dir, "snapshots", file))
        a = load_snapshot(joinpath(control, "snapshots", file))
        @assert a.iteration == s.iteration == i
        p = rotating_interior(s, c, model, spin).fields.pressure
        f = phase_fields(s, c, p, laws)
        old = liquid_fraction.(a.temperature, Ref(c))
        m = sum(s.metal)
        append!(
            stats,
            (
                sum(old[a.mask]) / count(a.mask),
                sum(f.bulk) / count(s.mask),
                sum(f.metal .* s.metal) / m,
                sum(f.silicate .* (1 .- s.metal)) / (count(s.mask) - m),
            ),
        )
        for field in (old, f.bulk, f.metal, f.silicate)
            for k in (n ÷ 2 + 1,)
                slice = field[:, :, k]
                present = copy(s.mask[:, :, k])
                field === f.metal && (present .&= s.metal[:, :, k] .> 1e-8)
                field === f.silicate && (present .&= s.metal[:, :, k] .< 1 - 1e-8)
                append!(
                    data, vec(ifelse.(present, round.(UInt8, 254 .* clamp.(slice, 0, 1)), 0xff))
                )
            end
        end
    end
    template = read(joinpath(@__DIR__, "melting.html"), String)
    write(
        joinpath(dir, "fusao.html"),
        replace(
            template,
            "@N@" => string(n),
            "@STEPS@" => string(steps),
            "@DATA@" => base64encode(data),
            "@STATS@" => string(stats),
        ),
    )
    println(stats[(end - 3):end])
end
compare(ARGS...)
