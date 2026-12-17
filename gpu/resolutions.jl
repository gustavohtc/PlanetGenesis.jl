# Short comparison between grid resolutions (issue #1, F1): the same planet
# (physical parameters and seed) on several grids, with outputs at exactly the
# same ages. Each case writes one row per age to `comparison.csv` and an
# elevation map with a common colour scale. The three switches of the changes
# made after 6a66ddc are variants; "control" keeps 6a66ddc.
#
# Usage: ./gpu/julia gpu/resolutions.jl OUTPUT [resolutions] [seeds] [variants]
#        ./gpu/julia gpu/resolutions.jl --summary OUTPUT  (summary.csv again)
#   e.g. ./gpu/julia gpu/resolutions.jl out 24,32 42,7,1234 control,convection
using PlanetGenesis, TOML, Metal, KernelAbstractions
include("earth.jl") # earth_metrics

const COMPARISON_AGES = [1e3, 1e5, 1e6, 1e7, 1e8] # yr

# Physical changes made after 6a66ddc, one at a time and all together.
const VARIANTS = Dict(
    "control" => (;),
    "convection" => (; eddy_where_resolved=false), # no eddies where flow is resolved
    "collapse" => (; collapse_method=:sweep), # one-pass collapse
    "denudation" => (; denudation_time=1e9), # rivers wear the land down
    "all" => (; eddy_where_resolved=false, collapse_method=:sweep, denudation_time=1e9),
)

function variant_planet(name)
    v = VARIANTS[name]
    surface = Surface(; (k => v[k] for k in keys(v) if k in fieldnames(Surface))...)
    PhysicalPlanet(; surface, (k => v[k] for k in keys(v) if k in fieldnames(PhysicalPlanet))...)
end

const COLUMNS = [
    "resolution",
    "seed",
    "variant",
    "eddy_where_resolved",
    "collapse_method",
    "denudation_time",
    "age",
    "years",
    "steps",
    "dt",
    "candidate_dt",
    "truncated",
    "limiter",
    "steps_temperature",
    "steps_metal",
    "steps_flow",
    "steps_growth",
    "steps_dt_max",
    "steps_dt_min",
    "steps_truncated",
    "interval_steps",
    "mean_dt",
    "heat_flow_TW",
    "heat_flow_mean_TW",
    "mean_T",
    "cmb_T",
    "mantle_melt",
    "liquid_core",
    "magma_ocean_depth",
    "crust_mean_km",
    "crust_max_km",
    "crust_volume_km3",
    "collapse_stranded_km3",
    "land_fraction",
    "highest_km",
    "deepest_km",
    "ocean_km",
    "H2O_bar",
    "CO2_bar",
    "regassed_ocean_km",
    "escaped_ocean_km",
    "wall_seconds",
    "seconds_per_Ma",
    "interval_seconds_per_Ma",
    "device_peak_MB",
    "host_peak_MB",
]

# Elevation above sea level as a picture: −8 km deep blue to +8 km, the same
# scale for every case so maps can be compared side by side.
function elevation_png(path, z; scale=3)
    H, W = size(z)
    rgb = zeros(UInt8, H * scale, W * scale, 3)
    for j in 1:H, k in 1:W
        v = z[H + 1 - j, k] / 1e3 # north up, km
        c = if v < 0
            t = clamp(-v / 8, 0, 1)
            (20(1 - t) + 10t, 90(1 - t) + 20t, 200(1 - t) + 80t)
        else
            t = clamp(v / 8, 0, 1)
            (60 + 160t, 140 - 20t, 60 + 100t)
        end
        for (i, x) in enumerate(c)
            rgb[((j - 1) * scale + 1):(j * scale), ((k - 1) * scale + 1):(k * scale), i] .= round(
                UInt8, x
            )
        end
    end
    bmp = replace(path, r"\.png$" => ".bmp")
    row = cld(3W * scale, 4) * 4
    h, w = size(rgb, 1), size(rgb, 2)
    open(bmp, "w") do io
        write(io, UInt8['B', 'M'], UInt32(54 + row * h), UInt32(0), UInt32(54), UInt32(40))
        write(io, Int32(w), Int32(h), UInt16(1), UInt16(24), UInt32(0), UInt32(row * h))
        write(io, Int32(2835), Int32(2835), UInt32(0), UInt32(0))
        for y in h:-1:1
            for x in 1:w
                write(io, rgb[y, x, 3], rgb[y, x, 2], rgb[y, x, 1])
            end
            write(io, zeros(UInt8, row - 3w))
        end
    end
    # macOS converts to PNG; elsewhere the BMP stays.
    if Sys.isapple()
        run(`sips -s format png $bmp --out $path`, devnull, devnull)
        rm(bmp)
    end
end

"""
Run one planet (resolution, seed, variant) and return a row per age.
Outputs land exactly on `ages`: the last step before each is shortened.
"""
function compare_case(
    resolution, seed, variant; ages=COMPARISON_AGES, backend=MetalBackend(), maps=nothing
)
    p = variant_planet(variant)
    c = physical_config(p, resolution; seed)
    run = device_run(backend, physical_state(p, c), c; physical=p, dt=1.0)
    dev = backend isa MetalBackend ? Metal.device() : nothing
    device_peak = isnothing(dev) ? 0 : dev.currentAllocatedSize
    started = time_ns()
    steps = 0
    dt = 0.0
    flow = 0.0
    limiter = ""
    truncated = false
    LIMITERS = (:temperature, :metal, :flow, :growth, :dt_max, :dt_min, :truncated)
    rows = NamedTuple[]
    previous = (0.0, 0.0) # age and wall time of the last output
    for age in ages
        # What bounded each step of this interval: the process that set the
        # next step, or the cut that landed it on the requested age.
        counts = Dict(k => 0 for k in LIMITERS)
        energy = 0.0 # TW·yr: heat flow weighted by step over the interval
        start = run.time
        while run.time < age * (1 - 1e-9)
            r = device_step!(run; limit=age - run.time)
            steps += 1
            dt, flow, truncated = r.dt, r.heat_flow, r.truncated
            energy += flow * dt
            truncated || (limiter = string(r.limiter))
            counts[truncated ? :truncated : r.limiter] += 1
            isnothing(dev) || (device_peak = max(device_peak, dev.currentAllocatedSize))
        end
        wall = (time_ns() - started) / 1e9
        f = device_fetch(run)
        v = f.volatiles
        sf = f.surface
        d = earth_metrics(p, c, f.state)
        area = map_areas(size(v.crust)..., p.radius)
        relief = sf.elevation .- sf.sea_level
        bar = surface_pressure.(Ref(p), v.atmosphere) ./ 1e5
        layer(kg) = kg / 1000 / sum(area) / 1e3 # km of global water layer
        push!(
            rows,
            (;
                resolution,
                seed,
                variant,
                eddy_where_resolved=p.eddy_where_resolved,
                collapse_method=p.surface.collapse_method,
                denudation_time=p.surface.denudation_time,
                age,
                years=f.time,
                steps,
                dt, # the last step, cut short if `truncated`
                candidate_dt=run.dt, # adaptive step the run goes on with
                truncated,
                limiter, # of the last step that was not cut short
                steps_temperature=counts[:temperature],
                steps_metal=counts[:metal],
                steps_flow=counts[:flow],
                steps_growth=counts[:growth],
                steps_dt_max=counts[:dt_max],
                steps_dt_min=counts[:dt_min],
                steps_truncated=counts[:truncated],
                interval_steps=sum(values(counts)),
                mean_dt=(f.time - start) / sum(values(counts)), # effective step over the interval
                heat_flow_TW=flow / 1e12, # of the last step
                heat_flow_mean_TW=energy / (f.time - start) / 1e12, # dt-weighted over the interval
                mean_T=d.mean_temperature,
                cmb_T=d.cmb_temperature,
                mantle_melt=d.mantle_melt,
                liquid_core=d.liquid_core,
                magma_ocean_depth=v.ocean_depth,
                crust_mean_km=sum(v.crust .* area) / sum(area) / 1e3,
                crust_max_km=maximum(v.crust) / 1e3,
                crust_volume_km3=sum(v.crust .* area) / 1e9,
                collapse_stranded_km3=sf.stranded / 1e9,
                land_fraction=sf.land,
                highest_km=maximum(relief) / 1e3,
                deepest_km=minimum(relief) / 1e3,
                ocean_km=layer(v.ocean),
                H2O_bar=bar[findfirst(==("H2O"), v.names)],
                CO2_bar=bar[findfirst(==("CO2"), v.names)],
                regassed_ocean_km=layer(v.regassed),
                escaped_ocean_km=layer(v.escaped),
                wall_seconds=wall,
                seconds_per_Ma=wall / (f.time / 1e6), # includes compilation
                interval_seconds_per_Ma=(wall - previous[2]) / ((f.time - previous[1]) / 1e6),
                device_peak_MB=device_peak / 2^20,
                host_peak_MB=Sys.maxrss() / 2^20,
            ),
        )
        previous = (f.time, wall)
        isnothing(maps) || elevation_png(
            joinpath(maps, "elevation_$(resolution)_$(seed)_$(variant)_$(age).png"), relief
        )
    end
    rows
end

function run_comparison(
    dir;
    resolutions=[24, 32],
    seeds=[42, 7, 1234],
    variants=["control"],
    ages=COMPARISON_AGES,
    backend=MetalBackend(),
)
    ispath(dir) && error("choose a new directory")
    mkpath(joinpath(dir, "maps"))
    open(joinpath(dir, "parameters.toml"), "w") do io
        info = Dict(
            "ages" => ages,
            "resolutions" => resolutions,
            "seeds" => seeds,
            "variants" => Dict(
                name => Dict(string(k) => string(x) for (k, x) in pairs(VARIANTS[name])) for
                name in variants
            ),
            "commit" => readchomp(`git -C $(@__DIR__) rev-parse --short HEAD`),
            "dirty" => !isempty(readchomp(`git -C $(@__DIR__) status --porcelain`)),
            "julia" => string(VERSION),
            "hardware" => Sys.cpu_info()[1].model,
            "device" => backend isa MetalBackend ? String(Metal.device().name) : string(backend),
        )
        TOML.print(io, info)
    end
    open(joinpath(dir, "comparison.csv"), "w") do io
        println(io, join(COLUMNS, ','))
        for n in resolutions, seed in seeds, variant in variants
            rows = compare_case(n, seed, variant; ages, backend, maps=joinpath(dir, "maps"))
            for row in rows
                println(io, join((getfield(row, Symbol(k)) for k in COLUMNS), ','))
            end
            flush(io)
            last = rows[end]
            println(
                n,
                "³ semente ",
                seed,
                " ",
                variant,
                ": crosta ",
                round(last.crust_mean_km; sigdigits=3),
                " km, terra ",
                round(last.land_fraction; sigdigits=3),
                ", oceano ",
                round(last.ocean_km; sigdigits=3),
                " km, ",
                round(last.wall_seconds; digits=1),
                " s",
            )
            flush(stdout)
        end
    end
    summarize_comparison(dir)
end

const SUMMARY_METRICS = [
    "heat_flow_TW",
    "heat_flow_mean_TW",
    "mean_dt",
    "mantle_melt",
    "liquid_core",
    "crust_mean_km",
    "crust_max_km",
    "land_fraction",
    "ocean_km",
    "H2O_bar",
    "interval_seconds_per_Ma",
]

"""
Per (variant, age, metric): mean and standard deviation over seeds on each
grid, and the change from the coarsest to the finest grid against two
standard errors of that difference. With a few seeds this flag is
exploratory, not a significance test. Writes `summary.csv`.
"""
function summarize_comparison(dir)
    lines = readlines(joinpath(dir, "comparison.csv"))
    header = split(lines[1], ',')
    rows = [Dict(zip(header, split(l, ','))) for l in lines[2:end]]
    num(r, k) = parse(Float64, r[k])
    grids = sort(unique(parse.(Int, getindex.(rows, "resolution"))))
    open(joinpath(dir, "summary.csv"), "w") do io
        cols = ["variant", "age", "metric"]
        for n in grids
            append!(cols, ["mean_$n", "sd_$n", "seeds_$n"])
        end
        append!(cols, ["change", "two_se", "beyond_two_se"])
        println(io, join(cols, ','))
        for variant in unique(getindex.(rows, "variant")),
            age in unique(getindex.(rows, "age")),
            metric in SUMMARY_METRICS

            stats = map(grids) do n
                x = [
                    num(r, metric) for r in rows if
                    r["variant"] == variant && r["age"] == age && r["resolution"] == string(n)
                ]
                m = isempty(x) ? NaN : sum(x) / length(x)
                sd = length(x) < 2 ? NaN : sqrt(sum(abs2, x .- m) / (length(x) - 1))
                (m, sd, length(x))
            end
            a, b = stats[1], stats[end]
            change = b[1] - a[1]
            two_se = 2sqrt(a[2]^2 / a[3] + b[2]^2 / b[3])
            fields = Any[variant, age, metric]
            for s in stats
                append!(fields, s)
            end
            append!(fields, [change, two_se, abs(change) > two_se])
            println(io, join(fields, ','))
        end
    end
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    list(s) = String.(split(s, ','))
    if ARGS[1] == "--summary" # summarize an existing comparison
        summarize_comparison(ARGS[2])
        exit()
    end
    dir = ARGS[1]
    resolutions = length(ARGS) >= 2 ? parse.(Int, list(ARGS[2])) : [24, 32]
    seeds = length(ARGS) >= 3 ? parse.(Int, list(ARGS[3])) : [42, 7, 1234]
    variants = length(ARGS) >= 4 ? list(ARGS[4]) : ["control"]
    run_comparison(dir; resolutions, seeds, variants)
end
