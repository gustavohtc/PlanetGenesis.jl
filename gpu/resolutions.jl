# Short comparison between grid resolutions (issue #1, F1): the same planet
# (physical parameters and seed) on several grids, with outputs at exactly the
# same ages. Each case writes one row per age to `comparison.csv` and an
# elevation map with a common colour scale. The three switches of the changes
# made after 6a66ddc are variants; "control" keeps 6a66ddc.
#
# Usage: ./gpu/julia gpu/resolutions.jl OUTPUT [resolutions] [seeds] [variants]
#        ./gpu/julia gpu/resolutions.jl --summary OUTPUT  (summary.csv again)
#   e.g. ./gpu/julia gpu/resolutions.jl out 24,32 42,7,1234 control,convection
# Long campaign, one process per case (memory per case; resumable: finished
# cases in OUTPUT/cases are skipped):
#        ./gpu/julia gpu/resolutions.jl --campaign OUTPUT 32,48,64 42,7,1234 control,convection long
using PlanetGenesis, TOML, Metal, KernelAbstractions
include("earth.jl") # earth_metrics

const COMPARISON_AGES = [1e3, 1e5, 1e6, 1e7, 1e8] # yr
const LONG_AGES = [1e3, 1e5, 1e6, 1e7, 1e8, 3e8, 1e9, 2e9, 3e9, 4.5e9]
const AGE_SETS = Dict("short" => COMPARISON_AGES, "long" => LONG_AGES)

# Time-step controls of device_run, set by a variant beside the planet's.
const STEP_KEYS = (:dt_min, :dt_max, :target_temperature, :target_metal)

# Physical changes made after 6a66ddc, one at a time and all together.
const VARIANTS = Dict(
    "control" => (;),
    "convection" => (; eddy_where_resolved=false), # no eddies where flow is resolved
    "collapse" => (; collapse_method=:sweep), # one-pass collapse
    "denudation" => (; denudation_time=1e9), # rivers wear the land down
    "all" => (; eddy_where_resolved=false, collapse_method=:sweep, denudation_time=1e9),
    "convection_denudation" => (; eddy_where_resolved=false, denudation_time=1e9),
    # F2 (#2): no eddy flux across core–mantle faces (conduction only there).
    "core_barrier" => (; eddy_across_core=false),
    # The control with half the maximum step and half the adaptive targets
    # (dt_max alone never binds: the step follows the targets).
    "short_step" => (; dt_max=5e6, target_temperature=0.01, target_metal=0.025),
)

variant_steps(name) = (; (k => v for (k, v) in pairs(VARIANTS[name]) if k in STEP_KEYS)...)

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
    "dt_max",
    "target_temperature",
    "target_metal",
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
    run = device_run(
        backend, physical_state(p, c), c; physical=p, dt=1.0, variant_steps(variant)...
    )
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
                dt_max=run.dt_max,
                target_temperature=run.target_T,
                target_metal=run.target_M,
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
        pairs_ = [(grids[i], grids[i + 1]) for i in 1:(length(grids) - 1)]
        for (g, h) in pairs_
            append!(
                cols, ["paired_change_$(g)_$h", "paired_two_se_$(g)_$h", "paired_seeds_$(g)_$h"]
            )
        end
        length(pairs_) >= 2 && append!(cols, ["change_shrinks", "same_direction", "converging"])
        isempty(pairs_) ||
            append!(cols, ["last_relative", "last_within_target", "last_within_two_se"])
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
            # Same seed on two grids: the same planet (the accretion field is a
            # sum of continuous waves), so differences are paired by seed.
            value(n, seed) = [
                num(r, metric) for r in rows if r["variant"] == variant &&
                r["age"] == age &&
                r["resolution"] == string(n) &&
                r["seed"] == seed
            ]
            seeds = unique(getindex.(rows, "seed"))
            paired = map(pairs_) do (g, h)
                d = Float64[]
                for seed in seeds
                    x, y = value(g, seed), value(h, seed)
                    length(x) == length(y) == 1 && push!(d, y[1] - x[1])
                end
                m = isempty(d) ? NaN : sum(d) / length(d)
                se = length(d) < 2 ? NaN : sqrt(sum(abs2, d .- m) / (length(d) - 1) / length(d))
                append!(fields, [m, 2se, length(d)])
                (m, 2se)
            end
            # A shrinking change alone is not convergence: an anomalous middle
            # grid makes both neighbouring changes large and of opposite sign.
            # Converging asks for the same direction and a smaller change.
            if length(paired) >= 2
                last, previous = paired[end][1], paired[end - 1][1]
                shrinks = abs(last) < abs(previous)
                same = sign(last) == sign(previous) && last != 0
                append!(fields, [shrinks, same, shrinks && same])
            end
            if !isempty(paired)
                # The last refinement against the finest mean: within the 5%
                # target, and within two standard errors of the seed spread.
                last, two = paired[end]
                finest = stats[end][1]
                relative = abs(finest) > 1e-12 ? last / abs(finest) : NaN
                append!(
                    fields,
                    Any[relative, isfinite(relative) && abs(relative) <= 0.05, abs(last) <= two],
                )
            end
            println(io, join(fields, ','))
        end
    end
end

case_name(n, seed, variant) = "$(n)_$(seed)_$(variant)"

function write_rows(path, rows)
    open(path, "w") do io
        println(io, join(COLUMNS, ','))
        for row in rows
            println(io, join((getfield(row, Symbol(k)) for k in COLUMNS), ','))
        end
    end
end

"""
Effect of the time step: `short_step` against `control`, paired by grid and
seed at each age. Writes `step_effect.csv` with the absolute and relative
differences, whether |relative| exceeds `target` (5%), and whether the
interval had steps held at the 1-year floor `dt_min` (there the shorter step
could not be fully applied).
"""
function step_effect(dir; target=0.05)
    lines = readlines(joinpath(dir, "comparison.csv"))
    header = split(lines[1], ',')
    rows = [Dict(zip(header, split(l, ','))) for l in lines[2:end]]
    key(r) = (r["resolution"], r["seed"], r["age"])
    control = Dict(key(r) => r for r in rows if r["variant"] == "control")
    short = filter(r -> r["variant"] == "short_step" && haskey(control, key(r)), rows)
    isempty(short) && return nothing
    metrics = filter(m -> !(m in ("interval_seconds_per_Ma", "mean_dt")), SUMMARY_METRICS)
    open(joinpath(dir, "step_effect.csv"), "w") do io
        println(
            io,
            "resolution,seed,age,metric,control,short_step,difference,relative,exceeds_target,floor_steps_control,floor_steps_short,floor_affected",
        )
        for r in short, metric in metrics
            c = control[key(r)]
            x, y = parse(Float64, c[metric]), parse(Float64, r[metric])
            relative = abs(x) > 1e-12 ? (y - x) / abs(x) : NaN
            floors = (parse(Int, c["steps_dt_min"]), parse(Int, r["steps_dt_min"]))
            fields = (
                key(r)...,
                metric,
                x,
                y,
                y - x,
                relative,
                isfinite(relative) && abs(relative) > target,
                floors...,
                any(>(0), floors),
            )
            println(io, join(fields, ','))
        end
    end
end

"""
Sizes of the three effects per age and metric, relative to the control mean
on the coarsest grid that has `short_step`: the spread between seeds (sd),
the time step (mean |short_step − control| over seeds) and each grid
refinement (mean |paired change|). Writes `effect_sizes.csv`.
"""
function effect_sizes(dir)
    lines = readlines(joinpath(dir, "comparison.csv"))
    header = split(lines[1], ',')
    rows = [Dict(zip(header, split(l, ','))) for l in lines[2:end]]
    num(r, k) = parse(Float64, r[k])
    stepped = filter(r -> r["variant"] == "short_step", rows)
    isempty(stepped) && return nothing
    base = minimum(parse(Int, r["resolution"]) for r in stepped)
    grids = sort(unique(parse.(Int, getindex.(rows, "resolution"))))
    metrics = filter(m -> !(m in ("interval_seconds_per_Ma", "mean_dt")), SUMMARY_METRICS)
    pick(variant, n, age) = Dict(
        r["seed"] => r for
        r in rows if r["variant"] == variant && r["resolution"] == string(n) && r["age"] == age
    )
    open(joinpath(dir, "effect_sizes.csv"), "w") do io
        cols = ["age", "metric", "control_mean_$base", "seed_sd_rel", "step_rel"]
        for i in 1:(length(grids) - 1)
            push!(cols, "grid_rel_$(grids[i])_$(grids[i + 1])")
        end
        println(io, join(cols, ','))
        for age in unique(getindex.(rows, "age")), metric in metrics
            control = pick("control", base, age)
            short = pick("short_step", base, age)
            isempty(control) && continue
            x = [num(r, metric) for r in values(control)]
            m = sum(x) / length(x)
            scale = abs(m) > 1e-12 ? abs(m) : NaN
            sd = length(x) < 2 ? NaN : sqrt(sum(abs2, x .- m) / (length(x) - 1))
            d = [
                abs(num(short[k], metric) - num(c, metric)) for
                (k, c) in control if haskey(short, k)
            ]
            step = isempty(d) ? NaN : sum(d) / length(d)
            fields = Any[age, metric, m, sd / scale, step / scale]
            for i in 1:(length(grids) - 1)
                a, b = pick("control", grids[i], age), pick("control", grids[i + 1], age)
                g = [abs(num(b[k], metric) - num(r, metric)) for (k, r) in a if haskey(b, k)]
                push!(fields, isempty(g) ? NaN : sum(g) / length(g) / scale)
            end
            println(io, join(fields, ','))
        end
    end
end

"Merge the finished cases into `comparison.csv` and summarize them."
function merge_campaign(dir)
    files = sort(filter(endswith(".csv"), readdir(joinpath(dir, "cases"); join=true)))
    open(joinpath(dir, "comparison.csv"), "w") do io
        println(io, join(COLUMNS, ','))
        for f in files
            foreach(l -> println(io, l), readlines(f)[2:end])
        end
    end
    isempty(files) || (summarize_comparison(dir); step_effect(dir); effect_sizes(dir))
end

# Where and with what a case ran: the code, the machine and the switches.
function environment()
    git(args...) = readchomp(`git -C $(@__DIR__) $args`)
    Dict(
        "commit" => git("rev-parse", "--short", "HEAD"),
        "dirty" => !isempty(git("status", "--porcelain")),
        "julia" => string(VERSION),
        "hardware" => Sys.cpu_info()[1].model,
        "device" => String(Metal.device().name),
    )
end

"The switches of a variant as recorded in TOML (values as strings)."
variant_record(name) = Dict(string(k) => string(x) for (k, x) in pairs(VARIANTS[name]))

"""
The configuration a case must share with the campaign to be reused: grid,
seed, variant switches and output ages.
"""
case_config(n, seed, variant, ages) = Dict(
    "resolution" => n,
    "seed" => seed,
    "variant" => variant,
    "switches" => variant_record(variant),
    "ages" => Float64.(ages),
)

"""
Write a finished case: rows to `cases/NAME.csv` and its provenance (the
configuration, the environment and the wall time) to `cases/NAME.toml`.
The CSV appears last, so a case counts as done only when both exist.
"""
function write_case(dir, n, seed, variant, ages, rows; wall=NaN)
    name = case_name(n, seed, variant)
    record = merge(
        case_config(n, seed, variant, ages),
        environment(),
        Dict("wall_seconds" => wall, "finished" => string(Base.Libc.strftime(time()))),
    )
    open(io -> TOML.print(io, record), joinpath(dir, "cases", name * ".toml"), "w")
    write_rows(joinpath(dir, "cases", name * ".part"), rows)
    mv(joinpath(dir, "cases", name * ".part"), joinpath(dir, "cases", name * ".csv"); force=true)
end

"One case in this process (`--case`): run it and write it with its record."
function campaign_case(dir, n, seed, variant)
    info = TOML.parsefile(joinpath(dir, "parameters.toml"))
    ages = Float64.(info["ages"])
    started = time()
    rows = compare_case(n, seed, variant; ages, maps=joinpath(dir, "maps"))
    write_case(dir, n, seed, variant, ages, rows; wall=time() - started)
end

"Run one case in a new Julia process; true when it finished."
function spawn_case(dir, n, seed, variant)
    cmd = `$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) $(@__FILE__) --case $dir $n $seed $variant`
    success(pipeline(cmd; stdout=stdout, stderr=stderr))
end

"""
Whether a finished case can be reused by this campaign. A case with a
record must match grid, seed, switches and ages; a case without one (runs
before records existed) is reused and reported as legacy.
"""
function check_case(dir, n, seed, variant, ages)
    name = case_name(n, seed, variant)
    path = joinpath(dir, "cases", name * ".toml")
    isfile(path) || return :legacy
    record = TOML.parsefile(path)
    want = case_config(n, seed, variant, ages)
    for (k, v) in want
        got = get(record, k, nothing)
        k == "ages" && (got = isnothing(got) ? got : Float64.(got))
        got == v || error("$name foi rodado com outra configuração ($k: $got ≠ $v)")
    end
    :recorded
end

"""
Long comparison: every case in its own Julia process (so the peak memory is
per case), coarse grids first. Each call is a batch, appended to
`parameters.toml` with its grids, seeds, variants and environment.

Resuming or extending checks compatibility: the ages must be those the
campaign started with, a variant already recorded must keep its switches,
and a finished case is reused only if its record matches (see
`check_case`). `runner(dir, n, seed, variant)` runs one case (a new process
by default). Failed cases are listed at the end and returned.
"""
function run_campaign(dir, resolutions, seeds, variants, ages; runner=spawn_case)
    mkpath(joinpath(dir, "cases"))
    mkpath(joinpath(dir, "maps"))
    params = joinpath(dir, "parameters.toml")
    info = if isfile(params)
        TOML.parsefile(params)
    else
        Dict{String,Any}("ages" => Float64.(ages), "variants" => Dict{String,Any}())
    end
    Float64.(info["ages"]) == Float64.(ages) || error("$dir foi iniciado com outras idades")
    known = get!(info, "variants", Dict{String,Any}())
    for v in variants
        if haskey(known, v)
            known[v] == variant_record(v) || error(
                "a variante $v mudou desde o início da campanha: $(known[v]) ≠ $(variant_record(v))",
            )
        else
            known[v] = variant_record(v)
        end
    end
    batches = get!(info, "batches", Any[])
    push!(
        batches,
        merge(
            environment(),
            Dict(
                "resolutions" => resolutions,
                "seeds" => seeds,
                "variants" => variants,
                "started" => string(Base.Libc.strftime(time())),
            ),
        ),
    )
    open(io -> TOML.print(io, info), params, "w")
    failed = String[]
    legacy = String[]
    for n in resolutions, variant in variants, seed in seeds
        name = case_name(n, seed, variant)
        if isfile(joinpath(dir, "cases", name * ".csv"))
            check_case(dir, n, seed, variant, ages) === :legacy && push!(legacy, name)
            continue
        end
        started = time()
        ok = runner(dir, n, seed, variant)
        ok && !isfile(joinpath(dir, "cases", name * ".csv")) && (ok = false)
        ok || push!(failed, name)
        println(
            name, ok ? " concluído em " : " FALHOU após ", round(time() - started; digits=1), " s"
        )
        flush(stdout)
        merge_campaign(dir)
    end
    isempty(legacy) ||
        println("reaproveitados sem registro (lote anterior aos registros): ", join(legacy, ", "))
    if isempty(failed)
        println("campanha concluída sem falhas")
    else
        println("FALHARAM ", length(failed), " casos: ", join(failed, ", "))
    end
    flush(stdout)
    failed
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    list(s) = String.(split(s, ','))
    if ARGS[1] == "--summary" # summarize an existing comparison
        summarize_comparison(ARGS[2])
        exit()
    elseif ARGS[1] == "--case"
        campaign_case(ARGS[2], parse(Int, ARGS[3]), parse(Int, ARGS[4]), ARGS[5])
        exit()
    elseif ARGS[1] == "--merge"
        merge_campaign(ARGS[2])
        exit()
    elseif ARGS[1] == "--campaign"
        failed = run_campaign(
            ARGS[2],
            parse.(Int, list(ARGS[3])),
            parse.(Int, list(ARGS[4])),
            list(ARGS[5]),
            AGE_SETS[length(ARGS) >= 6 ? ARGS[6] : "long"],
        )
        exit(isempty(failed) ? 0 : 1)
    end
    dir = ARGS[1]
    resolutions = length(ARGS) >= 2 ? parse.(Int, list(ARGS[2])) : [24, 32]
    seeds = length(ARGS) >= 3 ? parse.(Int, list(ARGS[3])) : [42, 7, 1234]
    variants = length(ARGS) >= 4 ? list(ARGS[4]) : ["control"]
    run_comparison(dir; resolutions, seeds, variants)
end
