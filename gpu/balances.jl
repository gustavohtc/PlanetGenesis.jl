# F2 (issue #2): budgets per operation of a resolution-campaign case. The run
# follows the long campaign (same variant, seed, initial step and output-age
# cuts) unhooked until `start`, then with the ledger until `until`.
# Usage: ./gpu/julia gpu/balances.jl DIR resolution seed variant start until
using PlanetGenesis, Metal, KernelAbstractions, TOML
isdefined(Main, :variant_planet) || include("resolutions.jl")

# Step to `target`, cutting at the campaign's output ages as the campaign does.
function advance!(run, target, ages; record=nothing)
    while run.time < target * (1 - 1e-9)
        age = first(a for a in ages if a > run.time * (1 + 1e-12))
        r = device_step!(run; limit=age - run.time, hottest=false)
        isnothing(record) || record(r)
    end
end

function write_table(path, rows)
    isempty(rows) && return nothing
    open(path, "w") do io
        println(io, join(keys(rows[1]), ","))
        for r in rows
            println(io, join((x isa AbstractString ? x : string(x) for x in values(r)), ","))
        end
    end
end

function balance_case(
    dir, n, seed, variant; start=0.0, until=1e8, ages=LONG_AGES, backend=MetalBackend()
)
    stops = [0.0; ages]
    start in stops && until in ages && start < until ||
        throw(ArgumentError("start and until must be campaign ages (or 0 for start)"))
    mkpath(dir)
    name = "$(n)_$(seed)_$(variant)_$(round(Int, start))_$(round(Int, until))"
    p = variant_planet(variant)
    c = physical_config(p, n; seed)
    run = device_run(
        backend, physical_state(p, c), c; physical=p, dt=1.0, variant_steps(variant)...
    )
    t0 = time_ns()
    advance!(run, start, ages)
    warm = (time_ns() - t0) / 1e9
    L = device_balance!(run)
    results = NamedTuple[]
    t1 = time_ns()
    advance!(
        run,
        until,
        ages;
        record=r -> push!(
            results,
            (; heat_flow_TW=r.heat_flow / 1e12, limiter=string(r.limiter), truncated=r.truncated),
        ),
    )
    wall = (time_ns() - t1) / 1e9
    steps = [merge((; step=i), s, results[i]) for (i, s) in enumerate(L.steps)]
    write_table(joinpath(dir, "$(name)_steps.csv"), steps)
    write_table(joinpath(dir, "$(name)_operations.csv"), balance_table(L))
    area_rows = [
        (;
            operation=string(k),
            exceed=get(L.exceed, k, 0),
            peak_km=get(L.scratch[:peak], k, 0.0) / 1000,
            subducted_m3=-get(get(L.explained, k, Dict()), :crust_subducted, 0.0),
            delaminated_m3=-get(get(L.explained, k, Dict()), :crust_delaminated, 0.0),
        ) for k in sort!(collect(keys(L.scratch[:peak])); by=string)
    ]
    write_table(joinpath(dir, "$(name)_crust.csv"), area_rows)
    record = Dict(
        "resolution" => n,
        "seed" => seed,
        "variant" => variant,
        "switches" => variant_record(variant),
        "start_years" => start,
        "until_years" => until,
        "ages" => ages,
        "steps" => length(steps),
        "warmup_seconds" => warm,
        "wall_seconds" => wall,
        "environment" => environment(),
    )
    open(io -> TOML.print(io, record), joinpath(dir, "$(name).toml"), "w")
    (; ledger=L, steps, run)
end

# Columns of a CSV written by `write_table`, parsed as numbers where possible.
function read_table(path)
    lines = readlines(path)
    names = Symbol.(split(lines[1], ","))
    cols = [split(l, ",") for l in lines[2:end]]
    Dict(
        n => [something(tryparse(Float64, c[i]), c[i]) for c in cols] for (i, n) in enumerate(names)
    )
end

# Stacked time series (SVG, no plotting package): each panel is a list of
# (label, values, colour) against `time` (years, linear axis); a fourth
# element `:points` draws each finite sample as a dot instead of a line.
# Non-finite values (unmeasured samples) are never drawn.
function timeline_svg(path, time, panels; title="", width=760, panel_height=170, unit="anos")
    left, right, top, gap = 70, 20, 40, 40
    height = top + length(panels) * (panel_height + gap)
    t0, t1 = extrema(time)
    x(t) = left + (t - t0) / (t1 - t0) * (width - left - right)
    fmt(v) =
        if abs(v) >= 1e4 || (abs(v) < 1e-2 && v != 0)
            string(round(v; sigdigits=3))
        else
            string(round(v; digits=3))
        end
    io = IOBuffer()
    println(
        io,
        "<svg xmlns='http://www.w3.org/2000/svg' width='$width' height='$height' font-family='sans-serif' font-size='11'>",
    )
    println(io, "<rect width='100%' height='100%' fill='white'/>")
    println(io, "<text x='$left' y='20' font-size='13'>$title</text>")
    for (k, (ylabel, series)) in enumerate(panels)
        y0 = top + (k - 1) * (panel_height + gap)
        lo = minimum(minimum(filter(isfinite, s[2])) for s in series)
        hi = maximum(maximum(filter(isfinite, s[2])) for s in series)
        hi == lo && (hi = lo + 1)
        y(v) = y0 + panel_height - (v - lo) / (hi - lo) * panel_height
        println(
            io,
            "<rect x='$left' y='$y0' width='$(width - left - right)' height='$panel_height' fill='none' stroke='#999'/>",
        )
        println(
            io,
            "<text x='5' y='$(y0 + 12)'>$(fmt(hi))</text><text x='5' y='$(y0 + panel_height)'>$(fmt(lo))</text>",
        )
        println(io, "<text x='$(left + 5)' y='$(y0 - 5)'>$ylabel</text>")
        for (j, (label, values, colour)) in enumerate(series)
            if length(series[j]) >= 4 && series[j][4] === :points
                for (t, v) in zip(time, values)
                    isfinite(v) || continue
                    println(
                        io,
                        "<circle cx='$(round(x(t); digits=1))' cy='$(round(y(v); digits=1))' r='1.6' fill='$colour'/>",
                    )
                end
                println(
                    io,
                    "<text x='$(width - right - 230)' y='$(y0 + 14 + 13(j - 1))' fill='$colour'>$label</text>",
                )
                continue
            end
            pts = join(
                (
                    "$(round(x(t); digits=1)),$(round(y(v); digits=1))" for
                    (t, v) in zip(time, values) if isfinite(v)
                ),
                " ",
            )
            println(io, "<polyline fill='none' stroke='$colour' stroke-width='1.2' points='$pts'/>")
            println(
                io,
                "<text x='$(width - right - 230)' y='$(y0 + 14 + 13(j - 1))' fill='$colour'>$label</text>",
            )
        end
    end
    yb = height - 8
    println(
        io,
        "<text x='$left' y='$yb'>$(fmt(t0)) $unit</text><text x='$(width - right - 120)' y='$yb'>$(fmt(t1)) $unit</text>",
    )
    println(io, "</svg>")
    write(path, take!(io))
    path
end

# Liquid core, core–mantle and surface flows, the core's eddy diffusivity
# and the cumulative energy
# residual against the cumulative surface loss, from a steps CSV.
function balance_timeline(csv, svg; title=basename(csv), logtime=false)
    d = read_table(csv)
    t = Float64.(d[:time])
    shown = logtime ? log10.(t) : t
    dt = Float64.(d[:dt]) .* PlanetGenesis.SECONDS_PER_YEAR
    lost = cumsum(Float64.(d[:surface_loss_W]) .* dt)
    tw(w) = log10(max(Float64(w) / 1e12, 1.0))
    timeline_svg(
        svg,
        shown,
        [
            ("núcleo", [("fração líquida do núcleo", Float64.(d[:liquid_core]), "#1f77b4")]),
            (
                "fluxos, log10(TW) (abaixo de 1 TW: 0)",
                [
                    ("núcleo → manto (total)", tw.(d[:core_out_W]), "#d62728"),
                    ("núcleo → manto (condução molecular)", tw.(d[:core_conductive_W]), "#ff7f0e"),
                    ("perda na superfície", tw.(d[:surface_loss_W]), "#2ca02c"),
                ],
            ),
            (
                "difusividade turbulenta média no núcleo, log10(m²/s)",
                [("núcleo", log10.(max.(Float64.(d[:core_eddy_m2s]), 1e-12)), "#8c564b")],
            ),
            (
                "resíduo de energia acumulado / perda acumulada",
                [(
                    "resíduo relativo",
                    Float64.(d[:cumulative_residual_J]) ./ max.(lost, 1.0),
                    "#9467bd",
                )],
            ),
        ];
        title,
        unit=logtime ? "log10(anos)" : "anos",
    )
end

if abspath(PROGRAM_FILE) == @__FILE__
    dir, n, seed, variant, start, until = ARGS
    balance_case(
        dir,
        parse(Int, n),
        parse(Int, seed),
        variant;
        start=parse(Float64, start),
        until=parse(Float64, until),
    )
end
