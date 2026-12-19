# F2 (issue #2): the crust above the eclogite limit in 64³. The run follows
# the long campaign (variant, seed, initial step, output-age cuts) unhooked
# until `start`, then with the ledger and the crust log until `until`.
# Usage: ./gpu/julia gpu/crust.jl DIR resolution seed variant start until
using PlanetGenesis, Metal, KernelAbstractions, TOML
isdefined(Main, :balance_case) || include("balances.jl")

function crust_window(
    dir,
    n,
    seed,
    variant;
    start=1e9,
    until=3e9,
    ages=LONG_AGES,
    backend=MetalBackend(),
    replay_every=1,
    safety=100_000,
    stagnation=1000,
    snapshot_ages=range(start, until; length=5)[2:end],
)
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
    C = crust_log!(run; replay_every, safety, stagnation, snapshot_ages)
    results = NamedTuple[]
    t1 = time_ns()
    advance!(
        run,
        until,
        ages;
        record=r -> push!(results, (; heat_flow_TW=r.heat_flow / 1e12, limiter=string(r.limiter))),
    )
    wall = (time_ns() - t1) / 1e9
    steps = [merge((; step=i), s, results[i]) for (i, s) in enumerate(L.steps)]
    write_table(joinpath(dir, "$(name)_steps.csv"), steps)
    write_table(joinpath(dir, "$(name)_operations.csv"), balance_table(L))
    table(rows, cols) = [NamedTuple(k => get(r, k, NaN) for k in cols) for r in rows]
    crust_cols = collect(keys(C.steps[1]))
    write_table(joinpath(dir, "$(name)_crust_steps.csv"), table(C.steps, sort!(crust_cols)))
    op_cols = sort!(unique(vcat((collect(keys(r)) for r in C.operations)...)))
    write_table(joinpath(dir, "$(name)_crust_operations.csv"), table(C.operations, op_cols))
    for (label, snap) in C.maps
        maps = snap.maps
        order = [
            k for k in (:download, :advect, :subduct, :collapse, :erode, :denude) if haskey(maps, k)
        ]
        h1 = first(values(maps))[1]
        rows = [
            NamedTuple([
                :j => j, :k => k, (Symbol(s, "_km") => maps[s][1][j, k] / 1e3 for s in order)...
            ],) for j in axes(h1, 1), k in axes(h1, 2)
        ]
        write_table(joinpath(dir, "$(name)_map_$(label).csv"), vec(rows))
    end
    record = Dict(
        "resolution" => n,
        "seed" => seed,
        "variant" => variant,
        "switches" => variant_record(variant),
        "start_years" => start,
        "until_years" => until,
        "ages" => ages,
        "steps" => length(steps),
        "crust_steps" => length(C.steps),
        "warmup_seconds" => warm,
        "wall_seconds" => wall,
        "crust_log_seconds" => C.scratch[:seconds],
        "replay_every" => replay_every,
        "replay_safety_passes" => safety,
        "replay_stagnation_passes" => stagnation,
        "events" => C.scratch[:events],
        "maps" => Dict(
            k => Dict("step" => v.step, "time" => v.time, "value_m3" => v.value) for
            (k, v) in C.maps
        ),
        "environment" => environment(),
    )
    open(io -> TOML.print(io, record), joinpath(dir, "$(name).toml"), "w")
    (; ledger=L, crust=C, steps, run, name)
end

lgv(x) = log10(max(Float64(x) / 1e9, 1e-6)) # m³ → log10 km³ (floor 1e-6 km³)

"Time series of a window: thickness, excess after collapse and erosion, replay."
# Replay series are drawn only where a replay was run (NaN elsewhere): as dots,
# with the sampling and the safety limit in the panel titles. Runs written
# before these keys were recorded used the crust_log! defaults.
function crust_timeline_svg(dir, name, svg; title)
    d = read_table(joinpath(dir, "$(name)_crust_steps.csv"))
    rec = TOML.parsefile(joinpath(dir, "$(name).toml"))
    every = rec["replay_every"]
    safety = get(rec, "replay_safety_passes", 100_000)
    stagnation = get(rec, "replay_stagnation_passes", 1000)
    sampled = "replay em 1 a cada $every eventos, relax até $safety passagens, estagnação a cada $stagnation"
    t = Float64.(d[:time])
    col(k) = Float64.(d[k])
    timeline_svg(
        svg,
        t,
        [
            ("espessura máxima ao fim do passo (km)", [("máximo", col(:crust_max_km), "#000000")]),
            (
                "excesso acima do teto, log10(km³) (piso 1e-6)",
                [
                    (
                        "entrada do colapso (acima da tolerância)",
                        lgv.(col(:collapse_in_tolerant_m3)),
                        "#7f7f7f",
                    ),
                    (
                        "saída do colapso (acima da tolerância)",
                        lgv.(col(:collapse_out_tolerant_m3)),
                        "#d62728",
                    ),
                    ("saída do colapso (bruto)", lgv.(col(:collapse_out_raw_m3)), "#ff9896"),
                    (
                        "fim do passo (acima da tolerância)",
                        lgv.(col(:final_tolerant_m3)),
                        "#1f77b4",
                    ),
                ],
            ),
            (
                "erosão: excesso acrescentado pixel a pixel, log10(km³)",
                [("erosão", lgv.(col(:erode_added_m3)), "#2ca02c")],
            ),
            (
                "passagens do :relax: usadas no passo × necessárias no replay (limite 2000)",
                [
                    ("usadas", col(:collapse_passes), "#7f7f7f"),
                    ("replay sem limite (amostras)", col(:replay_relax_passes), "#9467bd", :points),
                    ("limite", fill(2000.0, length(t)), "#d62728"),
                ],
            ),
            (
                "replay: espaço livre abaixo do teto / excesso de entrada, log10 (amostras)",
                [(
                    "capacidade / entrada",
                    log10.(col(:replay_capacity_m3) ./ col(:collapse_in_tolerant_m3)),
                    "#17becf",
                    :points,
                )],
            ),
            (
                "replay: excesso restante acima da tolerância, log10(km³), zero medido no piso 1e-6 (amostras)",
                [
                    ("relax sem limite", lgv.(col(:replay_relax_tolerant_m3)), "#9467bd", :points),
                    ("sweep", lgv.(col(:replay_sweep_tolerant_m3)), "#8c564b", :points),
                ],
            ),
        ];
        title="$title ($sampled)",
    )
end

# Passes the collapse needed in a step: the passes run when it converged, the
# unlimited replay's when it ran out (NaN for events without a replay).
function passes_needed(d)
    used, reason = Float64.(d[:collapse_passes]), String.(string.(d[:collapse_reason]))
    replay = Float64.(d[:replay_relax_passes])
    [r == "converged" ? u : x for (u, r, x) in zip(used, reason, replay)]
end

"""
Comparison of runs (e.g. 48³ × 64³): over time, the distance from the
collapse input excess to room (cells, km), the passes needed, the input
excess and the room; and the passes needed against the distance in cells.
`runs` is a list of (label, name, colour).
"""
function crust_compare_svg(dir, runs, svg, scatter_svg; title)
    data = [
        (label, read_table(joinpath(dir, "$(name)_crust_steps.csv")), colour) for
        (label, name, colour) in runs
    ]
    # One time axis: every run's samples, NaN where a run has none.
    times = sort!(unique!(vcat((Float64.(d[:time]) for (_, d, _) in data)...)))
    function on_axis(d, values)
        at = Dict(zip(Float64.(d[:time]), values))
        [get(at, t, NaN) for t in times]
    end
    series(f, kind=:points) =
        [(label, on_axis(d, f(d)), colour, kind) for (label, d, colour) in data]
    col(k) = d -> Float64.(d[k])
    timeline_svg(
        svg,
        times,
        [
            (
                "distância máxima do excesso até o espaço livre (células)",
                series(col(:distance_max_cells)),
            ),
            ("idem, média ponderada pelo excesso (células)", series(col(:distance_mean_cells))),
            ("distância máxima (km)", series(col(:distance_max_km))),
            (
                "passagens necessárias, log10 (convergiu: usadas; esgotou: replay sem limite; 2000 = 3,3)",
                series(d -> log10.(passes_needed(d))),
            ),
            (
                "excesso na entrada do colapso, log10(km³)",
                series(d -> lgv.(Float64.(d[:collapse_in_tolerant_m3]))),
            ),
            (
                "excesso após o colapso, acima da tolerância, log10(km³) (piso 1e-6)",
                series(d -> lgv.(Float64.(d[:collapse_out_tolerant_m3]))),
            ),
        ];
        title,
    )
    # Passes needed against the distance in cells (x: distance).
    xs = Float64[]
    columns = [Float64[] for _ in data]
    for (i, (_, d, _)) in enumerate(data)
        dist, need = Float64.(d[:distance_max_cells]), passes_needed(d)
        for (x, y) in zip(dist, need)
            (isfinite(x) && isfinite(y)) || continue
            push!(xs, x + 0.08 * (i - (length(data) + 1) / 2)) # side by side
            for (j, c) in enumerate(columns)
                push!(c, j == i ? log10(y) : NaN)
            end
        end
    end
    order = sortperm(xs)
    timeline_svg(
        scatter_svg,
        xs[order],
        [(
            "log10 passagens necessárias × distância máxima em células (limite 2000 = 3,3)",
            vcat(
                [
                    (label, columns[i][order], colour, :points) for
                    (i, (label, _, colour)) in enumerate(data)
                ],
                [("limite 2000", fill(log10(2000), length(xs)), "#000000")],
            ),
        )];
        title,
        unit="células",
        panel_height=320,
    )
end

"Maps of one event after each stage, on one colour scale (km), and the excess."
function crust_maps_svg(
    dir, name, label, svg; stages=(:subduct, :collapse, :erode), limit=70.0, lo=0.0, hi=nothing
)
    d = read_table(joinpath(dir, "$(name)_map_$(label).csv"))
    J, K = Int.(d[:j]), Int.(d[:k])
    nlat, nlon = maximum(J), maximum(K)
    grids = Dict(s => zeros(nlat, nlon) for s in stages)
    for s in stages, (i, (j, k)) in enumerate(zip(J, K))
        grids[s][j, k] = Float64(d[Symbol(s, "_km")][i])
    end
    top = something(hi, maximum(maximum(g) for g in values(grids)))
    px = 3
    w, hgt = nlon * px, nlat * px
    io = IOBuffer()
    total_h = 2 * (hgt + 30) + 40
    println(
        io,
        """<svg xmlns="http://www.w3.org/2000/svg" width="$(length(stages) * (w + 20) + 20)" height="$total_h" font-family="sans-serif" font-size="12">""",
    )
    println(io, """<rect width="100%" height="100%" fill="white"/>""")
    println(
        io,
        """<text x="10" y="16">$(name) $(label): espessura (km, $(lo)–$(round(top; digits=2))) e excesso acima de $(limit) km (0–$(round(top - limit; digits=2)))</text>""",
    )
    ramp(x) = begin
        x = clamp(x, 0.0, 1.0)
        r, g, b = round.(Int, 255 .* (x, 0.85 * (1 - abs(2x - 1)) + 0.15 * (1 - x), 1 - x))
        "rgb($r,$g,$b)"
    end
    for (c, s) in enumerate(stages)
        x0 = 20 + (c - 1) * (w + 20)
        for (row, (title, f, a, b)) in enumerate((
            ("$(s): espessura", identity, lo, top),
            ("$(s): excesso", v -> max(v - limit, 0.0), 0.0, max(top - limit, 1e-9)),
        ))
            y0 = 30 + (row - 1) * (hgt + 30)
            println(io, """<text x="$x0" y="$(y0 + 12)">$title</text>""")
            # Colours quantised to 1/32 of the scale; equal neighbours in a row
            # are merged into one rectangle to keep the file small.
            colour(v) = row == 2 && v <= 0 ? "#eeeeee" : ramp(round((v - a) / (b - a) * 32) / 32)
            for j in 1:nlat
                k = 1
                while k <= nlon
                    fill = colour(f(grids[s][j, k]))
                    e = k
                    while e < nlon && colour(f(grids[s][j, e + 1])) == fill
                        e += 1
                    end
                    println(
                        io,
                        """<rect x="$(x0 + (k - 1) * px)" y="$(y0 + 16 + (j - 1) * px)" width="$((e - k + 1) * px)" height="$px" fill="$fill"/>""",
                    )
                    k = e + 1
                end
            end
        end
    end
    println(io, "</svg>")
    write(svg, take!(io))
    top
end

"""
Maps of several runs at one fixed age (`label`, e.g. "age_3000000000"), after the
collapse and after erosion, on one colour scale and one physical size: each grid is
drawn `width` pixels wide whatever its resolution. Returns the top of the scale.
"""
function crust_age_maps_svg(
    dir, runs, label, svg; stage=:collapse, limit=70.0, lo=0.0, hi=nothing, width=768
)
    grids = map(runs) do (_, name)
        d = read_table(joinpath(dir, "$(name)_map_$(label).csv"))
        J, K = Int.(d[:j]), Int.(d[:k])
        g = zeros(maximum(J), maximum(K))
        for (i, (j, k)) in enumerate(zip(J, K))
            g[j, k] = Float64(d[Symbol(stage, "_km")][i])
        end
        g
    end
    top = something(hi, maximum(maximum, grids))
    ramp(x) = begin
        x = clamp(x, 0.0, 1.0)
        r, g, b = round.(Int, 255 .* (x, 0.85 * (1 - abs(2x - 1)) + 0.15 * (1 - x), 1 - x))
        "rgb($r,$g,$b)"
    end
    hgt = width ÷ 2
    io = IOBuffer()
    println(
        io,
        """<svg xmlns="http://www.w3.org/2000/svg" width="$(2 * (width + 20) + 20)" height="$(length(runs) * (hgt + 30) + 40)" font-family="sans-serif" font-size="12">""",
    )
    println(io, """<rect width="100%" height="100%" fill="white"/>""")
    println(
        io,
        """<text x="10" y="16">$(label), após $(stage): espessura (km, $(lo)–$(round(top; digits=2))) e excesso acima de $(limit) km × (1 + 1e-9) (0–$(round(top - limit; digits=2))), mesma escala em todas as malhas</text>""",
    )
    for (r, ((title, _), g)) in enumerate(zip(runs, grids))
        nlat, nlon = size(g)
        px = width ÷ nlon
        y0 = 30 + (r - 1) * (hgt + 30)
        for (c, (what, f, a, b)) in enumerate((
            ("espessura", identity, lo, top),
            ("excesso", v -> v > limit * (1 + 1e-9) ? v - limit : 0.0, 0.0, max(top - limit, 1e-9)),
        ))
            x0 = 20 + (c - 1) * (width + 20)
            cov = crust_coverage(g, limit, map_areas(nlat, nlon, 1.0))
            pct(x) = round(100x; digits=2)
            println(
                io,
                """<text x="$x0" y="$(y0 + 12)">$(title) ($(nlat)×$(nlon)): $(what), $(c == 1 ? "no teto: $(cov.ceiling_cells) pixels, $(pct(cov.ceiling_fraction))% da área" : "com excesso: $(cov.excess_cells) pixels, $(pct(cov.excess_fraction))% da área")</text>""",
            )
            colour(v) = c == 2 && v <= 0 ? "#eeeeee" : ramp(round((v - a) / (b - a) * 32) / 32)
            for j in 1:nlat
                k = 1
                while k <= nlon
                    fill = colour(f(g[j, k]))
                    e = k
                    while e < nlon && colour(f(g[j, e + 1])) == fill
                        e += 1
                    end
                    println(
                        io,
                        """<rect x="$(x0 + (k - 1) * px)" y="$(y0 + 16 + (j - 1) * px)" width="$((e - k + 1) * px)" height="$px" fill="$fill"/>""",
                    )
                    k = e + 1
                end
            end
        end
    end
    println(io, "</svg>")
    write(svg, take!(io))
    top
end

"""
Coverage of the fixed-age maps of several runs: for each run and age label,
the step and time the map was actually taken at (the first step reaching the
age), the pixels at the limit and with excess (grid counts) and the fractions
of the planet's area they cover (`crust_coverage` weighted by `map_areas`).
Written to `csv` when given; returns the rows.
"""
function crust_age_coverage(dir, names, labels; stage=:collapse, limit=70.0, csv=nothing)
    rows = NamedTuple[]
    for name in names
        rec = TOML.parsefile(joinpath(dir, "$(name).toml"))
        for label in labels
            d = read_table(joinpath(dir, "$(name)_map_$(label).csv"))
            J, K = Int.(d[:j]), Int.(d[:k])
            h = zeros(maximum(J), maximum(K))
            for (i, (j, k)) in enumerate(zip(J, K))
                h[j, k] = Float64(d[Symbol(stage, "_km")][i])
            end
            c = crust_coverage(h, limit, map_areas(size(h)..., 1.0))
            snap = rec["maps"][label]
            age = parse(Float64, split(label, "_")[end])
            push!(
                rows,
                (;
                    name,
                    label,
                    age_years=age,
                    step=snap["step"],
                    time_years=snap["time"],
                    offset_years=snap["time"] - age,
                    nlat=size(h, 1),
                    nlon=size(h, 2),
                    c...,
                ),
            )
        end
    end
    csv === nothing || write_table(csv, rows)
    rows
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    dir = ARGS[1]
    n, seed = parse(Int, ARGS[2]), parse(Int, ARGS[3])
    variant = ARGS[4]
    start, until = parse(Float64, ARGS[5]), parse(Float64, ARGS[6])
    every = length(ARGS) >= 7 ? parse(Int, ARGS[7]) : 1
    r = crust_window(dir, n, seed, variant; start, until, replay_every=every)
    println(r.name, " passos ", length(r.steps), " eventos ", r.crust.scratch[:events])
end
