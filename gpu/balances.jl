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
