# Cost per operation of the physical step (issue #4, G1): one planet with a
# Probe attached, times split by operation and by output interval.
#
# Usage:
#   ./gpu/julia gpu/profile.jl OUT n seed [variant] [ages]
#       operations.csv: one row per interval and operation
#       intervals.csv:  steps, wall time, output, total warm-up, memory per interval
#   ./gpu/julia gpu/profile.jl --overhead OUT n seed variant age repeats
#       overhead.csv: the same warm run plain, with the probe and with the
#       hottest cell on demand, order rotated between repeats
#
# `host_seconds` is the time until an operation returns; `sync_wait_seconds`
# the wait in the synchronization after it. Device work overlaps the host
# time, so the wait is not the total GPU time of the operation.
#
# Measure with the GPU free: other cases running at the same time distort
# the clock. `ages` is a comma list in years (default 1e3,1e5,1e6,1e7,1e8).
using PlanetGenesis, Metal, KernelAbstractions, Printf
isdefined(@__MODULE__, :variant_planet) || include("resolutions.jl") # variant_planet, earth_metrics

const TRANSFERS = ("hottest", "surface.download", "surface.upload")

function new_run(n, seed, variant; backend=MetalBackend())
    p = variant_planet(variant)
    c = physical_config(p, n; seed)
    p, c, device_run(backend, physical_state(p, c), c; physical=p, dt=1.0)
end

# Steps until `age`; counts what set each step.
function advance!(run, age; hottest=true)
    steps = 0
    limiters = Dict{Symbol,Int}()
    while run.time < age * (1 - 1e-9)
        r = device_step!(run; limit=age - run.time, hottest)
        steps += 1
        k = r.truncated ? :truncated : r.limiter
        limiters[k] = get(limiters, k, 0) + 1
    end
    steps, limiters
end

function profile_case(dir, n, seed, variant; ages=[1e3, 1e5, 1e6, 1e7, 1e8], backend=MetalBackend())
    mkpath(dir)
    # Total warm-up: the first run in this process (state creation, compilation,
    # a few steps and one output), with the probe on so the instrumented paths
    # compile too.
    started = time_ns()
    p, c, warm = new_run(n, seed, variant; backend)
    device_probe!(warm, Probe())
    for _ in 1:3
        device_step!(warm)
    end
    earth_metrics(p, c, device_fetch(warm).state)
    warmup = (time_ns() - started) / 1e9
    warm = nothing
    GC.gc()

    p, c, run = new_run(n, seed, variant; backend)
    probe = device_probe!(run, Probe())
    dev = backend isa MetalBackend ? Metal.device() : nothing
    ops = open(joinpath(dir, "operations.csv"), "w")
    println(
        ops,
        "resolution,seed,variant,age_from,age,steps,operation,calls,host_seconds,sync_wait_seconds,seconds,seconds_per_step,share",
    )
    ints = open(joinpath(dir, "intervals.csv"), "w")
    println(
        ints,
        "resolution,seed,variant,age_from,age,steps,limiters,step_seconds,instrumented_seconds,untracked_seconds,host_seconds,sync_wait_seconds,transfer_seconds,surface_host_seconds,output_seconds,warmup_seconds,seconds_per_step,device_allocated_MB_end,host_peak_MB",
    )
    from = 0.0
    for age in ages
        probe_reset!(probe)
        t0 = time_ns()
        steps, limiters = advance!(run, age)
        step_seconds = (time_ns() - t0) / 1e9
        t1 = time_ns()
        earth_metrics(p, c, device_fetch(run).state)
        output = (time_ns() - t1) / 1e9
        table = probe_table(probe)
        top = filter(r -> !occursin('.', r.operation), table)
        instrumented = sum(r.seconds for r in top)
        for r in table
            @printf(
                ops,
                "%d,%d,%s,%g,%g,%d,%s,%d,%.6f,%.6f,%.6f,%.6g,%.5f\n",
                n,
                seed,
                variant,
                from,
                age,
                steps,
                r.operation,
                r.calls,
                r.host_seconds,
                r.wait_seconds,
                r.seconds,
                r.seconds / steps,
                r.seconds / step_seconds
            )
        end
        pick(f, names) = sum((f(r) for r in table if r.operation in names); init=0.0)
        transfer = pick(r -> r.seconds, TRANSFERS)
        surface_host = sum(
            (
                r.host_seconds for
                r in table if startswith(r.operation, "surface.") && !(r.operation in TRANSFERS)
            );
            init=0.0,
        )
        lim = join(("$k=$v" for (k, v) in sort!(collect(limiters); by=first)), ' ')
        # a sample at the end of the interval, not a peak
        allocated = isnothing(dev) ? 0.0 : dev.currentAllocatedSize / 2^20
        @printf(
            ints,
            "%d,%d,%s,%g,%g,%d,%s,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.3f,%.6g,%.1f,%.1f\n",
            n,
            seed,
            variant,
            from,
            age,
            steps,
            lim,
            step_seconds,
            instrumented,
            step_seconds - instrumented,
            sum(r.host_seconds for r in top),
            sum(r.wait_seconds for r in top),
            transfer,
            surface_host,
            output,
            warmup,
            step_seconds / steps,
            allocated,
            Sys.maxrss() / 2^20
        )
        flush(ops)
        flush(ints)
        println(
            "  ",
            n,
            "³ até ",
            age,
            ": ",
            steps,
            " passos, ",
            round(step_seconds; digits=1),
            " s, ",
            round(1e3step_seconds / steps; digits=2),
            " ms/passo",
        )
        from = age
    end
    close(ops)
    close(ints)
end

# Modes of the overhead comparison: the probe and the hottest-cell download.
const MODES = (
    (; name="plain", probe=false, hottest=true), # default behaviour
    (; name="probe", probe=true, hottest=true),
    (; name="on_demand", probe=false, hottest=false), # hottest not downloaded
)

"""
Wall time of the same warm run in each mode, repeated with the order rotated,
and whether every mode reaches bit-identical fields. Each mode is warmed on a
state of its own first. Returns the rows written to `overhead.csv`.
"""
function overhead(dir, n, seed, variant, age, repeats; backend=MetalBackend())
    mkpath(dir)
    warm_steps = Dict{String,Int}()
    for m in MODES # compile each path on an independent state
        _, _, warm = new_run(n, seed, variant; backend)
        m.probe && device_probe!(warm, Probe())
        warm_steps[m.name], _ = advance!(warm, min(age, 1e3); m.hottest)
    end
    reference = nothing
    rows = NamedTuple[]
    open(joinpath(dir, "overhead.csv"), "w") do io
        println(
            io,
            "resolution,seed,variant,age,repeat,order,mode,probe,hottest,warm_steps,steps,wall_seconds,identical",
        )
        for k in 1:repeats
            order = circshift(collect(MODES), k - 1) # rotate who runs first
            for (i, m) in enumerate(order)
                _, _, run = new_run(n, seed, variant; backend)
                m.probe && device_probe!(run, Probe())
                GC.gc()
                t0 = time_ns()
                steps, _ = advance!(run, age; m.hottest)
                wall = (time_ns() - t0) / 1e9
                f = device_fetch(run)
                fields = (f.state.temperature, f.state.metal, f.volatiles.crust)
                isnothing(reference) && (reference = fields)
                same = all(a == b for (a, b) in zip(fields, reference))
                row = (;
                    resolution=n,
                    seed,
                    variant,
                    age,
                    repeat=k,
                    order=i,
                    mode=m.name,
                    probe=m.probe,
                    hottest=m.hottest,
                    warm_steps=warm_steps[m.name],
                    steps,
                    wall_seconds=wall,
                    identical=same,
                )
                push!(rows, row)
                println(io, join(values(row), ','))
                flush(io)
                println(
                    "  repetição ",
                    k,
                    " ",
                    m.name,
                    ": ",
                    round(wall; digits=2),
                    " s, idêntico=",
                    same,
                )
            end
        end
    end
    rows
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    if ARGS[1] == "--overhead"
        dir, n, seed, variant, age, repeats = ARGS[2:7]
        overhead(
            dir, parse(Int, n), parse(Int, seed), variant, parse(Float64, age), parse(Int, repeats)
        )
    else
        dir = ARGS[1]
        n = parse(Int, ARGS[2])
        seed = parse(Int, ARGS[3])
        variant = length(ARGS) >= 4 ? ARGS[4] : "control"
        ages = length(ARGS) >= 5 ? parse.(Float64, split(ARGS[5], ',')) : [1e3, 1e5, 1e6, 1e7, 1e8]
        profile_case(dir, n, seed, variant; ages)
    end
end
