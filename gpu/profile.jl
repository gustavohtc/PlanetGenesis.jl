# Cost per operation of the physical step (issue #4, G1): one planet with a
# Probe attached, times split by operation and by output interval.
#
# Usage:
#   ./gpu/julia gpu/profile.jl OUT n seed [variant] [ages]
#       operations.csv: one row per interval and operation
#       intervals.csv:  steps, wall time, output, compilation, memory per interval
#   ./gpu/julia gpu/profile.jl --overhead OUT n seed variant age repeats
#       overhead.csv: the same warm run with the probe off and on, alternated
#
# Measure with the GPU free: other cases running at the same time distort
# the clock. `ages` is a comma list in years (default 1e3,1e5,1e6,1e7,1e8).
using PlanetGenesis, Metal, KernelAbstractions, Printf
include("resolutions.jl") # variant_planet, earth_metrics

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
    # Compilation: a first run in this process, a few steps and one output,
    # with the probe on so the instrumented paths compile too.
    started = time_ns()
    p, c, warm = new_run(n, seed, variant; backend)
    device_probe!(warm, Probe())
    for _ in 1:3
        device_step!(warm)
    end
    earth_metrics(p, c, device_fetch(warm).state)
    compile = (time_ns() - started) / 1e9
    warm = nothing
    GC.gc()

    p, c, run = new_run(n, seed, variant; backend)
    probe = device_probe!(run, Probe())
    dev = backend isa MetalBackend ? Metal.device() : nothing
    ops = open(joinpath(dir, "operations.csv"), "w")
    println(
        ops,
        "resolution,seed,variant,age_from,age,steps,operation,calls,host_seconds,wait_seconds,seconds,seconds_per_step,share",
    )
    ints = open(joinpath(dir, "intervals.csv"), "w")
    println(
        ints,
        "resolution,seed,variant,age_from,age,steps,limiters,step_seconds,instrumented_seconds,untracked_seconds,host_seconds,wait_seconds,transfer_seconds,surface_host_seconds,output_seconds,compile_seconds,seconds_per_step,device_peak_MB,host_peak_MB",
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
        peak = isnothing(dev) ? 0.0 : dev.currentAllocatedSize / 2^20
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
            compile,
            step_seconds / steps,
            peak,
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

"""
Wall time of the same warm run with the probe off and on, alternated, and
whether both reach bit-identical fields.
"""
function overhead(dir, n, seed, variant, age, repeats; backend=MetalBackend())
    mkpath(dir)
    p, c, warm = new_run(n, seed, variant; backend) # compile both paths
    device_probe!(warm, Probe())
    advance!(warm, min(age, 1e3))
    device_probe!(warm, nothing)
    advance!(warm, min(age, 2e3))
    reference = nothing
    open(joinpath(dir, "overhead.csv"), "w") do io
        println(io, "resolution,seed,variant,age,repeat,probe,steps,wall_seconds,identical")
        for k in 1:repeats, on in (false, true)
            _, _, run = new_run(n, seed, variant; backend)
            on && device_probe!(run, Probe())
            GC.gc()
            t0 = time_ns()
            steps, _ = advance!(run, age)
            wall = (time_ns() - t0) / 1e9
            f = device_fetch(run)
            fields = (f.state.temperature, f.state.metal, f.volatiles.crust)
            isnothing(reference) && (reference = fields)
            same = all(a == b for (a, b) in zip(fields, reference))
            @printf(
                io,
                "%d,%d,%s,%g,%d,%s,%d,%.4f,%s\n",
                n,
                seed,
                variant,
                age,
                k,
                on,
                steps,
                wall,
                same
            )
            flush(io)
            println(
                "  repetição ", k, " sonda=", on, ": ", round(wall; digits=2), " s, idêntico=", same
            )
        end
    end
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
