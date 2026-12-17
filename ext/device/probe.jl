# Per-operation instrumentation (PG.Probe). Without a probe an operation is a
# plain call; with one, hooks run around it and, with timing, the device is
# synchronized on both sides of the clock.

function PG.device_probe!(run::DeviceRun, p::Union{Nothing,PG.Probe})
    run.probe = p
    p
end

function operation(f, run, name::Symbol)
    p = run.probe
    p === nothing && return f()
    parent = isempty(p.stack) ? nothing : join(p.stack, '.')
    push!(p.stack, name)
    key = Symbol(join(p.stack, '.'))
    try
        for h in p.hooks
            h(run, key, :before)
        end
        if p.timing
            t0 = time_ns()
            KA.synchronize(run.backend)
            t1 = time_ns()
            # Work queued before the operation: only top-level gaps are
            # outside every operation (a nested one belongs to its parent).
            isnothing(parent) && PG.probe_add!(p, :gap, 0.0, (t1 - t0) / 1e9)
        end
        result = f()
        if p.timing
            t2 = time_ns()
            KA.synchronize(run.backend)
            t3 = time_ns()
            PG.probe_add!(p, key, (t2 - t1) / 1e9, (t3 - t2) / 1e9)
        end
        p.result = result
        for h in p.hooks
            h(run, key, :after)
        end
        p.result = nothing
        result
    finally
        pop!(p.stack)
    end
end
