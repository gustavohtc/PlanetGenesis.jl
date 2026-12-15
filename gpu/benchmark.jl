using Metal
import KernelAbstractions
include("case.jl")

function timed_step(args, kw, backend)
    backend isa MetalBackend && Metal.synchronize()
    start = time_ns()
    result = step_melting!(args...; kw..., backend)
    backend isa MetalBackend && Metal.synchronize()
    (time_ns() - start) / 1e9, result.divergence
end

function compare(n, steps)
    cpu, kw = scenario(n)
    hybrid = deepcopy(cpu)
    for i in 1:steps
        GC.gc()
        t1, d1 = timed_step(cpu, kw, CPU())
        GC.gc()
        t2, d2 = timed_step(hybrid, kw, MetalBackend())
        dt = maximum(abs, cpu[1].temperature .- hybrid[1].temperature)
        dm = maximum(abs, cpu[1].metal .- hybrid[1].metal)
        println(join((n, i, t1, t2, t1 / t2, dt, dm, d1, d2), ','))
        flush(stdout)
        @assert max(dt, dm) < 1e-7
    end
end
for backend in (CPU(), MetalBackend())
    a, kw = scenario(16)
    timed_step(a, kw, backend)
end
println(
    "n,step,cpu_s,hybrid_s,speedup,max_temperature_diff,max_metal_diff,cpu_divergence,hybrid_divergence",
)
compare(64, 3)
compare(128, 1)
