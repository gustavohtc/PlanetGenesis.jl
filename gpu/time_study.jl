using Metal
import KernelAbstractions
include("case.jl")

function study(n, policy, backend)
    args, kw = scenario(n)
    s, r, c, model, spin, laws = args
    p = rotating_interior(s, c, model, spin).fields.pressure
    energy = sum(phase_energy(s, c, phase_fields(s, c, p, laws))[s.mask])
    mass = sum(s.metal)
    clock = ModelClock(policy)
    history = Tuple{Float64,Float64,Float64,Int,Float64}[]
    function record(step)
        push!(history, (step.time, step.dt, step.change, step.advection_steps, step.divergence))
        @assert abs(sum(s.metal) - mass) < 1e-9 * mass
        @assert abs(
            sum(phase_energy(s, c, step.phases)[s.mask]) - energy - clock.heat + clock.loss
        ) < 1e-9 * energy
    end
    (; args, kw, clock, history, record, backend)
end

function advance(a, target)
    advance_to!(a.clock, target, a.args...; a.kw..., backend=a.backend, callback=a.record)
end

function experiment(dir, n, target)
    ispath(dir) && error("Choose a new directory")
    mkpath(dir)
    backend = MetalBackend()
    warm = study(16, TimePolicy(; base_resolution=16), backend)
    advance(warm, 0.25)
    states = Dict{String,VolumeState}()
    open(joinpath(dir, "timing.csv"), "w") do io
        println(io, "mode,resolution,time,accepted,rejected,seconds,mean_T,metal_radius")
        for (name, level) in (("adaptive", nothing), ("coarse", 0), ("fine", 3))
            a = study(n, TimePolicy(; fixed_level=level), backend)
            GC.gc()
            elapsed = @elapsed advance(a, target)
            s = a.args[1]
            states[name] = s
            d = diagnostics(s)
            println(
                io,
                join(
                    (
                        name,
                        n,
                        model_time(a.clock),
                        s.iteration,
                        a.clock.rejected,
                        elapsed,
                        d.mean_temperature,
                        d.mean_metal_radius,
                    ),
                    ',',
                ),
            )
            flush(io)
            open(joinpath(dir, name * ".csv"), "w") do log
                println(log, "time,dt,max_change,advection_steps,divergence")
                for row in a.history
                    println(log, join(row, ','))
                end
            end
            if isnothing(level)
                save_timed_checkpoint(joinpath(dir, "adaptive.pgs"), a.clock, a.args...; a.kw...)
            end
        end
    end
    open(joinpath(dir, "errors.csv"), "w") do io
        println(io, "mode,relative_l2_T,relative_l2_metal,max_abs_T,max_abs_metal")
        ref = states["fine"]
        for name in ("adaptive", "coarse")
            a = states[name]
            rel(x, y) = sqrt(sum(abs2, x .- y) / sum(abs2, y[ref.mask]))
            println(
                io,
                join(
                    (
                        name,
                        rel(a.temperature, ref.temperature),
                        rel(a.metal, ref.metal),
                        maximum(abs, a.temperature .- ref.temperature),
                        maximum(abs, a.metal .- ref.metal),
                    ),
                    ',',
                ),
            )
        end
    end
end
experiment(ARGS[1], 64, 32)
