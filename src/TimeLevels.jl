"One time unit is the original 64³ model interval, not a calibrated age."
Base.@kwdef struct TimePolicy
    base_resolution::Int = 64
    max_level::Int = 6
    max_change::Float64 = 0.06
    fixed_level::Union{Nothing,Int} = nothing
end

mutable struct ModelClock
    policy::TimePolicy
    ticks::Int
    level::Int
    iteration::Int
    rejected::Int
    heat::Float64
    loss::Float64
end

function ModelClock(policy=TimePolicy())
    policy.base_resolution >= 8 &&
        0 <= policy.max_level <= 24 &&
        isfinite(policy.max_change) &&
        policy.max_change > 0 || throw(ArgumentError("invalid time policy"))
    level = something(policy.fixed_level, 0)
    0 <= level <= policy.max_level || throw(ArgumentError("invalid fixed level"))
    ModelClock(policy, 0, level, 0, 0, 0.0, 0.0)
end
ticks_per_unit(p::TimePolicy) = 1 << p.max_level
model_time(clock::ModelClock) = clock.ticks / ticks_per_unit(clock.policy)

function time_config(c::Config, policy::TimePolicy, dt)
    ratio = c.resolution / policy.base_resolution
    diffusion = dt * ratio^2
    transport = dt * ratio
    original = NamedTuple{fieldnames(Config)}(Tuple(getfield(c, k) for k in fieldnames(Config)))
    Config(;
        merge(
            original,
            (
                thermal_diffusion=c.thermal_diffusion * diffusion,
                boundary_cooling=c.boundary_cooling * diffusion,
                mixing=c.mixing * diffusion,
                segregation=c.segregation * transport,
                buoyancy=c.buoyancy * transport,
            ),
        )...,
    )
end

# A trial owns all mutable arrays. Only mesh geometry is shared.
trial_state(s) = VolumeState(
    copy(s.temperature), copy(s.metal), s.mask, s.radius, similar(s.scratch), s.iteration
)
function accept_state!(s, a)
    s.temperature = a.temperature
    s.metal = a.metal
    s.scratch = a.scratch
    s.iteration = a.iteration
end

function change_bound(s, t)
    change = 0.0
    @inbounds for i in eachindex(s.temperature)
        change = max(change, abs(s.temperature[i] - t.temperature[i]), abs(s.metal[i] - t.metal[i]))
    end
    change
end

"Advance to a shared output time. The callback observes accepted steps only."
function advance_to!(
    clock::ModelClock,
    target,
    s::VolumeState,
    r::VolumeState,
    c::Config,
    model,
    spin,
    laws;
    initial_power=0.0,
    half_life=1200.0,
    backend=CPU(),
    callback=(_ -> nothing),
)
    s !== r &&
        s.mask == r.mask &&
        s.iteration == r.iteration == clock.iteration &&
        size(s.mask) == ntuple(_ -> c.resolution, 3) ||
        throw(ArgumentError("clock or reference mismatch"))
    policy = clock.policy
    ticks = ticks_per_unit(policy)
    isfinite(target) && target >= model_time(clock) && isinteger(target * ticks) ||
        throw(ArgumentError("output time must be on the clock grid and not in the past"))
    stop = Int(target * ticks)
    dynamic = isnothing(policy.fixed_level)
    while clock.ticks < stop
        level = clock.level
        width = ticks >> level
        while width > stop - clock.ticks
            width >>= 1
            level += 1
        end
        dt = width / ticks
        local_c = time_config(c, policy, dt)
        if max(
            local_c.thermal_diffusion,
            local_c.boundary_cooling,
            local_c.mixing + local_c.segregation,
        ) > 1 / 6
            dynamic && level < policy.max_level || error("time level violates six-face stability")
            clock.level = level + 1
            continue
        end
        before = model_time(clock)
        q = radiogenic_power(initial_power, half_life, before, dt)
        a, b = trial_state(s), trial_state(r)
        result = try
            melting_interval!(a, b, local_c, model, spin, laws, q, backend)
        catch e
            if e isa StepTooLarge && dynamic && level < policy.max_level
                clock.rejected += 1
                clock.level = level + 1
                continue
            end
            rethrow()
        end
        change = max(change_bound(s, a), change_bound(r, b))
        isfinite(change) || error("nonfinite trial")
        if dynamic && change > policy.max_change
            level < policy.max_level || error("maximum temporal refinement reached")
            clock.rejected += 1
            clock.level = level + 1
            continue
        end
        accept_state!(s, a)
        accept_state!(r, b)
        clock.ticks += width
        clock.iteration += 1
        clock.heat += result.radioactive
        clock.loss += result.loss
        if dynamic
            clock.level = change < 0.4policy.max_change ? max(0, level - 1) : level
        end
        callback((;
            time=model_time(clock),
            dt,
            level,
            change,
            advection_steps=result.advection_steps,
            divergence=result.divergence,
            phases=result.phases,
        ))
    end
    clock
end

function save_timed_checkpoint(
    path, clock, s, r, c, model, spin, laws; initial_power=0.0, half_life=1200.0
)
    clock.iteration == s.iteration == r.iteration ||
        throw(ArgumentError("unsynchronized checkpoint"))
    mkpath(dirname(path))
    open(path * ".tmp", "w") do io
        serialize(
            io, (; schema=:timed_v1, clock, s, r, c, model, spin, laws, initial_power, half_life)
        )
    end
    mv(path * ".tmp", path; force=true)
end

function load_timed_checkpoint(path)
    a = open(deserialize, path)
    a.schema === :timed_v1 && a.clock.iteration == a.s.iteration == a.r.iteration ||
        error("invalid clock checkpoint")
    a
end
