# Calibration study of the compositional buoyancy coefficient, entirely on the
# Apple GPU (Float32). For each resolution, advection scheme and coefficient it
# runs the decay experiment without a source and with a siderophile emitter.
# The siderophile artifact is r_metal(siderophile) - r_metal(no source).
# 128³ covers the same model time as 64³: dt = 1/4 per step (TimeLevels rule).
#
#   ./gpu/julia gpu/calibration.jl OUTPUT [resolutions] [coefficients] [schemes] [conduction] [dt]
#   ./gpu/julia gpu/calibration.jl simulations/calibration 64,128 0,8,23,46
#   ./gpu/julia gpu/calibration.jl simulations/fast 128 8 upwind implicit 1
# With explicit conduction dt defaults to (64/n)² (stability); implicit accepts
# any dt in units of the 64³ step.
using PlanetGenesis, Metal, Printf, TOML
import KernelAbstractions

const ROOT = joinpath(@__DIR__, "..")

function case_config(n, coefficient, dt)
    base = load_config(joinpath(ROOT, "configurations", "mobility.toml"))
    c = Config(;
        (k => getfield(base, k) for k in fieldnames(Config))...,
        resolution=n,
        steps=240,
        compositional_buoyancy=coefficient,
    )
    # Initial fields depend only on seed, noise and composition: build them
    # with the unscaled coefficients, which always pass validation.
    PlanetGenesis.time_config(c, TimePolicy(), dt), dt, c
end

function run_case(
    io, n, scheme, coefficient, label, ratio; abundance, half_life, heat, conduction, dt
)
    c, dt, initial = case_config(n, coefficient, dt)
    steps = round(Int, 240 / dt)
    s = initialize_volume(initial)
    # A neutral passive tracer measures divergence and rounding errors.
    neutral = DecayChain(TraceField(s), TraceField(s; abundance=0.0); half_life=1e30, heat=0.0)
    chains = if isnothing(ratio)
        (neutral,)
    else
        source = DecayChain(
            TraceField(s; abundance, metal_ratio=ratio),
            TraceField(s; abundance=0.0, metal_ratio=ratio);
            half_life,
            heat,
        )
        (neutral, source)
    end
    metal0 = sum(s.metal)
    run = device_run(MetalBackend(), s, c, chains...; advection=scheme, decay_dt=dt, conduction)
    peak = 0
    clock = @elapsed for i in 1:steps
        peak = max(peak, device_step!(run).substeps)
    end
    f = device_fetch(run)
    s = f.state
    core = s.mask .& (s.radius .<= 0.3)
    m = heterogeneity(s, s.metal)
    a = f.tracers[1].mass[s.mask] ./ 1e-6
    parent = length(f.tracers) > 2 ? f.tracers[3].mass : nothing
    rp = isnothing(parent) ? NaN : sum(parent .* s.radius) / sum(parent)
    row = (
        n,
        scheme,
        coefficient,
        label,
        steps,
        sum(s.temperature[s.mask]) / count(s.mask),
        sum(s.temperature[core]) / count(core),
        sum(s.metal .* s.radius) / sum(s.metal),
        rp,
        m.radial,
        m.lateral,
        minimum(s.metal[s.mask]),
        maximum(s.metal[s.mask]),
        sum(s.metal) / metal0 - 1,
        maximum(abs, a .- 1),
        peak,
        clock,
        conduction,
        dt,
    )
    println(io, join(row, ','))
    flush(io)
    @printf(
        "%4d³ %-8s cb=%-5g %-11s %6.1f s  r_metal=%.5f\n",
        n,
        scheme,
        coefficient,
        label,
        clock,
        row[8]
    )
end

function main(
    dir,
    resolutions="64,128",
    coefficients="0,8,23,46",
    schemes="upwind,limited",
    conduction="explicit",
    step="auto",
)
    Metal.functional() || error("Metal unavailable")
    ispath(dir) && error("Choose a new directory")
    mkpath(dir)
    half_life = 240.0
    abundance = 1e-3
    heat = 7e-4 * half_life / (log(2) * abundance)
    write(
        joinpath(dir, "decay.toml"),
        "abundance = $abundance\nhalf_life = $half_life\nheat = $heat\n",
    )
    cp(joinpath(ROOT, "configurations", "mobility.toml"), joinpath(dir, "configuration.toml"))
    open(joinpath(dir, "results.csv"), "w") do io
        println(
            io,
            "resolution,advection,compositional_buoyancy,case,steps,T_mean,T_core," *
            "r_metal,r_parent,metal_radial,metal_lateral,metal_min,metal_max," *
            "metal_mass_error,neutral_max_deviation,max_substeps,seconds,conduction,dt",
        )
        for n in parse.(Int, split(resolutions, ',')),
            scheme in Symbol.(split(schemes, ',')),
            cb in parse.(Float64, split(coefficients, ','))

            for (label, ratio) in (("sem_fonte", nothing), ("siderofilo", 20.0))
                dt = step == "auto" ? (64 / n)^2 : parse(Float64, step)
                run_case(
                    io,
                    n,
                    scheme,
                    cb,
                    label,
                    ratio;
                    abundance,
                    half_life,
                    heat,
                    conduction=Symbol(conduction),
                    dt,
                )
            end
        end
    end
end

main(ARGS...)
