# Sensitivity study: where does radioactive heat go when the emitter has a
# chemical affinity? Four direct-model runs share seed and configuration:
# no source, and the same initial parent inventory with metal/liquid
# partition ratios 20 (siderophile), 1 (neutral) and 0.01 (lithophile).
# The emitters are hypothetical; parameters are not calibrated to K, U or Th.
#
#   julia --project=. examples/decay.jl simulations/decay64 [steps] [compositional_buoyancy]
using PlanetGenesis, Printf

const CASES = (("sem_fonte", nothing), ("siderofilo", 20.0), ("neutro", 1.0), ("litofilo", 0.01))

function run_case(c, ratio; abundance, half_life, heat, io, label)
    s = initialize_volume(c)
    chain = if isnothing(ratio)
        nothing
    else
        p = TraceField(s; abundance, metal_ratio=ratio)
        d = TraceField(s; abundance=0.0, metal_ratio=ratio)
        DecayChain(p, d; half_life, heat)
    end
    core = s.mask .& (s.radius .<= 0.3)
    added = 0.0
    for i in 0:(c.steps)
        if i > 0
            added += isnothing(chain) ? (step_traced!(s, c); 0.0) : step_decaying!(s, c, chain).heat
        end
        i % c.snapshot_interval == 0 || i == c.steps || continue
        T = s.temperature
        melt = map(t -> PlanetGenesis.liquid_fraction(t, c), T)
        rp, corr = if isnothing(chain)
            NaN, NaN
        else
            P = chain.parent.mass
            sum(P .* s.radius) / sum(P), field_correlation(s, P, s.metal)
        end
        ht = heterogeneity(s, T)
        hm = heterogeneity(s, s.metal)
        println(
            io,
            join(
                (
                    label,
                    i,
                    sum(T[s.mask]) / count(s.mask),
                    sum(T[core]) / count(core),
                    sum(melt[core]) / count(core),
                    sum(melt[s.mask]) / count(s.mask),
                    sum(s.metal .* s.radius) / sum(s.metal),
                    rp,
                    corr,
                    ht.radial,
                    ht.lateral,
                    hm.radial,
                    hm.lateral,
                    added,
                ),
                ',',
            ),
        )
    end
    s
end

function main(dir, steps="240", compositional="0.0")
    ispath(dir) && error("Choose a new directory")
    mkpath(dir)
    cp("configurations/mobility.toml", joinpath(dir, "configuration.toml"))
    text = read(joinpath(dir, "configuration.toml"), String)
    text = replace(text, r"(?m)^steps = \d+" => "steps = $steps")
    text *= "compositional_buoyancy = $(parse(Float64, compositional))\n"
    write(joinpath(dir, "configuration.toml"), text)
    c = load_config(joinpath(dir, "configuration.toml"))
    # Initial power 7e-4 per cell and step, half-life 240 steps.
    half_life = 240.0
    abundance = 1e-3
    heat = 7e-4 * half_life / (log(2) * abundance)
    open(joinpath(dir, "decay.toml"), "w") do io
        println(io, "abundance = $abundance\nhalf_life = $half_life\nheat = $heat")
    end
    open(joinpath(dir, "results.csv"), "w") do io
        println(
            io,
            "case,iteration,T_mean,T_core,melt_core,melt_mean,r_metal,r_parent," *
            "corr_parent_metal,T_radial,T_lateral,metal_radial,metal_lateral,heat_added",
        )
        for (label, ratio) in CASES
            t = @elapsed run_case(c, ratio; abundance, half_life, heat, io, label)
            flush(io)
            @printf("%-11s %.1f s\n", label, t)
        end
    end
end

main(ARGS...)
