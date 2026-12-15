using PlanetGenesis, TOML
# Halve the time step without changing integrated time or decay constant.
function radio_dt(dir)
    cfg = TOML.parsefile(joinpath(dir, "configuration.toml"))
    params = TOML.parsefile(joinpath(dir, "radiogenic.toml"))
    for key in ("thermal_diffusion", "boundary_cooling", "buoyancy", "mixing", "segregation")
        cfg[key] /= 2
    end
    c = Config(; (Symbol(k) => v for (k, v) in cfg)...)
    s = initialize_volume(c)
    r = conduction_reference(c)
    target = load_snapshot(joinpath(dir, "snapshots", "state_00000120.jls"))
    h = thermal_content(s, c)
    net = 0.0
    for i in 1:(2target.iteration)
        result = step_radiogenic!(
            s, r, c; initial_power=params["initial_power"] / 2, half_life=params["half_life"] * 2
        )
        net += result.radioactive - result.loss
        @assert abs(thermal_content(s, c) - h - net) < h * 1e-9
    end
    function values_at(a)
        d = diagnostics(a)
        f = sum(liquid_fraction.(a.temperature[a.mask], Ref(c))) / count(a.mask)
        [d.mean_temperature, d.mean_metal_radius, f]
    end
    error = abs.(values_at(s) .- values_at(target))
    println((
        steps=target.iteration,
        baseline=values_at(target),
        refined=values_at(s),
        absolute_errors=error,
    ))
    @assert maximum(error) < 0.01
end
radio_dt(only(ARGS))
