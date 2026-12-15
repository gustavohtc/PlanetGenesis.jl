using PlanetGenesis, TOML
function run_radio(dir)
    ispath(dir) && error("Choose a new directory")
    mkpath(joinpath(dir, "snapshots"))
    mkpath(joinpath(dir, "reference"))
    cp("configurations/cooling.toml", joinpath(dir, "configuration.toml"))
    cp("configurations/radiogenic.toml", joinpath(dir, "radiogenic.toml"))
    c = load_config(joinpath(dir, "configuration.toml"))
    params = TOML.parsefile(joinpath(dir, "radiogenic.toml"))
    s = initialize_volume(c)
    r = conduction_reference(c)
    m = sum(s.metal)
    h = thermal_content(s, c)
    n = count(s.mask)
    center = s.radius .<= 0.1
    heat = loss = 0.0
    open(joinpath(dir, "metrics.csv"), "w") do io
        println(
            io,
            "step,temperature,central_temperature,metal_radius,liquid,heat_added,loss,heat_error,mass_error",
        )
        for i in 0:(c.steps)
            if i > 0
                result = step_radiogenic!(
                    s, r, c; initial_power=params["initial_power"], half_life=params["half_life"]
                )
                heat += result.radioactive
                loss += result.loss
            end
            dh = abs(thermal_content(s, c) - h + loss - heat) / h
            dm = abs(sum(s.metal) - m) / m
            @assert dh < 1e-9 && dm < 1e-9
            @assert minimum(s.metal) >= -1e-8 && maximum(s.metal) <= 1 + 1e-8
            if i % c.snapshot_interval == 0
                d = diagnostics(s)
                tc = sum(s.temperature[center]) / count(center)
                liq = sum(liquid_fraction.(s.temperature[s.mask], Ref(c))) / n
                println(
                    io,
                    join(
                        (
                            i,
                            d.mean_temperature,
                            tc,
                            d.mean_metal_radius,
                            liq,
                            heat / n,
                            loss / n,
                            dh,
                            dm,
                        ),
                        ',',
                    ),
                )
                flush(io)
                name = "state_" * lpad(i, 8, '0') * ".jls"
                save_snapshot(joinpath(dir, "snapshots", name), s)
                save_snapshot(joinpath(dir, "reference", name), r)
            end
        end
    end
end
run_radio(only(ARGS))
