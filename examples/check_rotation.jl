using PlanetGenesis
include("interior_context.jl")
function check_rotation(dir)
    c = load_config(joinpath(dir, "configuration.toml"))
    model, spin = interior_context(dir)
    h = TOML.parsefile(joinpath(dir, "radiogenic.toml"))
    readstate(folder, i) = load_snapshot(joinpath(dir, folder, "state_" * lpad(i, 8, '0') * ".jls"))
    s = readstate("snapshots", 60)
    r = readstate("reference", 60)
    for _ in 1:(c.snapshot_interval)
        step_rotating!(
            s, r, c, model, spin; initial_power=h["initial_power"], half_life=h["half_life"]
        )
    end
    for (state, folder) in ((s, "snapshots"), (r, "reference"))
        expected = readstate(folder, 60 + c.snapshot_interval)
        @assert state.temperature == expected.temperature && state.metal == expected.metal
    end
    println("Restart reproduced the interval starting at step 60 exactly")
    # Freeze density, temperature and centrifugal force. Change only Coriolis.
    open(joinpath(dir, "deflection.csv"), "w") do io
        println(io, "step,rms_no_coriolis,rms_with_coriolis,relative_velocity_difference")
        for i in (0, 30, 60, 90, 120)
            s = readstate("snapshots", i)
            r = readstate("reference", i)
            function flow(drag_time)
                bg = rotating_interior(s, c, model, Rotation(spin.momentum, drag_time))
                pressure_projection(s, c; reference=r.temperature, interior=bg).fluxes
            end
            a = flow(0.0)
            b = flow(spin.drag_time)
            rms(u) = sqrt(sum(x -> sum(abs2, x), u) / count(s.mask))
            delta = rms(map(-, a, b)) / rms(a)
            @assert isfinite(delta) && delta > 0
            println(io, join((i, rms(a), rms(b), delta), ','))
        end
    end
end
check_rotation(only(ARGS))
