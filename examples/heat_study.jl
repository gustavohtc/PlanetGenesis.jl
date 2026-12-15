using PlanetGenesis
function heat_trial(io, label, cooling, power, g)
    c = Config(;
        resolution=64,
        initial_noise=0,
        thermal_diffusion=0.12,
        boundary_cooling=cooling,
        buoyancy=0,
        segregation=0.08,
        latent_heat=0.3,
    )
    h = Heating(; initial_power=power, half_life=1200, gravity_factor=g)
    s = initialize_volume(c)
    central = s.radius .<= 0.1
    n = count(s.mask)
    budget = thermal_content(s, c)
    lost = radio = grav = 0.0
    for i in 0:1200
        if i > 0
            r = heating_step!(s, c, h)
            lost += r.loss
            radio += r.radioactive
            grav += r.gravitational
            @assert abs(r.after - budget + lost - radio - grav) < 1e-8 * budget
        end
        if i % 60 == 0
            tc = sum(s.temperature[central]) / count(central)
            f = sum(liquid_fraction.(s.temperature[s.mask], Ref(c))) / n
            println(io, join((label, i, tc, f, lost / n, radio / n, grav / n), ','))
            flush(io)
        end
    end
end
path = only(ARGS)
ispath(path) && error("choose another path")
open(path, "w") do io
    println(io, "case,step,central_temperature,liquid_fraction,loss,radioactive,gravitational")
    for args in (
        ("base", 0.12, 0.0, 0.0),
        ("boundary", 0.03, 0.0, 0.0),
        ("radio", 0.12, 0.0001, 0.0),
        ("gravity", 0.12, 0.0, 1.0),
        ("combined", 0.03, 0.0001, 1.0),
    )
        heat_trial(io, args...)
    end
end
