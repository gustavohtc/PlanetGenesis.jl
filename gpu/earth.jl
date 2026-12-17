# Calibrated thermal and chemical evolution of an Earth-like planet over
# 4.5 billion years on the device (PhysicalPlanet, time in years).
# Usage: ./gpu/julia gpu/earth.jl OUTPUT [resolution] [snapshots] [seed]
using PlanetGenesis, TOML, Metal, KernelAbstractions

# Radial diagnostics from a host state (pressure without rotation).
function earth_metrics(p, c, s)
    Ts = p.temperature_scale
    f = interior_fields(s, c, physical_interior(p))
    ph = phase_fields(s, c, f.pressure, physical_melting(p))
    mask = s.mask
    m = s.metal
    core = mask .& (m .> 0.5)
    mantle = mask .& (m .<= 0.5)
    dr = 2 / size(mask, 1)
    shell(r) = mask .& (abs.(s.radius .- r) .< dr)
    core_radius = count(core) == 0 ? 0.0 : cbrt(count(core) / count(mask))
    liquid_core = count(core) == 0 ? 0.0 : sum(ph.metal[core]) / count(core)
    solid_core = core .& (ph.metal .< 0.5)
    inner = count(solid_core) == 0 ? 0.0 : cbrt(count(solid_core) / count(mask))
    surface = mask .& (s.radius .> 1 - dr)
    cmb = count(core) == 0 ? mantle : mask .& (abs.(s.radius .- core_radius) .< dr)
    (;
        mean_temperature=Ts * sum(s.temperature[mask]) / count(mask),
        center_temperature=Ts * maximum(s.temperature[mask .& (s.radius .< 2dr)]),
        cmb_temperature=Ts * sum(s.temperature[cmb]) / max(count(cmb), 1),
        surface_temperature=Ts * sum(s.temperature[surface]) / count(surface),
        mantle_melt=count(mantle) == 0 ? 0.0 : sum(ph.silicate[mantle]) / count(mantle),
        core_radius,
        liquid_core,
        inner_core_radius=inner,
        metal_radius=diagnostics(s).mean_metal_radius,
        mantle_metal=count(mantle) == 0 ? 0.0 : sum(m[mantle]) / count(mantle),
    )
end

function run_earth(dir; resolution=64, snapshots=40, seed=42, backend=MetalBackend())
    ispath(dir) && error("choose a new directory")
    mkpath(joinpath(dir, "snapshots"))
    p = PhysicalPlanet()
    c = physical_config(p, resolution; seed)
    # Files read by examples/view_volume.jl.
    open(
        io -> TOML.print(io, Dict(string(k) => getfield(c, k) for k in fieldnames(Config))),
        joinpath(dir, "configuration.toml"),
        "w",
    )
    model = physical_interior(p)
    open(
        io -> TOML.print(
            io, Dict(string(k) => getfield(model, k) for k in fieldnames(InteriorModel))
        ),
        joinpath(dir, "interior.toml"),
        "w",
    )
    laws = physical_melting(p)
    curve(a) = Dict(string(k) => getfield(a, k) for k in fieldnames(MeltCurve))
    open(
        io ->
            TOML.print(io, Dict("metal" => curve(laws.metal), "silicate" => curve(laws.silicate))),
        joinpath(dir, "melting.toml"),
        "w",
    )
    s = physical_state(p, c)
    run = device_run(backend, s, c; physical=p, dt=1.0)
    times = [0.0; exp10.(range(0, log10(p.age); length=snapshots))]
    started = time_ns()
    steps = 0
    mkpath(joinpath(dir, "surface"))
    open(joinpath(dir, "metrics.csv"), "w") do io
        header = "step,years,dt,heat_flow_TW,heat_pipe_TW,mean_T,center_T,cmb_T,surface_T,mantle_melt,core_radius,liquid_core,inner_core_radius,metal_radius,mantle_metal,magma_ocean_depth,H2O_bar,CO2_bar,N2_bar,crust_mean_km,crust_max_km,climate_T,ocean_km,carbonates_bar,land_fraction,highest_km,deepest_km,plate_speed_cm_yr,delaminated_km,escaped_ocean_km,regassed_ocean_km,wall_seconds"
        println(io, header)
        flow = pipe = dt = 0.0
        for (k, target) in enumerate(times)
            while run.time < target * (1 - 1e-9)
                # the hottest cell comes to the host only for the progress line
                r = device_step!(run; limit=target - run.time, hottest=(steps + 1) % 1000 == 0)
                flow, pipe, dt = r.heat_flow, r.heat_pipe, r.dt
                steps += 1
                if steps % 1000 == 0 # progress, and what bounds the step
                    rr = sqrt(sum(abs2, (2 .* r.hottest .- 1 .- resolution) ./ resolution))
                    println(
                        "  … passo ",
                        steps,
                        "  t=",
                        round(run.time; sigdigits=3),
                        " anos  dt=",
                        round(dt; sigdigits=2),
                        "  limite=",
                        r.limiter,
                        "  célula ",
                        r.hottest,
                        " r=",
                        round(rr; digits=2),
                    )
                    flush(stdout)
                end
            end
            f = device_fetch(run)
            a = f.state
            v = f.volatiles
            d = earth_metrics(p, c, a)
            bar = surface_pressure.(Ref(p), v.atmosphere) ./ 1e5
            area = map_areas(size(v.crust)..., p.radius)
            crust = (sum(v.crust .* area) / sum(area) / 1e3, maximum(v.crust) / 1e3)
            sf = f.surface
            relief = sf.elevation .- sf.sea_level
            tect = (
                sf.land,
                maximum(relief) / 1e3,
                minimum(relief) / 1e3,
                sf.speed * 100,
                sf.delaminated / sum(area) / 1e3,
            )
            wall = (time_ns() - started) / 1e9
            ocean = v.ocean / 1000 / (4π * p.radius^2) / 1e3 # km of liquid water
            carbonates = surface_pressure(p, v.crust_store[2]) / 1e5
            escaped = v.escaped / 1000 / sum(area) / 1e3 # km of global water layer
            regassed = v.regassed / 1000 / sum(area) / 1e3
            row = (
                steps,
                f.time,
                dt,
                flow / 1e12,
                pipe / 1e12,
                values(d)...,
                v.ocean_depth,
                bar...,
                crust...,
                v.surface_temperature,
                ocean,
                carbonates,
                tect...,
                escaped,
                regassed,
                wall,
            )
            println(io, join(row, ','))
            flush(io)
            r3(x) = round(x; sigdigits=3)
            println(
                "t=",
                r3(f.time),
                " anos  passos=",
                steps,
                "  fluxo=",
                r3(flow / 1e12),
                " TW  T sup=",
                round(Int, v.surface_temperature),
                " K  oceano=",
                r3(ocean),
                " km  CMB=",
                round(Int, d.cmb_temperature),
                " K  núcleo líquido=",
                r3(d.liquid_core),
                "  oceano de magma=",
                r3(v.ocean_depth),
                " R  H2O=",
                r3(bar[1]),
                " bar  CO2=",
                r3(bar[2]),
                " bar  crosta=",
                r3(crust[1]),
                " km  terra=",
                r3(tect[1]),
                "  relevo ",
                r3(tect[3]),
                "..",
                r3(tect[2]),
                " km  placas ",
                r3(tect[4]),
                " cm/ano  (",
                round(wall; digits=1),
                " s)",
            )
            a.iteration = k - 1
            save_snapshot(joinpath(dir, "snapshots", snapshot_name(k - 1)), a)
            meta = Dict(
                "kind" => "surface",
                "years" => f.time,
                "volatiles" => v.names,
                "atmosphere_kg" => v.atmosphere,
                "crust_store_kg" => v.crust_store,
                "sea_level_m" => sf.sea_level,
            )
            PlanetGenesis.write_container(
                joinpath(dir, "surface", replace(snapshot_name(k - 1), "state" => "surface")),
                meta,
                ["crust" => v.crust, "elevation" => sf.elevation],
            )
        end
    end
    open(joinpath(dir, "times.toml"), "w") do io
        TOML.print(io, Dict("years" => times, "steps" => steps))
    end
    println("Concluído: ", (time_ns() - started) / 1e9, " s, ", steps, " passos")
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    dir = ARGS[1]
    resolution = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 64
    snapshots = length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 40
    seed = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 42 # each seed is a different planet
    run_earth(dir; resolution, snapshots, seed)
end
