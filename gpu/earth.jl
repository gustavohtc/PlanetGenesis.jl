# Calibrated thermal and chemical evolution of an Earth-like planet over
# 4.5 billion years on the device (PhysicalPlanet, time in years).
# Usage: ./gpu/julia gpu/earth.jl OUTPUT [resolution] [snapshots]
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

function run_earth(dir; resolution=64, snapshots=40, backend=MetalBackend())
    ispath(dir) && error("choose a new directory")
    mkpath(joinpath(dir, "snapshots"))
    p = PhysicalPlanet()
    c = physical_config(p, resolution)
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
    open(joinpath(dir, "metrics.csv"), "w") do io
        header = "step,years,dt,heat_flow_TW,mean_T,center_T,cmb_T,surface_T,mantle_melt,core_radius,liquid_core,inner_core_radius,metal_radius,mantle_metal,wall_seconds"
        println(io, header)
        flow = 0.0
        dt = 0.0
        for (k, target) in enumerate(times)
            while run.time < target * (1 - 1e-9)
                r = device_step!(run; limit=target - run.time)
                flow, dt = r.heat_flow, r.dt
                steps += 1
            end
            f = device_fetch(run)
            a = f.state
            d = earth_metrics(p, c, a)
            wall = (time_ns() - started) / 1e9
            println(io, join((steps, f.time, dt, flow / 1e12, values(d)..., wall), ','))
            flush(io)
            println(
                "t=",
                round(f.time; sigdigits=3),
                " anos  passos=",
                steps,
                "  fluxo=",
                round(flow / 1e12; sigdigits=3),
                " TW",
                "  T média=",
                round(Int, d.mean_temperature),
                " K  T CMB=",
                round(Int, d.cmb_temperature),
                " K  T sup=",
                round(Int, d.surface_temperature),
                " K  fusão manto=",
                round(d.mantle_melt; digits=3),
                "  núcleo r=",
                round(d.core_radius; digits=3),
                " líquido=",
                round(d.liquid_core; digits=3),
                " interno=",
                round(d.inner_core_radius; digits=3),
                "  (",
                round(wall; digits=1),
                " s)",
            )
            a.iteration = k - 1
            save_snapshot(joinpath(dir, "snapshots", snapshot_name(k - 1)), a)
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
    run_earth(dir; resolution, snapshots)
end
