# F2 (issue #2): controlled tests of the eddy diffusivity at the core–mantle
# interface and of its grid dependence. Read-only diagnostics: the physics is
# unchanged; the face rules other than the model's are instantaneous
# estimates computed beside the step.
# Usage: ./gpu/julia gpu/interface.jl DIR
using PlanetGenesis, Metal, KernelAbstractions, TOML
isdefined(Main, :balance_case) || include("balances.jl")

const FLOOR = 1e-12 # the model's eddy-diffusivity floor, m²/s
const CLOSED = (;
    emissivity=0.0, climate=nothing, isotopes=Isotope[], droplet_radius=0.0, diapir_radius=0.0
)

# A closed planet with a metal core (r < 1/2) hotter than the mantle by
# `excess` (dimensionless). `width` > 0 spreads the boundary over a tanh ramp.
function two_layer_state(p, n; excess=0.1, width=0.0)
    c = physical_config(p, n)
    s = physical_state(p, c)
    for i in eachindex(s.mask)
        s.mask[i] || continue
        r = s.radius[i]
        m = width > 0 ? (1 - tanh((r - 0.5) / width)) / 2 : (r < 0.5 ? 1.0 : 0.0)
        s.metal[i] = m
        s.temperature[i] += excess * m
    end
    c, s
end

# Hook that imposes the eddy diffusivity right after the step computed it:
# `core` (m²/s) in cells with metal above one half, the floor elsewhere.
function impose_eddy!(run, core)
    mask = Array(run.mask) .!= 0x00
    function hook(r, key, stage)
        (key === :shell_eddy && stage === :after) || return nothing
        M = Array(r.s.metal)
        E = [mask[i] ? (M[i] > 0.5 ? core : FLOOR) : 0.0 for i in eachindex(M)]
        copyto!(r.phys.eddy, eltype(r.phys.eddy).(E))
        nothing
    end
    push!(run.probe.hooks, hook)
end

# Merge the ledger's and the interface log's step records.
merge_steps(L, I) = [merge(a, b) for (a, b) in zip(L.steps, I.steps)]

"Experiment 1: the core–mantle transfer of a closed two-layer planet against the imposed core eddy diffusivity."
function two_layer_sweep(;
    n=16,
    eddies=[FLOOR, 1e-6, 1e-3, 1e-1, 1.0, 10.0, 1e2, 1e3, 1e4, 1e5],
    steps=5,
    backend=KernelAbstractions.CPU(),
    eltype=Float64,
    barrier=false,
)
    p = PhysicalPlanet(; CLOSED..., eddy_across_core=!barrier)
    rows = NamedTuple[]
    for E in eddies
        c, s = two_layer_state(p, n)
        run = device_run(backend, s, c; eltype, physical=p, dt=1.0)
        L = device_balance!(run)
        I = interface_log!(run)
        impose_eddy!(run, E)
        for _ in 1:steps
            device_step!(run; hottest=false)
        end
        for (i, r) in enumerate(merge_steps(L, I))
            push!(
                rows,
                merge((; n, eltype=string(eltype), barrier, imposed_core_eddy_m2s=E, step=i), r),
            )
        end
    end
    rows
end

# Profile rows (one per shell) of an interface-log entry.
function profile_rows(entry; label="")
    K = length(entry.t)
    [
        (;
            label,
            time=entry.time,
            shell=k,
            outer_radius=k / K,
            theta=entry.t[k],
            log_viscosity=entry.e[k],
            gravity_factor=entry.f[k],
            metal=entry.m[k],
            edge_above=any(x -> isapprox(x, k / K), entry.edges),
            mixing_length_m=entry.length[k + 1],
            viscous_m2s=entry.viscous[k + 1],
            inertial_m2s=entry.inertial[k + 1],
            resolved=entry.resolved[k + 1],
            interface_m2s=entry.interface[k + 1], # between shell k and k + 1
            previous_m2s=entry.previous[k],
        ) for k in 1:K
    ]
end

"Experiment 2: shell profiles of the same two-layer planet on several grids."
function layer_profiles(;
    grids=(16, 24, 32, 48), widths=(0.0, 0.05), steps=3, backend=MetalBackend()
)
    p = PhysicalPlanet(; CLOSED...)
    rows = NamedTuple[]
    summary = NamedTuple[]
    for n in grids, w in widths
        c, s = two_layer_state(p, n; width=w)
        run = device_run(backend, s, c; physical=p, dt=1.0)
        I = interface_log!(run)
        for _ in 1:steps
            device_step!(run; hottest=false)
        end
        label = "$(n)_width$(w)"
        for (i, e) in enumerate(I.profiles)
            append!(rows, [merge((; n, width=w, step=i), r) for r in profile_rows(e; label)])
        end
        for (i, r) in enumerate(I.steps)
            push!(summary, merge((; n, width=w, step=i), r))
        end
    end
    (; rows, summary)
end

"Experiment 3: the campaign case `n`, seed 42, control, followed without the hooks to `start` and with them to `until` (no extra cuts: the trajectory is the reference one)."
function event_window(n; seed=42, variant="control", start=1e8, until=1.35e8, ages=LONG_AGES)
    p = variant_planet(variant)
    c = physical_config(p, n; seed)
    run = device_run(
        MetalBackend(), physical_state(p, c), c; physical=p, dt=1.0, variant_steps(variant)...
    )
    t0 = time_ns()
    advance!(run, start, ages)
    warm = (time_ns() - t0) / 1e9
    L = device_balance!(run)
    I = interface_log!(run)
    t1 = time_ns()
    while run.time < until
        age = first(a for a in ages if a > run.time * (1 + 1e-12))
        device_step!(run; limit=age - run.time, hottest=false)
    end
    wall = (time_ns() - t1) / 1e9
    (; steps=merge_steps(L, I), profiles=I.profiles, warm, wall)
end

# Profiles at the first step at or after each age, and around the first
# step where the core eddy diffusivity leaves the floor.
function selected_profiles(
    window, label; ages=(1e8, 1.1e8, 1.2e8, 1.22e8, 1.23e8, 1.24e8, 1.25e8, 1.3e8)
)
    picks = Int[]
    for a in ages
        i = findfirst(s -> s.time >= a, window.steps)
        isnothing(i) || push!(picks, i)
    end
    on = findfirst(s -> s.core_eddy_m2s > 1e-6, window.steps)
    if !isnothing(on)
        append!(picks, [max(on - 1, 1), on])
    end
    rows = NamedTuple[]
    for i in sort!(unique(picks))
        append!(rows, [merge((; step=i), r) for r in profile_rows(window.profiles[i]; label)])
    end
    rows, on
end

if abspath(PROGRAM_FILE) == (@__FILE__) && length(ARGS) == 2 && ARGS[2] == "shells"
    # Short windows to 1.25e8 yr: where the core cells of the boundary faces sit.
    dir = ARGS[1]
    mkpath(dir)
    record = Dict{String,Any}("environment" => environment())
    for n in (32, 48, 64)
        w = event_window(n; until=1.25e8)
        write_table(joinpath(dir, "shells_$(n)_steps.csv"), w.steps)
        record["shells_$(n)"] = Dict(
            "steps" => length(w.steps), "warmup_seconds" => w.warm, "wall_seconds" => w.wall
        )
    end
    open(io -> TOML.print(io, record), joinpath(dir, "record.toml"), "w")
elseif abspath(PROGRAM_FILE) == @__FILE__
    dir = ARGS[1]
    mkpath(dir)
    env = environment()
    record = Dict{String,Any}("environment" => env)
    for (backend, F) in ((KernelAbstractions.CPU(), Float64), (MetalBackend(), Float32))
        local t = time_ns()
        rows = two_layer_sweep(; backend, eltype=F)
        write_table(joinpath(dir, "two_layer_$(F).csv"), rows)
        record["two_layer_$(F)_seconds"] = (time_ns() - t) / 1e9
    end
    started = time_ns()
    prof = layer_profiles()
    write_table(joinpath(dir, "layer_profiles.csv"), prof.rows)
    write_table(joinpath(dir, "layer_summary.csv"), prof.summary)
    record["layer_profiles_seconds"] = (time_ns() - started) / 1e9
    for n in (32, 48, 64)
        w = event_window(n)
        write_table(joinpath(dir, "event_$(n)_steps.csv"), w.steps)
        rows, on = selected_profiles(w, "$(n)")
        write_table(joinpath(dir, "event_$(n)_profiles.csv"), rows)
        record["event_$(n)"] = Dict(
            "steps" => length(w.steps),
            "warmup_seconds" => w.warm,
            "wall_seconds" => w.wall,
            "first_core_eddy_step" => something(on, 0),
            "first_core_eddy_years" => isnothing(on) ? 0.0 : w.steps[on].time,
        )
    end
    record["parameters"] = Dict(
        "seed" => 42,
        "variant" => "control",
        "event_start_years" => 1e8,
        "event_until_years" => 1.35e8,
        "ages" => LONG_AGES,
        "two_layer_eddies" => [FLOOR, 1e-6, 1e-3, 1e-1, 1.0, 10.0, 1e2, 1e3, 1e4, 1e5],
    )
    open(io -> TOML.print(io, record), joinpath(dir, "record.toml"), "w")
end

# Charts (SVG via `timeline_svg`).
lg(x) = log10(max(abs(Float64(x)), 1e-30))
tw(w) = log10(max(Float64(w) / 1e12, 1e-3))

"Experiment 1 chart: transfer against the imposed core diffusivity (first step)."
function two_layer_svg(csv, svg)
    d = read_table(csv)
    keep = findall(==(1.0), Float64.(d[:step]))
    E = lg.(d[:imposed_core_eddy_m2s][keep])
    col(k) = Float64.(d[k][keep])
    timeline_svg(
        svg,
        E,
        [
            (
                "coeficiente de face, log10(m²/s)",
                [
                    ("aritmética (modelo)", lg.(col(:arithmetic_coefficient_m2s)), "#d62728"),
                    ("harmônica", lg.(col(:harmonic_coefficient_m2s)), "#1f77b4"),
                ],
            ),
            (
                "núcleo → manto, log10(TW) (zerada = molecular)",
                [
                    ("efetivo (implícito, razão)", tw.(col(:core_out_W)), "#000000"),
                    ("instantâneo, aritmética", tw.(col(:arithmetic_total_W)), "#d62728"),
                    ("instantâneo, harmônica", tw.(col(:harmonic_total_W)), "#1f77b4"),
                    ("condução molecular", tw.(col(:molecular_W)), "#ff7f0e"),
                ],
            ),
        ];
        title="Duas camadas 16³ (CPU Float64), primeiro passo, contra a difusividade imposta no núcleo",
        unit="log10(m²/s)",
    )
end

"Experiment 3 chart: one grid's window."
function event_svg(csv, svg; title)
    d = read_table(csv)
    t = Float64.(d[:time])
    col(k) = Float64.(d[k])
    timeline_svg(
        svg,
        t,
        [
            ("fração líquida do núcleo", [("núcleo", col(:liquid_core), "#1f77b4")]),
            (
                "difusividade turbulenta, log10(m²/s)",
                [
                    ("média no núcleo", lg.(col(:core_eddy_m2s)), "#8c564b"),
                    ("células do núcleo nas faces", lg.(col(:boundary_core_eddy_m2s)), "#d62728"),
                    ("células do manto nas faces", lg.(col(:boundary_mantle_eddy_m2s)), "#2ca02c"),
                ],
            ),
            (
                "núcleo → manto, log10(TW)",
                [
                    ("efetivo (implícito, razão)", tw.(col(:core_out_W)), "#000000"),
                    ("instantâneo, aritmética", tw.(col(:arithmetic_total_W)), "#d62728"),
                    ("instantâneo, harmônica", tw.(col(:harmonic_total_W)), "#1f77b4"),
                    ("condução molecular (= zerada)", tw.(col(:molecular_W)), "#ff7f0e"),
                ],
            ),
        ];
        title,
    )
end

"Barrier campaign chart: control and core_barrier at each grid against age."
function barrier_svg(dir, svg; grids=(32, 48, 64), seed=42)
    colors = Dict(32 => "#1f77b4", 48 => "#d62728", 64 => "#2ca02c")
    cases = Dict(
        (n, v) => read_table(joinpath(dir, "cases", "$(n)_$(seed)_$(v).csv")) for n in grids,
        v in ("control", "core_barrier")
    )
    x = log10.(Float64.(cases[(first(grids), "control")][:years]))
    series(k; f=identity) = [
        (
            "$(n)³ $(v == "control" ? "controle" : "barreira")",
            f.(Float64.(cases[(n, v)][k])),
            colors[n] * (v == "control" ? "80" : ""),
        ) for n in grids, v in ("control", "core_barrier")
    ]
    timeline_svg(
        svg,
        x,
        [
            ("fração líquida do núcleo", vec(series(:liquid_core))),
            ("temperatura no limite núcleo–manto (K)", vec(series(:cmb_T))),
            ("temperatura média (K)", vec(series(:mean_T))),
            ("fluxo de calor na superfície, log10(TW)", vec(series(:heat_flow_TW; f=log10))),
        ];
        title="Semente 42: controle (claro) × barreira núcleo–manto (forte)",
        unit="log10(anos)",
    )
end

const YEAR_S = 3.15576e7

"""
    window_summary(steps) -> NamedTuple

Integrals over a ledger window (`*_steps.csv` of `balance_case`), weighted by
the step length: core–mantle transfer on each side and their cancellation,
molecular part, surface heat flow (conductive loss + heat pipe), final and
largest cumulative energy residual (over the surface heat), liquid core.
"""
function window_summary(d)
    dt = Float64.(d[:dt]) .* YEAR_S
    int(k) = sum(Float64.(d[k]) .* dt)
    out, into = int(:core_out_W), int(:mantle_in_W)
    # Surface heat flow = conductive loss + heat pipe (the campaign's heat_flow_TW).
    loss = int(:surface_loss_W) + int(:heat_pipe_W)
    span = sum(dt)
    flow = (Float64.(d[:surface_loss_W]) .+ Float64.(d[:heat_pipe_W])) ./ 1e12
    res = Float64.(d[:cumulative_residual_J])
    (;
        steps=length(dt),
        years=span / YEAR_S,
        core_out_J=out,
        mantle_in_J=into,
        cancellation=(out - into) / abs(out),
        core_conductive_J=int(:core_conductive_W),
        core_out_mean_TW=out / span / 1e12,
        surface_conductive_J=int(:surface_loss_W),
        heat_pipe_J=int(:heat_pipe_W),
        surface_J=loss,
        surface_mean_TW=loss / span / 1e12,
        surface_peak_TW=maximum(flow),
        core_out_peak_TW=maximum(Float64.(d[:core_out_W])) / 1e12,
        residual_final_J=res[end],
        residual_max_over_loss=maximum(abs, res) / loss,
        liquid_start=Float64(d[:liquid_core][1]),
        liquid_end=Float64(d[:liquid_core][end]),
    )
end

"Window chart: control and barrier, 1e8-3e8 yr, ledger quantities per step."
function window_svg(control, barrier, svg; title)
    c, b = read_table(control), read_table(barrier)
    # One shared axis: each variant on its own steps, drawn against time.
    t = sort!(unique(vcat(Float64.(c[:time]), Float64.(b[:time]))))
    on(d, k) = begin
        x, y = Float64.(d[:time]), Float64.(d[k])
        [y[clamp(searchsortedlast(x, s), 1, length(y))] for s in t]
    end
    cum(d) = begin
        dt = Float64.(d[:dt]) .* YEAR_S
        lost = cumsum((Float64.(d[:surface_loss_W]) .+ Float64.(d[:heat_pipe_W])) .* dt)
        Float64.(d[:cumulative_residual_J]) ./ max.(lost, 1.0)
    end
    rel(d) = begin
        x, y = Float64.(d[:time]), cum(d)
        [y[clamp(searchsortedlast(x, s), 1, length(y))] for s in t]
    end
    timeline_svg(
        svg,
        t,
        [
            (
                "fração líquida do núcleo",
                [
                    ("controle", on(c, :liquid_core), "#d62728"),
                    ("barreira", on(b, :liquid_core), "#1f77b4"),
                ],
            ),
            (
                "núcleo → manto efetivo, log10(TW) (por passo)",
                [
                    ("controle", tw.(on(c, :core_out_W)), "#d62728"),
                    ("barreira", tw.(on(b, :core_out_W)), "#1f77b4"),
                    ("molecular, barreira", tw.(on(b, :core_conductive_W)), "#ff7f0e"),
                ],
            ),
            (
                "fluxo na superfície (condutivo + heat pipe), log10(TW) (por passo)",
                [
                    ("controle", tw.(on(c, :surface_loss_W) .+ on(c, :heat_pipe_W)), "#d62728"),
                    ("barreira", tw.(on(b, :surface_loss_W) .+ on(b, :heat_pipe_W)), "#1f77b4"),
                ],
            ),
            (
                "resíduo de energia acumulado / calor perdido acumulado",
                [("controle", rel(c), "#d62728"), ("barreira", rel(b), "#1f77b4")],
            ),
        ];
        title,
    )
end
