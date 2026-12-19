"""
    device_run(backend, s, c, chains...; eltype=Float32, reference=false,
               interior=nothing, rotation=nothing, melting=nothing, radiogenic=nothing,
               dt=1.0, advection=:upwind, solver=:multigrid, conduction=:explicit)

Copy a volume run to a KernelAbstractions `backend` and keep it there. One
step covers every host model through optional processes:

| host step              | options                                                     |
|:-----------------------|:------------------------------------------------------------|
| `step_decaying!`       | `chains...`                                                 |
| `step_referenced!`     | `reference=true` (or a reference `VolumeState`)             |
| `step_radiogenic!`     | `reference`, `radiogenic=(; initial_power, half_life)`      |
| `step_interior!`       | `reference`, `interior=InteriorModel()`                     |
| `step_rotating!`       | `reference`, `interior`, `rotation=Rotation(...)`           |
| `step_melting!`        | `reference`, `interior`, `melting=MeltModel(...)`, rotation optional |

The reference sphere only conducts (`reference_mode=:conductive`) unless
another process is active, in which case it also segregates and receives the
radiogenic heat (`:segregating`), as in the host controls. Decay chains act on
the planet sphere in every mode; with `melting` their heat enters the
two-material energy and tracers partition with the silicate melt fraction.

Only scalars (dot products, the advection CFL, the 1D hydrostatic profile)
return to the host each step. `conduction=:implicit` uses backward Euler with
multigrid-preconditioned CG, so diffusive coefficients may exceed 1/6;
segregation is subcycled when its coefficients exceed the explicit bound.
`advection=:limited` replaces first-order upwind by a van Leer scheme. With
`eltype=Float64` on the KernelAbstractions CPU backend the result matches the
host implementation; Apple GPUs only support `Float32`.

Requires `using KernelAbstractions` (and `Metal` for Apple GPUs).
"""
function device_run end

"""
Advance a `device_run` by one step. Returns iteration counts: `substeps`,
`pressure_iterations`, `thermal_iterations`, `coriolis_iterations`,
`equilibrium_iterations` and `segregation_substeps`.
"""
function device_step! end

"""
    device_fetch(run) -> (; state, tracers, reference, time)

Copy the device fields to a host `VolumeState` (Float64) and `TraceField`s,
in the order the chains first mention them.
"""
function device_fetch end

"""
    Probe(; timing=true)

Instrumentation of a device run, operation by operation. It is off unless
attached with `device_probe!(run, probe)`; detach with
`device_probe!(run, nothing)`.

Each operation of the physical step is bracketed. Hooks `f(run, operation,
stage)` pushed to `probe.hooks` run with `stage = :before` and `:after`
(budgets can be taken there). With `timing`, the device is synchronized on
both sides and two times are kept per operation:

- `host`: until the operation returns: kernel launches, host work and the
  transfers it waits on;
- `wait`: the synchronization wait after it returned, i.e. device work still
  queued then. Device work overlaps the host time, so this is not the total
  device time of the operation.

Nested operations are named `parent.child`; the parent includes them.
`gap` collects device work queued outside any operation (hooks included).
`result` holds the value the operation returned while its `:after` hooks
run (`nothing` before), so a hook can read host-side results such as the
crust maps of the surface stages.
"""
mutable struct Probe
    timing::Bool
    hooks::Vector{Any}
    stack::Vector{Symbol}
    host::Dict{Symbol,Float64}
    wait::Dict{Symbol,Float64}
    calls::Dict{Symbol,Int}
    result::Any
end

Probe(; timing::Bool=true) = Probe(timing, Any[], Symbol[], Dict(), Dict(), Dict(), nothing)

"Clear the accumulated times (hooks and the timing switch stay)."
function probe_reset!(p::Probe)
    empty!(p.host)
    empty!(p.wait)
    empty!(p.calls)
    p
end

function probe_add!(p::Probe, key::Symbol, host::Real, wait::Real)
    p.host[key] = get(p.host, key, 0.0) + host
    p.wait[key] = get(p.wait, key, 0.0) + wait
    p.calls[key] = get(p.calls, key, 0) + 1
    p
end

"""
    probe_table(p) -> Vector of (; operation, calls, host_seconds, wait_seconds, seconds)

Accumulated times, top-level operations first, each followed by its children.
"""
function probe_table(p::Probe)
    keys_ = sort!(collect(keys(p.calls)); by=string)
    [
        (;
            operation=string(k),
            calls=p.calls[k],
            host_seconds=p.host[k],
            wait_seconds=p.wait[k],
            seconds=p.host[k] + p.wait[k],
        ) for k in keys_
    ]
end

"""
    device_probe!(run, probe::Union{Nothing,Probe})

Attach a `Probe` to a device run (or detach with `nothing`). Returns the probe.
"""
function device_probe! end

"""
    Ledger

Budgets of a physical device run, operation by operation (`device_balance!`).
For each operation key (`parent.child` for nested ones) and quantity:

- `change[key][quantity]`: accumulated change across the operation;
- `explained[key][quantity]`: the part accounted for by a known source or
  loss (surface loss, heat pipe, radiogenic heat, sunk crust, ...), or `NaN`
  where the operation groups processes whose terms are not separated (its
  `change` is then a joint balance);
- `calls[key]`: number of calls.

The residual of an operation is `change - explained`. Parents include their
children: step totals add top-level operations only. `steps` holds one
record per step (see `device_balance!`), and `exceed` the operations after
which the crust map first went above `max_crust`.
"""
mutable struct Ledger
    change::Dict{Symbol,Dict{Symbol,Float64}}
    explained::Dict{Symbol,Dict{Symbol,Float64}}
    calls::Dict{Symbol,Int}
    steps::Vector{Any}
    exceed::Dict{Symbol,Int}
    scratch::Dict{Symbol,Any}
end

Ledger() = Ledger(Dict(), Dict(), Dict(), Any[], Dict(), Dict())

"""
    balance_table(ledger) -> Vector of (; operation, level, quantity, calls, change, explained, residual, relative)

One row per operation and quantity with a budget, top-level operations
first. `level` is 1 for top-level operations (step totals add these only)
and 2 for their stages. `relative` is the residual over the quantity's total
when the ledger started (energy: over the heat lost at the surface; crust
and its inventory: over the crust produced so far).
`explained` and `residual` are `NaN` for joint balances.
"""
function balance_table(L::Ledger)
    start = get(L.scratch, :first, Dict{Symbol,Float64}())
    lost = abs(get(get(L.explained, :energy, Dict{Symbol,Float64}()), :energy, 0.0))
    produced = get(get(L.scratch, :start, Dict{Symbol,Float64}()), :crust_produced, 0.0)
    rows = NamedTuple[]
    keys_ = sort!(collect(keys(L.change)); by=k -> (occursin('.', string(k)), string(k)))
    for k in keys_, (q, e) in sort!(collect(get(L.explained, k, Dict{Symbol,Float64}())); by=first)
        haskey(L.change[k], q) || continue
        c = L.change[k][q]
        r = c - e
        reference = if q === :energy
            lost
        elseif q in (:crust, :crust_inventory)
            produced # the crust starts from nothing
        else
            abs(get(start, q, 0.0))
        end
        push!(
            rows,
            (;
                operation=string(k),
                level=occursin('.', string(k)) ? 2 : 1,
                quantity=string(q),
                calls=L.calls[k],
                change=c,
                explained=e,
                residual=r,
                relative=reference > 0 ? r / reference : NaN,
            ),
        )
    end
    rows
end

"""
    device_balance!(run) -> Ledger

Attach budget hooks to a physical device run (creating an untimed `Probe`
if none is attached) and return the `Ledger` they fill. Each operation is
measured before and after on the host, in Float64:

- `energy`, `energy_core`, `energy_mantle` (J): two-material energy, split by
  the cells with metal above one half at the start of the operation;
- `metal`, `silicate` (m³);
- per volatile species `X`: `X_mantle`, `X_atmosphere`, `X_crust`,
  `X_escaped` and their sum `X` (kg; escape is a loss, kept as a reservoir);
- `crust` (m³ of the map), `crust_produced` (cumulative extraction),
  `crust_sunk` (subducted and delaminated) and `crust_inventory` =
  `crust + crust_sunk - crust_produced`;
- `fertile` (m³ of basalt the mantle can still yield) and `basalt` =
  `fertile + crust`.

Every step is measured; the measurement itself never changes the state.
The core–mantle transfer of the conduction stage is computed from the face
weights and the solved temperatures, once as the core loses it and once as
the mantle gains it (`steps[i].core_out_W` and `steps[i].mantle_in_W`), with
the molecular conduction alone (`core_conductive_W`) and the mean eddy
diffusivity of the core (`core_eddy_m2s`, m²/s). The step records also hold
the energy changes of core and mantle in the conduction stage
(`conduct_core_W`, `conduct_mantle_W`), the surface loss, heat pipe,
radiogenic and segregation power (W), the liquid fraction of the core and the
step's energy residual (`residual_J`).
"""
function device_balance! end

"""
    InterfaceLog

Records of `interface_log!`: `steps` holds one summary per step and
`profiles` the shell profile the mixing length used in that step.
"""
mutable struct InterfaceLog
    steps::Vector{Any}
    profiles::Vector{Any}
    scratch::Dict{Symbol,Any}
end

InterfaceLog() = InterfaceLog(Any[], Any[], Dict())

"""
    interface_log!(run; threshold=0.5) -> InterfaceLog

Read-only diagnostics of the core–mantle interface of a physical device run
(cells with metal above `threshold` are the core), through the probe hooks.
Each step records:

- `profiles[i]`: the shell means (`t` potential temperature, `e` log
  viscosity, `f` gravity factor, `m` metal), the layer boundaries (`edges`,
  where the shell-mean metal crosses 1/2, plus the surface) and, per shell
  interface, the mixing length, the viscous and inertial limits, whether the
  flow is resolved there and the interface diffusivity (m²/s), exactly as the
  step computes them; `previous` is the relaxed per-shell value it starts from;
- `steps[i]`: over the core–mantle faces, the molecular flux and, for three
  face rules of the eddy diffusivity (`arithmetic`, the model's mean;
  `harmonic`; `zero` across the boundary), the mean face coefficient
  (`_coefficient_m2s`), the coefficient after the per-step cap
  (`_capped_m2s`), and the eddy flux split into its temperature
  (`_eddy_W`) and adiabatic (`_adiabatic_W`) terms and the total (W, out of
  the core). These are **instantaneous** explicit estimates from the state
  the conduction stage starts with: the implicit solve changes the gradient
  during the step, so the effective flux (the ledger's `core_out_W`) differs.
  Also the mean eddy diffusivity of the core and of both sides of the faces,
  the inner layer boundaries and the largest interface diffusivity inside
  the metal-rich shells with its mixing length, and the shells of the core
  cells on the boundary faces (`boundary_shells`, `boundary_shell_eddy_m2s`,
  `edge_shell`, `deep_boundary_fraction`: faces whose core cell lies below
  the shell under the outermost inner edge).
"""
function interface_log! end

"""
    CrustLog

Records of `crust_log!`: `steps` holds one summary per step, `operations`
one row per surface stage and step, `maps` the crust maps of selected events.
"""
mutable struct CrustLog
    steps::Vector{Any}
    operations::Vector{Any}
    maps::Dict{String,Any}
    scratch::Dict{Symbol,Any}
end

CrustLog() = CrustLog(Any[], Any[], Dict{String,Any}(), Dict{Symbol,Any}())

"""
    crust_log!(run; replay_every=1, safety=100_000, stagnation=1000, snapshot_ages=()) -> CrustLog

Read-only diagnostics of the crust map of a physical device run through the
surface stages (`advect`, `subduct`, `collapse`, `erode`, `denude`), from the
values the stages return (probe hooks). Per stage and step (`operations`):
largest thickness, the excess above `max_crust` before and after (`raw`,
what `stranded` sums, and `tolerant`, above `max_crust * 1e-9`, which the
:relax collapse still moves; see [`crust_excess`](@ref)), the excess the stage
added and removed pixel by pixel, the total and felsic volumes and the room
below the limit. The collapse also gives its passes and stop reason; when it
leaves an excess above the tolerance, every `replay_every`-th such step
replays the same input map with [`collapse_replay`](@ref) (:relax up to
`safety` passes with stagnation detection over `stagnation` passes, and
:sweep). `steps` summarizes each step and `maps` keeps the maps after every
stage of the first and the largest event after the collapse and after the
erosion, and also, for each of `snapshot_ages` (years), the maps of the first
step that reaches it (`"age_<years>"`). The collapse rows also carry the
distance from the input excess to room ([`crust_distance`](@ref)).
`scratch[:seconds]` is the time spent in the hooks. `replay_every`
and `safety` must be positive and `stagnation` non-negative (checked before
the hook is installed).
"""
function crust_log! end
