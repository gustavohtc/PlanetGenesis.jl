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
"""
mutable struct Probe
    timing::Bool
    hooks::Vector{Any}
    stack::Vector{Symbol}
    host::Dict{Symbol,Float64}
    wait::Dict{Symbol,Float64}
    calls::Dict{Symbol,Int}
end

Probe(; timing::Bool=true) = Probe(timing, Any[], Symbol[], Dict(), Dict(), Dict())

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
