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
