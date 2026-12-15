"""
    device_run(backend, s, c, chains...; eltype=Float32, reference=false,
               advection=:upwind, decay_dt=1.0)

Copy a direct-model volume run to a KernelAbstractions `backend` and keep it
there. Every operator of `step_decaying!` runs as device kernels: conduction
with latent heat, Darcy projection (thermal and compositional buoyancy,
Jacobi-preconditioned conjugate gradients), conservative advection,
metal/silicate segregation, tracer exchange and radioactive decay. Only
scalars (conjugate-gradient dot products, the advection CFL) return to the
host each step. Use `device_fetch` to copy the state back.

`reference=true` evolves a conductive background sphere on the device, as in
`step_referenced!`. `advection=:limited` replaces first-order upwind by a
van Leer flux-limited second-order scheme. With `eltype=Float64` on the
KernelAbstractions CPU backend the result matches the host implementation;
Apple GPUs only support `Float32`.

Requires `using KernelAbstractions` (and `Metal` for Apple GPUs).
"""
function device_run end

"Advance a `device_run` by one step. Returns `(; substeps, pressure_iterations)`."
function device_step! end

"""
    device_fetch(run) -> (; state, tracers, reference)

Copy the device fields to a host `VolumeState` (Float64) and `TraceField`s,
in the order the chains first mention them.
"""
function device_fetch end
