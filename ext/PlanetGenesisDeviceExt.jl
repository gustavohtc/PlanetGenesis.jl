module PlanetGenesisDeviceExt
# Device-resident direct volume model: one step with optional processes
# (conductive or segregating reference, self-gravity, rotation, two-material
# melting, radiogenic heat, tracers and decay chains). The host step_*!
# functions remain the reference implementation for tests.

import PlanetGenesis as PG
using PlanetGenesis: Config, VolumeState, DecayChain, TraceField
import KernelAbstractions as KA
using KernelAbstractions: @kernel, @index

include("device/kernels.jl")
include("device/multigrid.jl")
include("device/run.jl")
include("device/probe.jl")
include("device/physical.jl")
include("device/volatiles.jl")
include("device/tectonics.jl")
include("device/balance.jl")
include("device/interface.jl")
include("device/crust.jl")

end
