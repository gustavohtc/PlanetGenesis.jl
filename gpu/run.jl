using Metal
import KernelAbstractions
include("../examples/melting.jl")
length(ARGS) in 1:3 || error("usage: gpu/run.jl OUTPUT [resolution] [steps]")
Metal.functional() || error("Metal unavailable. Use examples/melting.jl for the CPU run.")
n = length(ARGS) > 1 ? parse(Int, ARGS[2]) : 64
steps = length(ARGS) > 2 ? parse(Int, ARGS[3]) : 120
steps > 0 || error("steps must be positive")
run_melting(ARGS[1], MetalBackend(); resolution=n, steps)
