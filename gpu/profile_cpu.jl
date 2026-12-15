include("case.jl")
using Profile
function baseline(n)
    args, kw = scenario(n)
    step_melting!(args...; kw...)
    Profile.clear()
    @profile @time step_melting!(args...; kw...)
    Profile.print(; format=:flat, sortedby=:count, mincount=50, C=false)
end
baseline(64)
