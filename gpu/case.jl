using PlanetGenesis, TOML
include("../examples/melt_context.jl")
const settings = joinpath(@__DIR__, "..", "configurations")
function scenario(n)
    params = TOML.parsefile(joinpath(settings, "cooling.toml"))
    params["resolution"] = n
    c = Config(; (Symbol(k) => v for (k, v) in params)...)
    model = InteriorModel(;
        (Symbol(k) => v for (k, v) in TOML.parsefile(joinpath(settings, "interior.toml")))...
    )
    h = TOML.parsefile(joinpath(settings, "radiogenic.toml"))
    spin = TOML.parsefile(joinpath(settings, "rotation.toml"))
    s = initialize_volume(c)
    r = conduction_reference(c)
    laws = melt_context(settings)
    rotation = initialize_rotation(s, c, model; omega=spin["omega"], drag_time=spin["drag_time"])
    (s, r, c, model, rotation, laws), (; initial_power=h["initial_power"], half_life=h["half_life"])
end
