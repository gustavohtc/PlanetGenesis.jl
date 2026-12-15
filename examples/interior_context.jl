using TOML
function interior_context(dir)
    file = joinpath(dir, "interior.toml")
    isfile(file) || return (nothing, nothing)
    model = InteriorModel(; (Symbol(k) => v for (k, v) in TOML.parsefile(file))...)
    spinfile = joinpath(dir, "spin.toml")
    isfile(spinfile) || return (model, nothing)
    params = TOML.parsefile(spinfile)
    (model, Rotation(params["momentum"], params["drag_time"]))
end

function background(s, c, model, spin)
    isnothing(model) && return nothing
    isnothing(spin) ? interior_fields(s, c, model) : rotating_interior(s, c, model, spin)
end
