using TOML
function melt_context(dir)
    cfg = TOML.parsefile(joinpath(dir, "melting.toml"))
    curve(a) = MeltCurve(a["solidus"], a["liquidus"], a["slope"], a["depression"], a["solute"])
    MeltModel(curve(cfg["metal"]), curve(cfg["silicate"]))
end
