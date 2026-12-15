using PlanetGenesis

function compare()
    path = joinpath(@__DIR__, "..", "configurations", "convection.toml")
    c = load_config(path)
    control = Config(; (k => getfield(c, k) for k in fieldnames(Config) if k != :buoyancy)...)
    a, b = initialize(control), initialize(c)
    h, m = thermal_content(b), sum(b.metal)
    loss = 0.0
    println("step,T_control,T_convection,max_face_flux,metal_error,heat_residual")
    for i in 0:(c.steps)
        if i % c.snapshot_interval == 0
            peak = maximum(F -> maximum(abs, F), convection_fluxes(b, c))
            println(
                join(
                    (
                        i,
                        diagnostics(a).mean_temperature,
                        diagnostics(b).mean_temperature,
                        peak,
                        sum(b.metal) - m,
                        thermal_content(b) - h + loss,
                    ),
                    ',',
                ),
            )
        end
        i == c.steps && break
        step!(a, control)
        loss += step_with_balance!(b, c).loss
    end
end

compare()
