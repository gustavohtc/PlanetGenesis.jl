using PlanetGenesis

function trial(seed, cooling, segregation)
    c = Config(; seed, boundary_cooling=cooling, segregation)
    s = initialize(c)
    initial = diagnostics(s)
    heat = thermal_content(s)
    loss = sum(step_with_balance!(s, c).loss for _ in 1:(c.steps))
    final = diagnostics(s)
    edge = s.mask .& (s.radius .>= 0.9)
    mobility = sum(liquid_fraction.(s.temperature[edge], Ref(c))) / count(edge)
    return (
        seed,
        cooling,
        segregation,
        initial.mean_metal_radius,
        final.mean_metal_radius,
        final.mean_temperature,
        mobility,
        final.metal_mass - initial.metal_mass,
        loss,
        thermal_content(s) - heat + loss,
    )
end

println(
    "seed,cooling,segregation,radius_initial,radius_final,temperature,edge_liquid,metal_error,heat_loss,heat_residual",
)
for seed in (42, 43, 44), cooling in (0.04, 0.16), segregation in (0.0, 0.20)
    println(join(trial(seed, cooling, segregation), ','))
end
