using PlanetGenesis

root = dirname(@__DIR__)
config_path = length(ARGS) >= 1 ? ARGS[1] : joinpath(root, "configurations", "prototype.toml")
out = length(ARGS) >= 2 ? abspath(ARGS[2]) : joinpath(root, "simulations", "prototype")
ispath(out) && error("Output already exists: $out. Choose a new output directory.")
c = load_config(config_path)
s = initialize(c)
mkpath(joinpath(out, "snapshots"))
cp(config_path, joinpath(out, "configuration.toml"))
open(joinpath(out, "metrics.csv"), "w") do io
    println(io, "iteration,metal_mass,silicate_mass,mean_temperature,mean_metal_radius")
    simulate!(
        s,
        c;
        callback=state -> begin
            if state.iteration % c.snapshot_interval == 0 || state.iteration == c.steps
                name = "state_" * lpad(string(state.iteration), 8, '0') * ".jls"
                save_snapshot(joinpath(out, "snapshots", name), state)
                println(io, join(values(diagnostics(state)), ','))
            end
        end,
    )
end
println("Saved history at: ", out)
