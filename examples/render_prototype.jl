using PlanetGenesis, GLMakie

root = dirname(@__DIR__)
out = length(ARGS) >= 1 ? abspath(ARGS[1]) : joinpath(root, "simulations", "prototype")
c = load_config(joinpath(out, "configuration.toml"))
files = sort(filter(p -> endswith(p, ".jls"), readdir(joinpath(out, "snapshots"); join=true)))
isempty(files) && error("No snapshots found")
s = load_snapshot(first(files))
masked(a, s) = ifelse.(s.mask, a, NaN)
thermal = Observable(masked(s.temperature, s))
metal = Observable(masked(s.metal, s))
phase = Observable(masked(liquid_fraction.(s.temperature, Ref(c)), s))
heading = Observable("Iteration $(s.iteration) | dimensionless prototype")
fig = Figure(; size=(1440, 560))
Label(fig[0, 1:3], heading; fontsize=22)
for (i, (title, data, palette, limits)) in enumerate((
    (
        "Temperature",
        thermal,
        :inferno,
        (c.exterior_temperature, c.initial_temperature + c.initial_noise),
    ),
    ("Metal fraction", metal, :viridis, (0, 1)),
    ("Liquid fraction", phase, :thermal, (0, 1)),
))
    ax = Axis(fig[1, i]; title, aspect=DataAspect())
    h = heatmap!(ax, data; colormap=palette, colorrange=limits, nan_color=:transparent)
    hidedecorations!(ax)
    Colorbar(fig[2, i], h; vertical=false)
end
function update_frame(path)
    state = load_snapshot(path)
    thermal[] = masked(state.temperature, state)
    metal[] = masked(state.metal, state)
    phase[] = masked(liquid_fraction.(state.temperature, Ref(c)), state)
    heading[] = "Iteration $(state.iteration) | dimensionless prototype"
end
video = joinpath(out, "evolution.mp4")
record(fig, video, files; framerate=12) do path
    update_frame(path)
end
save(joinpath(out, "final.png"), fig)
println("Video: ", video)
