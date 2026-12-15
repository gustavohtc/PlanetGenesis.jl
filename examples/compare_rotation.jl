using PlanetGenesis
include("interior_context.jl")

function section(dir, name, c, model, spin)
    s = load_snapshot(joinpath(dir, "snapshots", name))
    r = load_snapshot(joinpath(dir, "reference", name))
    interior = background(s, c, model, spin)
    f = isnothing(spin) ? interior : interior.fields
    omega = isnothing(spin) ? 0.0 : interior.omega
    inertia = isnothing(spin) ? PlanetGenesis.axial_inertia(f.density) : interior.inertia
    u = pressure_projection(s, c; reference=r.temperature, interior).fluxes
    n = c.resolution
    k = n ÷ 2 + 1
    cells = String[]
    for j in 1:n, i in 1:n
        I = CartesianIndex(i, j, k)
        s.mask[I] || continue
        v = ntuple(2) do d
            J = I - PlanetGenesis.AXES3[d]
            (u[d][I] + (checkbounds(Bool, s.mask, J) ? u[d][J] : 0.0)) / 2
        end
        values = (
            i - 1, n - j, s.temperature[I], s.metal[I], s.temperature[I] - r.temperature[I], v...
        )
        push!(cells, "[" * join(round.(values; digits=9), ",") * "]")
    end
    "[" *
    join((s.iteration, omega, inertia, 1 - omega^2, f.edge_pressure[1]), ",") *
    ",[" *
    join(cells, ",") *
    "]]"
end

function compare(control, rotating)
    c = load_config(joinpath(rotating, "configuration.toml"))
    c == load_config(joinpath(control, "configuration.toml")) ||
        error("different initial conditions")
    for name in ("radiogenic.toml", "interior.toml")
        TOML.parsefile(joinpath(control, name)) == TOML.parsefile(joinpath(rotating, name)) ||
            error("parameter mismatch")
    end
    model, spin = interior_context(rotating)
    frames = String[]
    for i in 0:(c.snapshot_interval):(c.steps)
        name = "state_" * lpad(i, 8, '0') * ".jls"
        a = section(control, name, c, model, nothing)
        b = section(rotating, name, c, model, spin)
        push!(frames, "[" * a * "," * b * "]")
    end
    html = read(joinpath(@__DIR__, "rotation.html"), String)
    write(
        joinpath(rotating, "rotacao.html"),
        replace(html, "@FRAMES@" => "[" * join(frames, ",") * "]", "@N@" => string(c.resolution)),
    )
end
compare(ARGS...)
