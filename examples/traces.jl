using PlanetGenesis, Base64
function run_traces(dir, control=nothing)
    ispath(dir) && error("Choose a new directory")
    mkpath(dir)
    source = if isnothing(control)
        "configurations/mobility.toml"
    else
        joinpath(control, "configuration.toml")
    end
    cp(source, joinpath(dir, "configuration.toml"))
    c = load_config(joinpath(dir, "configuration.toml"))
    s = initialize_volume(c)
    r = conduction_reference(c)
    traces = map(d -> TraceField(s; metal_ratio=d), (20.0, 1.0, 0.01))
    mass = count(s.mask) * 1e-6
    meanr(t) = sum(t.mass .* s.radius) / mass
    steps = Int[]
    data = UInt8[]
    open(joinpath(dir, "trace.csv"), "w") do io
        println(io, "iteration,r_metal,r_neutral,r_silicate,max_relative_error")
        for i in 0:(c.steps)
            if i > 0
                if isnothing(control)
                    step_traced!(s, c, traces...)
                else
                    step_referenced!(s, r, c, traces...)
                end
            end
            err = maximum(t -> abs(sum(t.mass) / mass - 1), traces)
            @assert err < 1e-9
            @assert all(t -> minimum(t.mass) >= 0, traces)
            @assert maximum(abs, traces[2].mass[s.mask] ./ 1e-6 .- 1) < 1e-7
            println(io, join((i, meanr.(traces)..., err), ','))
            if i % c.snapshot_interval == 0
                if !isnothing(control)
                    name = "state_" * lpad(i, 8, '0') * ".jls"
                    original = load_snapshot(joinpath(control, "snapshots", name))
                    @assert original.temperature == s.temperature && original.metal == s.metal
                end
                push!(steps, i)
                for t in traces
                    level = clamp.(t.mass ./ 4e-6, 0, 1)
                    append!(data, vec(ifelse.(s.mask, round.(UInt8, 254 .* level), 0xff)))
                end
                flush(io)
            end
        end
    end
    save_checkpoint(joinpath(dir, "final.jls"), s, c, traces...)
    if !isnothing(control)
        save_snapshot(joinpath(dir, "reference.jls"), r)
    end
    mode = isnothing(control) ? "direto" : "referência condutiva"
    template = read(joinpath(@__DIR__, "volume.html"), String)
    html = replace(
        template,
        "@DATA@" => base64encode(data),
        "@N@" => string(c.resolution),
        "@STEPS@" => string(steps),
        "@MAX@" => "4",
        "sel.selectedIndex?'1':'4'" => "'4'",
        "Temperatura</option>" => "Afinidade metálica</option>",
        "Fração metálica" => "Neutro",
        "Fração líquida" => "Afinidade por silicato",
        "Interior planetário" => "Traçadores · " * mode,
        "Passos e temperatura adimensionais." => "Razão sobre a concentração inicial, saturada em 4×.",
    )
    write(joinpath(dir, "tracadores.html"), replace(html, "sel.selectedIndex?'1':'4'" => "'4×'"))
end
run_traces(ARGS...)
