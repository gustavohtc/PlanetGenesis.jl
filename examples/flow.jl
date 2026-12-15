using PlanetGenesis
include("interior_context.jl")
include("melt_context.jl")
# Cell-centered velocities reconstructed from the two normal faces per axis.
function flow_frame(s, c, reference=nothing, interior=nothing, laws=nothing)
    n = c.resolution
    k = n ÷ 2 + 1
    melt = isnothing(laws) ? nothing : phase_fields(s, c, interior.fields.pressure, laws).bulk
    f = pressure_projection(s, c; reference, interior, melt)
    points = Tuple{Int,Int,Float64,Float64,Float64}[]
    for j in 1:n, i in 1:n
        I = CartesianIndex(i, j, k)
        s.mask[I] || continue
        u, v = ntuple(2) do d
            F = f.fluxes[d]
            J = I - PlanetGenesis.AXES3[d]
            (F[I] + (checkbounds(Bool, F, J) ? F[J] : 0.0)) / 2
        end
        push!(points, (i, j, s.temperature[I], u, v))
    end
    (; points, step=s.iteration, divergence=f.divergence)
end

function flow_view(dir)
    files = sort(filter(x -> endswith(x, ".jls"), readdir(joinpath(dir, "snapshots"); join=true)))
    c = load_config(joinpath(dir, "configuration.toml"))
    model, spin = interior_context(dir)
    laws = isfile(joinpath(dir, "melting.toml")) ? melt_context(dir) : nothing
    frames = map(files) do path
        ref = joinpath(dir, "reference", basename(path))
        s = load_snapshot(path)
        flow_frame(
            s,
            c,
            isfile(ref) ? load_snapshot(ref).temperature : nothing,
            background(s, c, model, spin),
            laws,
        )
    end
    mode = isdir(joinpath(dir, "reference")) ? "Referência condutiva" : "Modelo direto"
    isnothing(spin) || (mode = "Rotação em torno do eixo Z")
    n = c.resolution
    vmax = maximum(hypot(p[4], p[5]) for f in frames for p in f.points)
    open(joinpath(dir, "correntes.html"), "w") do io
        println(
            io,
            """<!doctype html><html lang="pt-BR"><meta charset="utf-8"><meta name="viewport" content="width=device-width">
 <title>Correntes térmicas</title><style>body{background:#0b1422;color:#e3eef7;max-width:720px;margin:auto;padding:24px;font:16px system-ui}svg,input{width:100%}p{line-height:1.6;color:#bacade}b{color:#7be2e0}input{accent-color:#6edbd8}</style>
 <b>PLANETGENESIS / FLUXO 3D</b><h1>Correntes no plano equatorial</h1><p>$mode</p>
 <label>Passo <output></output><input type="range" min="0" max="$(length(frames)-1)" value="$(length(frames)÷2)"></label>
 <svg viewBox="0 0 $(10n) $(10n)" role="img" aria-label="Corte XY com temperatura e vetores de velocidade">
 <defs><marker id="tip" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="3" markerHeight="3" orient="auto"><path d="M0 0 L10 5 L0 10Z" fill="#fff"/></marker></defs>""",
        )
        for f in frames
            println(io, "<g data-step='$(f.step)' style='display:none'>")
            for (i, j, t, u, v) in f.points
                level = clamp(
                    (t - c.exterior_temperature) /
                    (c.initial_temperature + c.initial_noise - c.exterior_temperature),
                    0,
                    1,
                )
                color = "hsl($(round(Int,235-225level)) 68% $(round(Int,22+27level))%)"
                println(
                    io,
                    "<rect x='$(10i-10)' y='$(10(n-j))' width='10.1' height='10.1' fill='$color'/>",
                )
            end
            for (i, j, t, u, v) in f.points
                iseven(i) && iseven(j) && hypot(u, v) > 0.02vmax || continue
                x, y = 10i - 5, 10(n - j) + 5
                dx, dy = round.((18u / vmax, -18v / vmax); digits=2)
                println(
                    io,
                    "<path d='M$x $y l$dx $dy' stroke='white' stroke-width='1.2' marker-end='url(#tip)'/>",
                )
            end
            println(io, "</g>")
        end
        println(
            io,
            """</svg>
 <p>Temperatura adimensional de $(c.exterior_temperature) (azul) a $(c.initial_temperature+c.initial_noise) (vermelho).
 As setas mostram a velocidade no plano XY em z = $(1/n) R, sem a componente vertical Z.
 A maior seta representa $(round(vmax,digits=4)) células por passo. Escala fixa entre quadros.
 Fluxos abaixo de 2% do máximo foram omitidos. Campo recalculado a partir de cada estado salvo.</p>
 <script>const groups=[...document.querySelectorAll('g[data-step]')],r=document.querySelector('input')
 r.oninput=()=>{groups.forEach((g,i)=>g.style.display=i===+r.value?'inline':'none');document.querySelector('output').value=groups[r.value].dataset.step};r.oninput()</script></html>""",
        )
    end
end
flow_view(only(ARGS))
