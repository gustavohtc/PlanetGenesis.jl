using PlanetGenesis

function sphere(n)
    c = Config(; resolution=n, segregation=0, initial_noise=0, buoyancy=4)
    s = initialize_volume(c)
    for I in CartesianIndices(s.mask)
        s.mask[I] && (s.temperature[I] += PlanetGenesis.coord(I[3], n) / 4)
    end
    f = pressure_projection(s, c)
    err = zeros(2)
    ref = zeros(2)
    for I in CartesianIndices(s.mask), d in 1:3
        J = I + PlanetGenesis.AXES3[d]
        s.mask[I] && checkbounds(Bool, s.mask, J) && s.mask[J] || continue
        x = ntuple(k -> PlanetGenesis.coord(I[k], n) + (k == d) / n, 3)
        r2 = sum(abs2, x)
        exact = (x[3] * x[d] + (d == 3) * (1 - 2r2)) / 5
        j = r2 < 0.81 ? 1 : 2
        err[j] += (f.fluxes[d][I] - exact)^2
        ref[j] += exact^2
    end
    (;
        n,
        global_error=sqrt(sum(err) / sum(ref)),
        core=sqrt(err[1] / ref[1]),
        rim=sqrt(err[2] / ref[2]),
        divergence=f.divergence,
    )
end

function timestep(n, factor, base_steps)
    c = Config(;
        resolution=n,
        thermal_diffusion=0.12 / factor,
        boundary_cooling=0.12 / factor,
        mixing=0.01 / factor,
        segregation=0.08 / factor,
        buoyancy=2 / factor,
        latent_heat=0.3,
    )
    s = initialize_volume(c)
    h = thermal_content(s, c)
    loss = sum(step_with_balance!(s, c).loss for _ in 1:(factor * base_steps))
    d = diagnostics(s)
    (;
        n,
        factor,
        base_steps,
        temperature=d.mean_temperature,
        metal_radius=d.mean_metal_radius,
        liquid=sum(liquid_fraction.(s.temperature[s.mask], Ref(c))) / count(s.mask),
        residual=abs(thermal_content(s, c) - h + loss) / h,
    )
end

function record(path, rows)
    open(path, "w") do io
        for (i, row) in enumerate(rows)
            i == 1 && println(io, join(keys(row), ','))
            println(io, join(values(row), ','))
            flush(io)
        end
    end
end
dir = only(ARGS)
ispath(dir) && error("Choose a new directory")
mkpath(dir)
record(joinpath(dir, "sphere.csv"), (sphere(n) for n in (16, 32, 64, 96, 128)))
record(
    joinpath(dir, "timestep.csv"),
    (timestep(n, f, steps) for (n, steps) in ((32, 60), (64, 240)) for f in (1, 2, 4)),
)
