const NEIGHBORS = ((1, 0), (-1, 0), (0, 1), (0, -1))

"Explicit diffusion in a disc with a fixed-temperature external reservoir."
function thermal_exchange!(s::PlanetState, c::Config)
    T, next, mask = s.temperature, s.scratch, s.mask
    loss = 0.0
    nx, ny = size(T)
    for j in 1:ny, i in 1:nx
        if !mask[i, j]
            next[i, j] = c.exterior_temperature
            continue
        end
        value = T[i, j]
        for (di, dj) in NEIGHBORS
            a, b = i + di, j + dj
            if 1 <= a <= nx && 1 <= b <= ny && mask[a, b]
                value += c.thermal_diffusion * (T[a, b] - T[i, j])
            else
                outward = c.boundary_cooling * (T[i, j] - c.exterior_temperature)
                loss += outward
                value -= outward
            end
        end
        next[i, j] = value
    end
    s.temperature, s.scratch = s.scratch, s.temperature
    return loss
end

"Dimensionless sensible heat with unit heat capacity per occupied cell."
thermal_content(s::Union{PlanetState,VolumeState}) = sum(@view s.temperature[s.mask])

"Advance one complete step and audit signed heat loss through exposed faces."
function step_with_balance!(s::Union{PlanetState,VolumeState}, c::Config)
    before = thermal_content(s, c)
    loss = advance!(s, c)
    after = thermal_content(s, c)
    return (; before, after, loss, residual=after - before + loss)
end

"Total enthalpy, including latent heat for the volume model."
thermal_content(s, c::Config) =
    if c.latent_heat == 0
        thermal_content(s)
    else
        sum(enthalpy(s.temperature[i], c) for i in eachindex(s.mask) if s.mask[i])
    end
