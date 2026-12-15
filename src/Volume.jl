"Unit sphere sampled at cell centers. All quantities are dimensionless."
mutable struct VolumeState
    temperature::Array{Float64,3}
    metal::Array{Float64,3}
    mask::BitArray{3}
    radius::Array{Float64,3}
    scratch::Array{Float64,3}
    iteration::Int
end

const AXES3 = (CartesianIndex(1, 0, 0), CartesianIndex(0, 1, 0), CartesianIndex(0, 0, 1))
coord(i, n) = (2i - 1 - n) / n

"Distance of each cell center from the sphere center, in units of the sphere radius."
function sphere_radius(n)
    [sqrt(coord(i, n)^2 + coord(j, n)^2 + coord(k, n)^2) for i in 1:n, j in 1:n, k in 1:n]
end

function initialize_volume(c::Config)
    validate(c)
    max(c.thermal_diffusion, c.boundary_cooling, c.segregation + c.mixing) <= 1 / 6 ||
        throw(ArgumentError("3D coefficients must respect the six-face bound 1/6"))
    n = c.resolution
    rng = MersenneTwister(c.seed)
    r = sphere_radius(n)
    mask = r .<= 1
    T = fill(c.exterior_temperature, size(r))
    M = zero(T)
    for I in eachindex(T)
        mask[I] || continue
        T[I] = c.initial_temperature + c.initial_noise * (2rand(rng) - 1)
        M[I] = c.metal_fraction + c.initial_noise * (2rand(rng) - 1)
    end
    VolumeState(T, M, mask, r, zero(T), 0)
end

function hydrostatic_fields(s::VolumeState; surface_gravity=1.0, density=1.0)
    g, rho = Float64(surface_gravity), Float64(density)
    isfinite(g) && g >= 0 && isfinite(rho) && rho > 0 ||
        throw(ArgumentError("invalid gravity or density"))
    n = size(s.mask, 1)
    gx, gy, gz = ntuple(
        d -> [s.mask[I] ? -g * coord(I[d], n) : 0.0 for I in CartesianIndices(s.mask)], 3
    )
    pressure = 0.5 * rho * g .* max.(0, 1 .- s.radius .^ 2)
    (; gx, gy, gz, pressure)
end

function thermal_exchange!(s::VolumeState, c::Config)
    T, B = s.temperature, s.scratch
    loss = 0.0
    copyto!(B, T)
    if c.latent_heat > 0
        for i in eachindex(B)
            s.mask[i] && (B[i] = enthalpy(T[i], c))
        end
    end
    loss = conduct_faces!(B, T, s.mask, c)
    s.temperature, s.scratch = B, T
    c.latent_heat > 0 && convert_field!(s, c, temperature_from_enthalpy)
    loss
end

struct StepTooLarge <: Exception
    reason::String
end
Base.showerror(io::IO, e::StepTooLarge) = print(io, e.reason)

function segregation_step!(
    s::VolumeState, c::Config, tracers=(), interior=nothing; phases=nothing, energy=nothing
)
    M, B, T = s.metal, s.scratch, s.temperature
    copyto!(B, M)
    for trace in tracers
        prepare_trace!(trace, s, c)
    end
    n = size(T, 1)
    for I in CartesianIndices(M)
        s.mask[I] || continue
        for d in 1:3
            J = I + AXES3[d]
            checkbounds(Bool, M, J) && s.mask[J] || continue
            mobility = if isnothing(phases)
                min(liquid_fraction(T[I], c), liquid_fraction(T[J], c))
            else
                min(phases.bulk[I], phases.bulk[J])
            end
            gravity = (1 - 2I[d] / n) * gravity_scale(interior, I, J, d)
            c.mixing + c.segregation * abs(gravity) <= 1 / 6 ||
                throw(StepTooLarge("reduce segregation for local gravity"))
            donor = gravity > 0 ? M[I] * (1 - M[J]) : M[J] * (1 - M[I])
            q = mobility * (c.mixing * (M[I] - M[J]) + c.segregation * gravity * donor)
            if !isnothing(phases)
                src, dst = q > 0 ? (I, J) : (J, I)
                # Only liquid metal can migrate. Counterflow carries bulk silicate.
                q *= phases.metal[src]
                heat = q * (phases.hm[src] - phases.hs[dst])
                energy[I] -= heat
                energy[J] += heat
            end
            B[I] -= q
            B[J] += q
            for trace in tracers
                exchange_trace!(trace, I, J, q)
            end
        end
    end
    for trace in tracers
        trace.mass, trace.buffer = trace.buffer, trace.mass
    end
    s.metal, s.scratch = B, M
end

@inline enthalpy(t, c) = t + c.latent_heat * liquid_fraction(t, c)
@inline function temperature_from_enthalpy(h, c)
    h <= c.solidus && return h
    h >= c.liquidus + c.latent_heat && return h - c.latent_heat
    c.solidus + (h - c.solidus) / (1 + c.latent_heat / (c.liquidus - c.solidus))
end

function convert_field!(s, c, convert)
    for i in eachindex(s.mask)
        s.mask[i] && (s.temperature[i] = convert(s.temperature[i], c))
    end
end

function conduct_faces!(B, T, mask, c)
    loss = 0.0
    for I in CartesianIndices(T)
        mask[I] || continue
        for e in AXES3
            J = I + e
            if checkbounds(Bool, T, J) && mask[J]
                q = c.thermal_diffusion * (T[I] - T[J])
                B[I] -= q
                B[J] += q
            else
                q = c.boundary_cooling * (T[I] - c.exterior_temperature)
                B[I] -= q
                loss += q
            end
            J = I - e
            if !checkbounds(Bool, T, J) || !mask[J]
                q = c.boundary_cooling * (T[I] - c.exterior_temperature)
                B[I] -= q
                loss += q
            end
        end
    end
    loss
end
