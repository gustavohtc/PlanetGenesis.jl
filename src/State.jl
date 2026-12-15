Base.@kwdef struct Config
    resolution::Int = 128
    seed::Int = 42
    steps::Int = 600
    snapshot_interval::Int = 10
    initial_temperature::Float64 = 1.0
    exterior_temperature::Float64 = 0.05
    thermal_diffusion::Float64 = 0.16
    boundary_cooling::Float64 = 0.16
    metal_fraction::Float64 = 0.30
    initial_noise::Float64 = 0.02
    solidus::Float64 = 0.35
    liquidus::Float64 = 0.65
    segregation::Float64 = 0.20
    mixing::Float64 = 0.01
    buoyancy::Float64 = 0.0
    compositional_buoyancy::Float64 = 0.0
    latent_heat::Float64 = 0.0
    mobility_floor::Float64 = 1.0
end

function validate(c::Config)
    0 < c.mobility_floor <= 1 || throw(ArgumentError("mobility_floor must be in (0,1]"))
    isfinite(c.latent_heat) && c.latent_heat >= 0 || throw(ArgumentError("invalid latent heat"))
    isfinite(c.buoyancy) && c.buoyancy >= 0 || throw(ArgumentError("invalid buoyancy"))
    isfinite(c.compositional_buoyancy) && c.compositional_buoyancy >= 0 ||
        throw(ArgumentError("invalid compositional buoyancy"))
    c.resolution >= 8 || throw(ArgumentError("resolution >= 8"))
    c.steps >= 0 && c.snapshot_interval > 0 || throw(ArgumentError("invalid step counts"))
    all(x -> isfinite(x) && 0 <= x <= 0.25, (c.thermal_diffusion, c.boundary_cooling)) ||
        throw(ArgumentError("thermal coefficients must lie in [0, 0.25]"))
    0 <= c.segregation && 0 <= c.mixing && c.segregation + c.mixing <= 0.25 ||
        throw(ArgumentError("segregation + mixing must lie in [0, 0.25]"))
    0 <= c.initial_noise <= min(c.metal_fraction, 1 - c.metal_fraction) ||
        throw(ArgumentError("composition and noise would violate bounds"))
    c.solidus < c.liquidus || throw(ArgumentError("solidus < liquidus"))
    all(isfinite, (c.initial_temperature, c.exterior_temperature, c.solidus, c.liquidus)) ||
        throw(ArgumentError("nonfinite temperature"))
    return c
end

load_config(path::AbstractString) =
    validate(Config(; (Symbol(k) => v for (k, v) in TOML.parsefile(path))...))

"Distance of each cell center from the disc center, in units of the disc radius."
disc_radius(n) = [hypot(2 * (i - 0.5) / n - 1, 2 * (j - 0.5) / n - 1) for i in 1:n, j in 1:n]

mutable struct PlanetState
    temperature::Matrix{Float64}
    metal::Matrix{Float64}
    mask::BitMatrix
    radius::Matrix{Float64}
    scratch::Matrix{Float64}
    iteration::Int
end

"True when either buoyancy source can drive flow."
flows(c::Config) = c.buoyancy > 0 || c.compositional_buoyancy > 0

@inline liquid_fraction(t, c::Config) = clamp((t - c.solidus) / (c.liquidus - c.solidus), 0.0, 1.0)

function initialize(c::Config=Config())
    c.compositional_buoyancy == 0 ||
        throw(ArgumentError("compositional buoyancy requires initialize_volume"))
    c.latent_heat == 0 || throw(ArgumentError("latent heat requires initialize_volume"))
    c.mobility_floor == 1 || throw(ArgumentError("variable mobility requires initialize_volume"))
    validate(c)
    n = c.resolution
    rng = MersenneTwister(c.seed)
    radius = disc_radius(n)
    mask = BitMatrix(radius .<= 1)
    temperature = fill(c.exterior_temperature, n, n)
    metal = zeros(n, n)
    for I in CartesianIndices(mask)
        if mask[I]
            temperature[I] = c.initial_temperature + c.initial_noise * (2 * rand(rng) - 1)
            metal[I] = c.metal_fraction + c.initial_noise * (2 * rand(rng) - 1)
        end
    end
    return PlanetState(temperature, metal, mask, radius, zeros(n, n), 0)
end

function diagnostics(s)
    n = count(s.mask)
    return (
        iteration=s.iteration,
        metal_mass=sum(s.metal),
        silicate_mass=n - sum(s.metal),
        mean_temperature=sum(s.temperature[s.mask]) / n,
        mean_metal_radius=sum(s.metal .* s.radius) / max(sum(s.metal), eps(Float64)),
    )
end
