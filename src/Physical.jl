# Physical calibration. SI planet properties are converted to the model's
# dimensionless fields: temperature in units of `temperature_scale`, pressure
# in units of ρ̄ g R (the hydrostatic unit of PG.shell_solution!), time in
# years. Values are order-of-magnitude literature choices for an Earth-like
# planet; each one is a parameter, not a validated result.

const SECONDS_PER_YEAR = 3.15576e7
const STEFAN_BOLTZMANN = 5.670374419e-8
const GRAVITATIONAL_CONSTANT = 6.6743e-11
const GAS_CONSTANT = 8.314462618

"Radioactive isotope: present-day heat production per kg of silicate and half-life."
struct Isotope
    name::String
    present_heat::Float64 # W/kg of bulk silicate
    half_life::Float64 # years
end

# Bulk silicate Earth: U 20 ppb, Th 80 ppb, K 240 ppm (≈ 20 TW today).
const EARTH_ISOTOPES = (
    Isotope("U238", 1.878e-12, 4.468e9),
    Isotope("U235", 8.08e-14, 7.038e8),
    Isotope("Th232", 2.112e-12, 1.405e10),
    Isotope("K40", 8.2e-13, 1.248e9),
)

"""
Volatile species dissolved in silicate. Initial mass fraction in the bulk
silicate, solid/melt partition coefficient and melt solubility
x = coefficient · p^exponent (p partial pressure in Pa, x mass fraction).
"""
struct Volatile
    name::String
    initial::Float64
    partition::Float64
    solubility::Float64
    exponent::Float64
end

# H₂O: ~3 present oceans in the bulk silicate; CO₂: ~150 bar if all degassed.
# Solubilities in basaltic melt as used in magma-ocean models (Lebrun et al. 2013).
const EARTH_VOLATILES = (
    Volatile("H2O", 1.0e-3, 0.01, 6.8e-8, 0.7),
    Volatile("CO2", 2.0e-4, 0.001, 4.4e-12, 1.0),
    # Nitrogen: ~2 ppm in the bulk silicate Earth, Henry's law in oxidized
    # melts (Libourel et al. 2003), partly kept as ammonium in solids.
    Volatile("N2", 2.0e-6, 0.01, 1.1e-12, 1.0),
)

"Partial pressure (Pa) of an atmospheric mass (kg) on the planet surface."
surface_pressure(p, mass) = mass * surface_gravity(p) / (4π * p.radius^2)

"""
Mass in the atmosphere when a volatile total `total` (kg) equilibrates with
`melt` kg of melt and `solid` kg of crystals (solubility law, partition).
"""
function degassed_mass(p, v::Volatile, total, melt, solid)
    total <= 0 && return 0.0
    capacity(x) = x * (melt + v.partition * solid)
    dissolved(A) = capacity(v.solubility * surface_pressure(p, A)^v.exponent)
    lo, hi = 0.0, total
    for _ in 1:200
        mid = (lo + hi) / 2
        mid + dissolved(mid) > total ? (hi = mid) : (lo = mid)
        hi - lo <= 1e-12 * total && break
    end
    (lo + hi) / 2
end

"""
Melting onset T(P) = solidus + slope·P below `knee` and `upper` slope above,
with a constant interval `width` between solidus and liquidus (K, K/Pa, Pa).
"""
Base.@kwdef struct PhysicalCurve
    solidus::Float64
    slope::Float64
    knee::Float64
    upper::Float64
    width::Float64
end

"""
SI properties of an Earth-like planet. Heat capacity is volumetric and
uniform (`mean_density * heat_capacity`): metal/silicate contrasts of heat
capacity are neglected. `emissivity` is an effective value standing in for
the blanketing of an atmosphere until the atmosphere is modeled.
"""
Base.@kwdef struct PhysicalPlanet
    radius::Float64 = 6.371e6
    mean_density::Float64 = 5514.0
    silicate_density::Float64 = 4400.0
    metal_mass_fraction::Float64 = 0.32
    density_ratio::Float64 = 2.1
    heat_capacity::Float64 = 1000.0
    latent_heat::Float64 = 4.0e5
    temperature_scale::Float64 = 1000.0
    surface_temperature::Float64 = 300.0
    emissivity::Float64 = 3.0e-4
    silicate_conductivity::Float64 = 4.0
    metal_conductivity::Float64 = 40.0
    expansivity::Float64 = 2.0e-5
    bulk_modulus::Float64 = 7.3e11 # gives P_center ≈ 364 GPa, ρ_center ≈ 2.4 ρ̄
    silicate_adiabat::Float64 = 7.0e-9 # K/Pa
    metal_adiabat::Float64 = 5.0e-9
    melt_viscosity::Float64 = 0.1
    liquid_metal_viscosity::Float64 = 6.0e-3
    solid_metal_viscosity::Float64 = 1.0e18
    solidus_viscosity::Float64 = 1.0e19 # solid silicate at its solidus
    homologous::Float64 = 15.0 # η = η_s exp(A (T_solidus(P)/T - 1))
    max_viscosity::Float64 = 1.0e25
    rheological_transition::Float64 = 0.4
    transition_width::Float64 = 0.1
    droplet_radius::Float64 = 0.01 # metal droplets settling through melt
    diapir_radius::Float64 = 5.0e4 # metal diapirs sinking through solid silicate
    potential_temperature::Float64 = 3500.0
    superheat::Float64 = 100.0
    age::Float64 = 4.5e9
    isotopes::Vector{Isotope} = collect(EARTH_ISOTOPES)
    silicate::PhysicalCurve = PhysicalCurve(;
        solidus=1400.0, slope=4.0e-8, knee=2.5e10, upper=1.58e-8, width=600.0
    )
    metal::PhysicalCurve = PhysicalCurve(;
        solidus=1300.0, slope=3.6e-8, knee=2.5e10, upper=1.05e-8, width=300.0
    )
    eddy_cap::Float64 = 1.0e3
    segregation_cap::Float64 = 0.5
    volatiles::Vector{Volatile} = collect(EARTH_VOLATILES)
    retained_melt::Float64 = 0.01 # porosity left behind by melt extraction
    fertility::Float64 = 0.2 # basaltic fraction a mantle source can yield
    grain_size::Float64 = 3.0e-3 # m, sets the permeability a² φ³ / 1000
    melt_buoyancy::Float64 = 400.0 # kg/m³, melt lighter than its residue
    magma_viscosity::Float64 = 1.0 # Pa s, percolating basaltic melt
    density_crossover::Float64 = 1.5e10 # Pa: deeper melts are denser than their residue
    outgassing::Float64 = 0.5 # fraction of extracted volatiles erupted at the surface
    climate::Union{Nothing,Climate} = Climate() # nothing: fixed surface, grey emissivity
    # Resolved solid convection: Darcy flow u = (ℓ²/η)(Δρ g - ∇p) as a Stokes
    # proxy, ℓ the `convection_length` (0 turns it off).
    convection_length::Float64 = 4.0e5 # m: plates move 2-5 cm/yr
    convection_viscosity::Float64 = 1.0e21 # Pa s floor: faster regions mix by eddies
    plate_viscosity::Float64 = 1.0e22 # Pa s, lithosphere weakened by water (mobile lid)
    plate_thickness::Float64 = 1.5e5 # m
    surface::Surface = Surface()
end

surface_gravity(p::PhysicalPlanet) = 4π / 3 * GRAVITATIONAL_CONSTANT * p.mean_density * p.radius
pressure_scale(p::PhysicalPlanet) = p.mean_density * surface_gravity(p) * p.radius
volumetric_heat_capacity(p::PhysicalPlanet) = p.mean_density * p.heat_capacity

"Metal volume fraction for the metal mass fraction and density ratio."
function metal_volume_fraction(p::PhysicalPlanet)
    x, D = p.metal_mass_fraction, p.density_ratio
    (x / D) / (x / D + 1 - x)
end

function physical_curve(c::PhysicalCurve, p::PhysicalPlanet)
    Ts, Ps = p.temperature_scale, pressure_scale(p)
    MeltCurve(
        c.solidus / Ts,
        (c.solidus + c.width) / Ts,
        c.slope * Ps / Ts,
        0.0,
        0.0,
        c.knee / Ps,
        c.upper * Ps / Ts,
    )
end

physical_melting(p::PhysicalPlanet) =
    MeltModel(physical_curve(p.metal, p), physical_curve(p.silicate, p))

physical_interior(p::PhysicalPlanet) = InteriorModel(;
    density_ratio=p.density_ratio,
    expansion=p.expansivity * p.temperature_scale,
    compressibility=pressure_scale(p) / p.bulk_modulus,
    volume_fraction=true,
)

"Isotopes as (initial power per model year, half-life in years) at formation."
function physical_isotopes(p::PhysicalPlanet)
    scale =
        p.silicate_density * SECONDS_PER_YEAR / (volumetric_heat_capacity(p) * p.temperature_scale)
    [(i.present_heat * exp2(p.age / i.half_life) * scale, i.half_life) for i in p.isotopes]
end

"Config of the dimensionless fields; transport coefficients are set per step by the device."
physical_config(p::PhysicalPlanet, resolution; seed=42, noise=0.01) = validate(
    Config(;
        resolution,
        seed,
        steps=1,
        snapshot_interval=1,
        initial_temperature=p.potential_temperature / p.temperature_scale,
        exterior_temperature=p.surface_temperature / p.temperature_scale,
        thermal_diffusion=0.0,
        boundary_cooling=0.0,
        metal_fraction=metal_volume_fraction(p),
        initial_noise=noise,
        solidus=p.silicate.solidus / p.temperature_scale,
        liquidus=(p.silicate.solidus + p.silicate.width) / p.temperature_scale,
        segregation=0.0,
        mixing=0.0,
        latent_heat=p.latent_heat / (p.heat_capacity * p.temperature_scale),
        mobility_floor=1.0,
    ),
)

"""
Undifferentiated initial state after accretion: the adiabat of
`potential_temperature`, raised where needed to `superheat` above the
silicate liquidus, so the whole planet starts molten.
"""
function physical_state(p::PhysicalPlanet, c::Config)
    s = initialize_volume(c)
    model = physical_interior(p)
    laws = physical_melting(p)
    Ts, Ps = p.temperature_scale, pressure_scale(p)
    for _ in 1:3
        f = interior_fields(s, c, model)
        for i in eachindex(s.mask)
            s.mask[i] || continue
            P = f.pressure[i]
            m = s.metal[i]
            gamma = ((1 - m) * p.silicate_adiabat + m * p.metal_adiabat) * Ps / Ts
            liquid = melt_onset(laws.silicate, P) + p.silicate.width / Ts + p.superheat / Ts
            s.temperature[i] = max(p.potential_temperature / Ts + gamma * P, liquid)
        end
    end
    s
end
