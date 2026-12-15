"""
Dimensionless material parameters for a fixed-mass, fixed-radius sphere. The
metal field is a mass fraction (additive specific volumes) by default, or a
volume fraction (additive densities) with `volume_fraction=true`.
"""
Base.@kwdef struct InteriorModel
    density_ratio::Float64 = 2.0
    expansion::Float64 = 0.03
    compressibility::Float64 = 0.1
    volume_fraction::Bool = false
end

@inline function uncompressed_density(model, t, m, t0)
    D = model.density_ratio
    mix = model.volume_fraction ? 1 - m + m * D : 1 / (1 - m + m / D)
    exp(-model.expansion * (t - t0)) * mix
end

# Shell gravitational acceleration g(r)=a*r+b/r², with G M(R)/R² = 1.
function shell_solution!(p, g, rho, omega2=0.0)
    n = length(rho)
    mass = 0.0
    g[1] = 0.0
    for k in 1:n
        mass += rho[k] * ((k / n)^3 - ((k - 1) / n)^3)
        g[k + 1] = mass / (k / n)^2
    end
    p[end] = 0.0
    for k in n:-1:1
        lo, hi = (k - 1) / n, k / n
        a = rho[k]
        b = lo^2 * (g[k] - a * lo)
        p[k] =
            p[k + 1] +
            a * ((a - 2omega2 / 3) * (hi^2 - lo^2) / 2 + (lo == 0 ? 0.0 : b * (1 / lo - 1 / hi)))
    end
end

"Radially averaged self-gravity and hydrostatic pressure with local density."
function interior_fields(s::VolumeState, c::Config, model=InteriorModel(); omega2=0.0)
    solve_interior(s, c, model, omega2, nothing, interior_buffers(s)).fields
end

function interior_buffers(s)
    (;
        density=zero(s.radius),
        pressure=zero(s.radius),
        gravity=zero(s.radius),
        factor=zero(s.radius),
    )
end

# Centrifugal corrections are constant within each shell. Integrate the
# uncompressed axial moments once; iterate only over the radial profile.
function solve_interior(s, c, model, omega2, momentum, buffers)
    (; density, pressure, gravity, factor) = buffers
    D, alpha, beta = model.density_ratio, model.expansion, model.compressibility
    all(isfinite, (D, alpha, beta)) && D >= 1 && alpha >= 0 && beta >= 0 ||
        throw(ArgumentError("invalid interior parameters"))
    n = size(s.mask, 1) ÷ 2
    rho = zeros(n)
    base = zeros(n)
    counts = zeros(Int, n)
    moments = zeros(n)
    width = size(s.radius, 1)
    indices = CartesianIndices(s.mask)
    shell(r) = min(n, 1 + floor(Int, r * n))
    for i in eachindex(s.mask)
        s.mask[i] || continue
        k = shell(s.radius[i])
        # Additive specific volumes, with metal expressed as mass fraction.
        d = uncompressed_density(model, s.temperature[i], s.metal[i], c.initial_temperature)
        isfinite(d) && d > 0 || error("invalid local density")
        density[i] = d
        base[k] += d
        counts[k] += 1
        if !isnothing(momentum)
            I = indices[i]
            moments[k] += d * (coord(I[1], width)^2 + coord(I[2], width)^2)
        end
    end
    all(>(0), counts) || error("empty radial shell")
    base ./= counts
    omega = isnothing(momentum) ? sqrt(omega2) : momentum / 0.4
    inertia = 0.0
    p = zeros(n + 1)
    old = similar(p)
    g = similar(p)
    it = 0
    profile_iterations = 0
    while true
        profile_iterations += 1
        profile_iterations <= 20 || error("spin and density failed to converge")
        0 <= omega2 < 1 || throw(ArgumentError("invalid centrifugal acceleration"))
        it = hydrostatic_profile!(rho, base, beta, omega2, p, g, old)
        isnothing(momentum) && break
        inertia =
            sum(moments[k] * rho[k] / base[k] for k in 1:n) / sum(counts[k] * rho[k] for k in 1:n)
        next = momentum / inertia
        abs(next - omega) < 1e-12 && break
        omega = next
        omega2 = omega^2
    end
    for i in eachindex(s.mask)
        s.mask[i] || continue
        r = s.radius[i]
        k = shell(r)
        a = rho[k]
        lo, hi = (k - 1) / n, k / n
        b = lo^2 * (g[k] - a * lo)
        density[i] *= a / base[k]
        factor[i] = a + (r == 0 ? 0.0 : b / r^3)
        gravity[i] = r * factor[i]
        pressure[i] =
            p[k + 1] +
            a * ((a - 2omega2 / 3) * (hi^2 - r^2) / 2 + (r == 0 ? 0.0 : b * (1 / r - 1 / hi)))
    end
    fields = (;
        density,
        gravity,
        pressure,
        factor,
        shell_density=rho,
        edge_pressure=p,
        edge_gravity=g,
        iterations=it,
    )
    (; fields, inertia)
end

function hydrostatic_profile!(rho, base, beta, omega2, p, g, old)
    n = length(rho)
    fill!(p, 0.0)
    it = 0
    while true
        it += 1
        it <= 80 || error("hydrostatic iteration failed")
        copyto!(old, p)
        mass = 0.0
        for k in 1:n
            rho[k] = base[k] * exp(beta * (old[k] + old[k + 1]) / 2)
            mass += rho[k] * ((k / n)^3 - ((k - 1) / n)^3)
        end
        isfinite(mass) && mass > 0 || error("invalid integrated mass")
        rho ./= mass
        shell_solution!(p, g, rho, omega2)
        maximum(abs, p - old) < 1e-11 && break
    end
    it
end

@inline gravity_scale(::Nothing, I, J, d) = 1.0
@inline gravity_scale(field, I, J, d) = (field.factor[I] + field.factor[J]) / 2

"Coupled step with common hydrostatic background and independent conductive control."
function step_interior!(
    s::VolumeState,
    r::VolumeState,
    c::Config,
    model=InteriorModel();
    initial_power=0.0,
    half_life=1200.0,
    backend=CPU(),
)
    s !== r && s.iteration == r.iteration && s.mask == r.mask ||
        throw(ArgumentError("invalid reference"))
    q = radiogenic_power(initial_power, half_life, s.iteration)
    loss = thermal_exchange!(s, c)
    thermal_exchange!(r, c)
    f = interior_fields(s, c, model)
    proj = pressure_projection(s, c; reference=r.temperature, interior=f, backend)
    convect!(s, c, (), proj.fluxes)
    segregation_step!(s, c, (), f)
    segregation_step!(r, c, (), interior_fields(r, c, model))
    heat = deposit_heat!(s, c, q)
    deposit_heat!(r, c, q)
    s.iteration += 1
    r.iteration += 1
    (; loss, radioactive=heat, divergence=proj.divergence)
end
