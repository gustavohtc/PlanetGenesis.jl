module PlanetGenesis

using CRC32c, Random, Serialization, TOML

export device_run,
    device_step!,
    device_fetch,
    device_probe!,
    Probe,
    probe_table,
    probe_reset!,
    device_balance!,
    Ledger,
    balance_table,
    interface_log!,
    InterfaceLog,
    crust_log!,
    CrustLog
export PhysicalPlanet, PhysicalCurve, Isotope, physical_config, physical_state
export physical_melting, physical_interior, physical_isotopes, pressure_scale, surface_gravity
export Climate, faint_sun, saturation_pressure, outgoing, surface_temperature, water_split
export weathering_rate, recycling_rate, xuv_flux, escape_rate
export accretion_field, accretion_weight, surface_weights
export Surface,
    map_areas,
    map_divergence,
    advect_crust,
    isostatic_elevation,
    sea_level,
    erode,
    differentiate,
    collapse,
    collapse_replay,
    crust_excess,
    crust_capacity,
    crust_coverage,
    crust_distance,
    smooth_map,
    regassing_rate,
    subduct,
    denude
export metal_volume_fraction, SECONDS_PER_YEAR, Volatile, surface_pressure, degassed_mass
export snapshot_name, snapshot_files, migrate_legacy, StorageError
export save_checkpoint, load_checkpoint, TraceField, step_traced!
export DecayChain, decay!, step_decaying!, heterogeneity, field_correlation
export partition_trace, ReactionNetwork, react
export TimePolicy, ModelClock, model_time, advance_to!, save_timed_checkpoint, load_timed_checkpoint
export CPU, MeltCurve, MeltModel, phase_split, phase_fields, phase_energy, step_melting!
export Rotation, initialize_rotation, rotating_interior, step_rotating!
export InteriorModel, interior_fields, step_interior!
export Heating, heating_step!, step_radiogenic!
export conduction_reference, step_referenced!
export pressure_projection,
    VolumeState,
    initialize_volume,
    Config,
    PlanetState,
    initialize,
    step!,
    simulate!,
    load_config,
    save_snapshot,
    load_snapshot,
    diagnostics,
    liquid_fraction,
    hydrostatic_fields,
    thermal_content,
    step_with_balance!,
    convection_fluxes

include("State.jl")
include("Volume.jl")
include("Thermal.jl")
include("Hydrostatic.jl")
include("Transport.jl")
include("Convection.jl")
include("Pressure.jl")
include("Chemistry.jl")
include("Tracers.jl")
include("Reference.jl")
include("Decay.jl")
include("Heterogeneity.jl")
include("Heating.jl")
include("SelfGravity.jl")
include("Rotation.jl")
include("Melting.jl")
include("Climate.jl")
include("Tectonics.jl")
include("Physical.jl")
include("TimeLevels.jl")
include("Storage.jl")
include("History.jl")
include("Device.jl")

"Advance one dimensionless step; thermal evolution precedes segregation."
function step!(s::Union{PlanetState,VolumeState}, c::Config; backend=CPU())
    advance!(s, c, backend)
    return s
end

function advance!(s::Union{PlanetState,VolumeState}, c::Config, backend=CPU())
    s isa PlanetState && !(backend isa CPU) && throw(ArgumentError("GPU requires a volume state"))
    loss = thermal_exchange!(s, c)
    if flows(c)
        flow =
            s isa VolumeState ? pressure_projection(s, c; backend).fluxes : convection_fluxes(s, c)
        convect!(s, c, (), flow)
    end
    segregation_step!(s, c)
    s.iteration += 1
    return loss
end

function simulate!(
    s::Union{PlanetState,VolumeState},
    c::Config;
    steps::Int=c.steps,
    callback=(s -> nothing),
    backend=CPU(),
)
    steps >= 0 || throw(ArgumentError("steps must be nonnegative"))
    callback(s)
    for _ in 1:steps
        step!(s, c; backend)
        callback(s)
    end
    return s
end

end
