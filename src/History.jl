# Snapshots and checkpoints in the portable container format (Storage.jl).
# Geometry is rebuilt from the resolution, so files store only evolving fields.

"File name of the snapshot at `iteration`, e.g. `state_00000120.pgs`."
snapshot_name(iteration::Integer) = "state_" * lpad(iteration, 8, '0') * ".pgs"

"""
    snapshot_files(dir)

Sorted paths of the portable snapshots in `dir`. Throws if the folder holds
only legacy `.jls` files, pointing to `examples/migrate_snapshots.jl`.
"""
function snapshot_files(dir::AbstractString)
    names = readdir(dir)
    files = sort!([joinpath(dir, f) for f in names if endswith(f, ".pgs")])
    if isempty(files) && any(endswith(".jls"), names)
        throw(
            StorageError(
                "$dir contains only legacy .jls snapshots. If you trust them, convert with " *
                "`julia --project=. examples/migrate_snapshots.jl <folder>`.",
            ),
        )
    end
    files
end

geometry(::PlanetState) = "disc"
geometry(::VolumeState) = "sphere"

function rebuild_state(kind, n, temperature, metal, iteration)
    radius = if kind == "disc"
        disc_radius(n)
    elseif kind == "sphere"
        sphere_radius(n)
    else
        throw(StorageError("unknown geometry $kind"))
    end
    size(temperature) == size(metal) == size(radius) ||
        throw(StorageError("field sizes do not match the $kind of resolution $n"))
    State = kind == "disc" ? PlanetState : VolumeState
    mask = radius .<= 1
    State(temperature, metal, mask, radius, zero(temperature), iteration)
end

state_arrays(prefix, s) = [prefix * "temperature" => s.temperature, prefix * "metal" => s.metal]

function state_meta(s)
    Dict{String,Any}(
        "geometry" => geometry(s), "resolution" => size(s.mask, 1), "iteration" => s.iteration
    )
end

function check_geometry(s)
    n = size(s.mask, 1)
    radius = s isa PlanetState ? disc_radius(n) : sphere_radius(n)
    s.radius == radius && s.mask == (radius .<= 1) ||
        throw(ArgumentError("state geometry differs from the standard mesh"))
end

"Save the evolving fields of a disc or sphere. Mask and radius are rebuilt on load."
function save_snapshot(path::AbstractString, s::Union{PlanetState,VolumeState})
    check_geometry(s)
    meta = state_meta(s)
    meta["kind"] = "snapshot"
    write_container(path, meta, state_arrays("", s))
end

function load_snapshot(path::AbstractString)
    meta, a = read_container(path)
    meta["kind"] == "snapshot" || throw(StorageError("$path is a $(meta["kind"])"))
    rebuild_state(
        meta["geometry"], meta["resolution"], a["temperature"], a["metal"], meta["iteration"]
    )
end

"Complete volume checkpoint: state, configuration and passive tracers."
function save_checkpoint(path, s::VolumeState, c::Config, traces::TraceField...)
    size(s.mask) == ntuple(_ -> c.resolution, 3) || throw(DimensionMismatch("config"))
    all(a -> size(a.mass) == size(s.mask), traces) || throw(DimensionMismatch("tracer"))
    check_geometry(s)
    meta = state_meta(s)
    meta["kind"] = "volume_checkpoint"
    meta["config"] = struct_table(c)
    meta["traces"] = [
        Dict("metal_ratio" => a.metal_ratio, "solid_ratio" => a.solid_ratio) for a in traces
    ]
    arrays = state_arrays("", s)
    for (i, a) in enumerate(traces)
        push!(arrays, "trace_$i" => a.mass)
    end
    write_container(path, meta, arrays)
end

function load_checkpoint(path)
    meta, a = read_container(path)
    meta["kind"] == "volume_checkpoint" || throw(StorageError("$path is a $(meta["kind"])"))
    config = validate(Config(; keywords(meta["config"])...))
    s = rebuild_state("sphere", config.resolution, a["temperature"], a["metal"], meta["iteration"])
    traces = map(enumerate(meta["traces"])) do (i, t)
        trace = TraceField(s; metal_ratio=t["metal_ratio"], solid_ratio=t["solid_ratio"])
        copyto!(trace.mass, a["trace_$i"])
        trace
    end
    (; state=s, config, traces)
end

"Checkpoint for `advance_to!`: clock, both spheres and every model parameter."
function save_timed_checkpoint(
    path, clock, s, r, c, model, spin, laws; initial_power=0.0, half_life=1200.0
)
    clock.iteration == s.iteration == r.iteration ||
        throw(ArgumentError("unsynchronized checkpoint"))
    check_geometry(s)
    check_geometry(r)
    clock_table = struct_table(clock)
    delete!(clock_table, "policy")
    meta = Dict{String,Any}(
        "kind" => "timed_checkpoint",
        "resolution" => c.resolution,
        "clock" => clock_table,
        "policy" => struct_table(clock.policy),
        "config" => struct_table(c),
        "model" => struct_table(model),
        "spin" => struct_table(spin),
        "laws" =>
            Dict("metal" => struct_table(laws.metal), "silicate" => struct_table(laws.silicate)),
        "initial_power" => Float64(initial_power),
        "half_life" => Float64(half_life),
    )
    write_container(path, meta, [state_arrays("s_", s); state_arrays("r_", r)])
end

function load_timed_checkpoint(path)
    meta, a = read_container(path)
    meta["kind"] == "timed_checkpoint" || throw(StorageError("$path is a $(meta["kind"])"))
    c = validate(Config(; keywords(meta["config"])...))
    t = meta["clock"]
    clock = ModelClock(
        TimePolicy(; keywords(meta["policy"])...),
        t["ticks"],
        t["level"],
        t["iteration"],
        t["rejected"],
        t["heat"],
        t["loss"],
    )
    s = rebuild_state("sphere", c.resolution, a["s_temperature"], a["s_metal"], t["iteration"])
    r = rebuild_state("sphere", c.resolution, a["r_temperature"], a["r_metal"], t["iteration"])
    curve(d) = MeltCurve(d["solidus"], d["liquidus"], d["slope"], d["depression"], d["solute"])
    laws = MeltModel(curve(meta["laws"]["metal"]), curve(meta["laws"]["silicate"]))
    model = InteriorModel(; keywords(meta["model"])...)
    spin = Rotation(meta["spin"]["momentum"], meta["spin"]["drag_time"])
    (;
        clock,
        s,
        r,
        c,
        model,
        spin,
        laws,
        initial_power=meta["initial_power"],
        half_life=meta["half_life"],
    )
end

"""
    migrate_legacy(source, destination; trusted=false)

Convert a legacy Julia-serialized snapshot or checkpoint (`.jls`) to the
portable format. Deserialization can execute arbitrary code, so the caller
must pass `trusted=true` and only for files created locally by this project.
"""
function migrate_legacy(source::AbstractString, destination::AbstractString; trusted::Bool=false)
    trusted || throw(ArgumentError("legacy files can run code when read; pass trusted=true"))
    d = open(deserialize, source)
    schema = d.schema
    if schema == 1
        kind = ndims(d.temperature) == 3 ? "sphere" : "disc"
        s = rebuild_state(kind, size(d.temperature, 1), d.temperature, d.metal, d.iteration)
        s.mask == d.mask || throw(StorageError("legacy mask differs from the standard mesh"))
        save_snapshot(destination, s)
    elseif schema === :volume_v1
        s = initialize_volume(d.config)
        s.iteration = d.iteration
        copyto!(s.temperature, d.temperature)
        copyto!(s.metal, d.metal)
        traces = map(d.traces) do a
            t = TraceField(s; metal_ratio=a.metal_ratio, solid_ratio=a.solid_ratio)
            copyto!(t.mass, a.mass)
            t
        end
        save_checkpoint(destination, s, d.config, traces...)
    elseif schema === :timed_v1
        save_timed_checkpoint(
            destination,
            d.clock,
            d.s,
            d.r,
            d.c,
            d.model,
            d.spin,
            d.laws;
            initial_power=d.initial_power,
            half_life=d.half_life,
        )
    else
        throw(StorageError("unknown legacy schema $schema"))
    end
end
