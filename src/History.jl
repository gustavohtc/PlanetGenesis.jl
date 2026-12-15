"Temporary Julia-native snapshot format; read only trusted files from the same project/version."
function save_snapshot(path::AbstractString, s::Union{PlanetState,VolumeState})
    mkpath(dirname(path))
    tmp = path * ".tmp"
    open(tmp, "w") do io
        serialize(
            io,
            (
                schema=1,
                iteration=s.iteration,
                temperature=s.temperature,
                metal=s.metal,
                mask=s.mask,
                radius=s.radius,
            ),
        )
    end
    mv(tmp, path; force=true)
    return path
end

function load_snapshot(path::AbstractString)
    d = open(deserialize, path)
    d.schema == 1 || error("unsupported snapshot schema")
    State = ndims(d.temperature) == 3 ? VolumeState : PlanetState
    return State(d.temperature, d.metal, d.mask, d.radius, zeros(size(d.temperature)), d.iteration)
end

"Full Julia-native volume checkpoint. Only load trusted files."
function save_checkpoint(path, s::VolumeState, c::Config, traces::TraceField...)
    size(s.mask) == ntuple(_ -> c.resolution, 3) || throw(DimensionMismatch("config"))
    all(a -> size(a.mass) == size(s.mask), traces) || throw(DimensionMismatch("tracer"))
    mkpath(dirname(path))
    payload = map(
        a -> (; mass=a.mass, metal_ratio=a.metal_ratio, solid_ratio=a.solid_ratio), traces
    )
    open(path * ".tmp", "w") do io
        serialize(
            io,
            (;
                schema=:volume_v1,
                config=c,
                iteration=s.iteration,
                temperature=s.temperature,
                metal=s.metal,
                traces=payload,
            ),
        )
    end
    mv(path * ".tmp", path; force=true)
end

function load_checkpoint(path)
    d = open(deserialize, path)
    d.schema === :volume_v1 || error("unsupported checkpoint schema")
    s = initialize_volume(d.config)
    s.iteration = d.iteration
    copyto!(s.temperature, d.temperature)
    copyto!(s.metal, d.metal)
    traces = map(d.traces) do a
        t = TraceField(s; metal_ratio=a.metal_ratio, solid_ratio=a.solid_ratio)
        copyto!(t.mass, a.mass)
        t
    end
    (; state=s, config=d.config, traces)
end
