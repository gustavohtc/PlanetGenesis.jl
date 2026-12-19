# F2 (#2): read-only diagnostics of the crust map through the surface stages.

const CRUST_STAGES = (:advect, :subduct, :collapse, :erode, :denude)

function PG.crust_log!(
    run::DeviceRun;
    replay_every::Integer=1,
    safety::Integer=100_000,
    stagnation::Integer=1000,
    snapshot_ages=(),
)
    isnothing(run.phys) && throw(ArgumentError("the crust log needs the physical mode"))
    replay_every > 0 || throw(ArgumentError("replay_every must be positive"))
    safety > 0 || throw(ArgumentError("safety must be positive"))
    stagnation >= 0 || throw(ArgumentError("stagnation must be >= 0"))
    p = isnothing(run.probe) ? PG.device_probe!(run, PG.Probe(; timing=false)) : run.probe
    log = PG.CrustLog()
    log.scratch[:replay_every] = Int(replay_every)
    log.scratch[:safety] = Int(safety)
    log.scratch[:stagnation] = Int(stagnation)
    log.scratch[:snapshot_ages] = sort!(Float64.(collect(snapshot_ages)))
    log.scratch[:events] = 0
    log.scratch[:seconds] = 0.0
    push!(p.hooks, (r, key, stage) -> begin
        started = time()
        crust_hook!(log, r, key, stage)
        log.scratch[:seconds] += time() - started
    end)
    log
end

# Total and felsic maps after a surface stage, from the value it returned.
function crust_stage(key, result, run)
    key === :download && return (result[5], copy(run.phys.flow.felsic))
    key === :advect && return (result[1], result[2])
    key === :subduct && return (result[2].h, result[2].felsic)
    key === :collapse && return (result.h, result.felsic)
    key in (:erode, :denude) && return (result[1], result[2])
    nothing
end

function crust_hook!(log, run, key::Symbol, stage::Symbol)
    if key === :copy_old && stage === :before
        log.scratch[:step] = Dict{Symbol,Any}(:t0 => run.time)
        return nothing
    end
    step = get(log.scratch, :step, nothing)
    isnothing(step) && return nothing
    if key === :finish && stage === :after
        crust_finish!(log, run, step)
        delete!(log.scratch, :step)
        return nothing
    end
    stage === :after || return nothing
    name = String(key)
    startswith(name, "surface.") || return nothing
    op = Symbol(name[9:end])
    maps = crust_stage(op, run.probe.result, run)
    isnothing(maps) && return nothing
    h, felsic = maps
    area = Float64.(Array(run.phys.vol.area))
    if op === :download
        step[:maps] = Dict{Symbol,Any}(:download => (h, felsic))
        step[:previous] = (h, felsic)
        return nothing
    end
    limit = run.physics.planet.surface.max_crust
    before, fel_before = step[:previous]
    eb, ea = PG.crust_excess(before, limit, area), PG.crust_excess(h, limit, area)
    # Per pixel: how much this stage raised or lowered the excess.
    added = removed = 0.0
    for i in eachindex(h)
        d = max(h[i] - limit, 0.0) - max(before[i] - limit, 0.0)
        d > 0 ? (added += d * area[i]) : (removed -= d * area[i])
    end
    row = Dict{Symbol,Any}(
        :operation => String(op),
        :max_before_km => maximum(before) / 1e3,
        :max_after_km => maximum(h) / 1e3,
        :excess_raw_before_m3 => eb.raw,
        :excess_raw_after_m3 => ea.raw,
        :excess_tolerant_before_m3 => eb.tolerant,
        :excess_tolerant_after_m3 => ea.tolerant,
        :excess_cells_after => ea.cells,
        :excess_added_m3 => added,
        :excess_removed_m3 => removed,
        :volume_before_m3 => sum(before .* area),
        :volume_after_m3 => sum(h .* area),
        :felsic_before_m3 => sum(fel_before .* area),
        :felsic_after_m3 => sum(felsic .* area),
        :capacity_before_m3 => PG.crust_capacity(before, limit, area),
    )
    if op === :collapse
        c = run.probe.result
        row[:passes] = c.passes
        row[:reason] = String(c.reason)
        # Distance the input excess must travel to reach room (F2 #2, 48³).
        if eb.tolerant > 0
            started = time()
            dist = PG.crust_distance(before, limit, area)
            row[:distance_max_cells] = dist.max_cells
            row[:distance_mean_cells] = dist.mean_cells
            row[:distance_max_km] = dist.max_km
            row[:distance_mean_km] = dist.mean_km
            row[:distance_seconds] = time() - started
        end
        if ea.tolerant > 0
            log.scratch[:events] += 1
            if (log.scratch[:events] - 1) % log.scratch[:replay_every] == 0
                started = time()
                r = PG.collapse_replay(
                    before,
                    fel_before,
                    run.physics.planet.surface,
                    area;
                    safety=log.scratch[:safety],
                    stagnation=log.scratch[:stagnation],
                )
                row[:replay_relax_reason] = String(r.relax.reason)
                row[:replay_relax_passes] = r.relax.passes
                row[:replay_relax_tolerant_m3] = r.relax.excess.tolerant
                row[:replay_sweep_raw_m3] = r.sweep.excess.raw
                row[:replay_sweep_tolerant_m3] = r.sweep.excess.tolerant
                row[:replay_capacity_m3] = r.capacity
                row[:replay_seconds] = time() - started
            end
        end
    end
    push!(get!(step, :operations, Any[]), row)
    step[:maps][op] = (h, felsic)
    step[:previous] = (h, felsic)
    nothing
end

function crust_finish!(log, run, step)
    ops = get(step, :operations, Any[])
    isempty(ops) && return nothing
    i = length(log.steps) + 1
    byop = Dict(r[:operation] => r for r in ops)
    value(op, k, default=0.0) = haskey(byop, op) ? get(byop[op], k, default) : default
    rec = Dict{Symbol,Any}(
        :step => i,
        :time => run.time,
        :dt => run.time - step[:t0],
        :crust_max_km => ops[end][:max_after_km],
        :collapse_in_tolerant_m3 => value("collapse", :excess_tolerant_before_m3),
        :collapse_out_raw_m3 => value("collapse", :excess_raw_after_m3),
        :collapse_out_tolerant_m3 => value("collapse", :excess_tolerant_after_m3),
        :collapse_passes => value("collapse", :passes, 0),
        :collapse_reason => value("collapse", :reason, ""),
        :erode_added_m3 => value("erode", :excess_added_m3),
        :erode_out_tolerant_m3 => value("erode", :excess_tolerant_after_m3),
        :denude_added_m3 => value("denude", :excess_added_m3),
        :final_tolerant_m3 => ops[end][:excess_tolerant_after_m3],
        :final_raw_m3 => ops[end][:excess_raw_after_m3],
        :volume_m3 => ops[end][:volume_after_m3],
    )
    for k in (
        :distance_max_cells,
        :distance_mean_cells,
        :distance_max_km,
        :distance_mean_km,
        :distance_seconds,
        :replay_relax_reason,
        :replay_relax_passes,
        :replay_relax_tolerant_m3,
        :replay_sweep_raw_m3,
        :replay_sweep_tolerant_m3,
        :replay_capacity_m3,
        :replay_seconds,
    )
        rec[k] = value("collapse", k, k === :replay_relax_reason ? "" : NaN)
    end
    push!(log.steps, rec)
    for r in ops
        push!(log.operations, merge(Dict{Symbol,Any}(:step => i, :time => run.time), r))
    end
    # Maps of the events: the first and the largest excess after the
    # collapse and after the erosion.
    m = step[:maps]
    for (label, x) in
        (("collapse", rec[:collapse_out_tolerant_m3]), ("erode", rec[:erode_added_m3]))
        x > 0 || continue
        first_key, top_key = "first_$label", "largest_$label"
        snap = (; step=i, time=run.time, value=x, maps=copy(m))
        haskey(log.maps, first_key) || (log.maps[first_key] = snap)
        (!haskey(log.maps, top_key) || x > log.maps[top_key].value) && (log.maps[top_key] = snap)
    end
    # Maps at fixed ages (the first step reaching each age), to compare runs
    # at the same time whether or not they have events.
    for a in log.scratch[:snapshot_ages]
        key = "age_$(round(Int, a))"
        haskey(log.maps, key) && continue
        step[:t0] < a <= run.time || continue
        log.maps[key] = (;
            step=i, time=run.time, value=rec[:collapse_out_tolerant_m3], maps=copy(m)
        )
    end
    nothing
end
