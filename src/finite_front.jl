# Scratch for one CPU worker. The existing rasterizer emits a Float32 depth
# widened to Float64 (unit_scale = 1f0), so storing Float32 loses no precision.
const _FrontPixel = Tuple{Float32,Int32}           # depth, physical node slot
const _FrontSensor = Tuple{Int32,Float32,Int32}    # pixel, depth, sensor slot
const _FrontSector = NamedTuple{(:visible,:hits,:uncorrected),
    Tuple{Vector{Float64},Vector{Int},Union{Nothing,Vector{Float64}}}}
const _FRONT_MAX_PIXELS = 8 * 1024^2
const _FRONT_MAX_SENSORS = 1024^2
const _FRONT_MAX_WIDTH = 65536

struct _FrontBuffer
    front::Vector{_FrontPixel}
    sensors::Vector{_FrontSensor}
    visible_count::Vector{Int}
    virtual::Vector{Bool}
    invalid::Base.RefValue{Bool}
end

# Only the storage policy changes. Keep the original face order, scanlines,
# projected areas and hit counts, including every ray blocked by other organs.
@inline function _store_front!(buf::_FrontBuffer, idx::Int, hit::HitRecord)
    z, node = hit
    if !isfinite(z)
        buf.invalid[] = true
        return nothing
    end
    @inbounds begin
        previous, winner = buf.front[idx]
        # A previous real surface wins ties under the stable depth sort.
        if winner == 0 || z > previous
            if buf.virtual[node]
                if length(buf.sensors) < _FRONT_MAX_SENSORS
                    push!(buf.sensors, (Int32(idx), Float32(z), Int32(node)))
                else
                    buf.invalid[] = true
                end
            else
                winner == 0 || (buf.visible_count[winner] -= 1)
                buf.visible_count[node] += 1
                buf.front[idx] = (Float32(z), Int32(node))
            end
        end
    end
    return nothing
end

function _front_project!(buf, hits, areas, pixels, vertices, faces, ids, direction, box)
    scratch = RasterScanlineScratch()
    @inbounds for k in eachindex(faces)
        f = faces[k]
        node = ids[k]
        _rasterize_triangle!(_store_front!, buf, hits, areas, pixels, node, node,
            vertices[f[1]], vertices[f[2]], vertices[f[3]], direction,
            box.origin_x, box.origin_y, box.pix_x, box.pix_y, box.pixel_area,
            box.nx, box.ny, false, 1f0, scratch)
    end
    return nothing
end

function _front_sector!(buf::_FrontBuffer, workspace, geometry, direction, options, save_zenith)
    frame = _projection_raster_inputs(geometry.vertices, geometry.faces, direction,
        options, geometry.plotbox, workspace)
    box = frame.plotbox
    box.nx <= min(_FRONT_MAX_WIDTH, _FRONT_MAX_PIXELS ÷ box.ny) || return nothing
    fill!(resize!(buf.front, box.nx * box.ny), (0f0, Int32(0)))
    empty!(buf.sensors)
    fill!(buf.visible_count, 0)
    n = length(geometry.node_ids)
    hits = zeros(Int, n)
    mesh_area = zeros(Float64, n)
    pixel_area = zeros(Float64, n)
    _front_project!(buf, hits, mesh_area, pixel_area, frame.vertices, geometry.faces,
        geometry.face2node_index, frame.direction, box)
    buf.invalid[] && return nothing

    # A sensor retained above preceded any equal-depth physical winner.
    # Only a strictly closer surface encountered later can now hide it.
    @inbounds for (idx, z, node) in buf.sensors
        top, winner = buf.front[idx]
        if winner == 0 || z >= top
            buf.visible_count[node] += 1
        end
    end
    projection = DenseDirectionProjectionResult(nothing, hits, mesh_area, pixel_area)
    area = Float64(_projection_pixel_area(options, geometry.plotbox))::Float64
    visible = zeros(Float64, n)
    @inbounds for node in 1:n
        count = buf.visible_count[node]
        count == 0 && continue
        # Each accepted hit of the same organ adds the exact same quantity.
        # Repeat additions in Float64 to preserve rounding in the CPU reference.
        delta = area * _projection_area_ratio(projection, options, node)
        total = 0.0
        for _ in 1:count
            total += delta
        end
        visible[node] = total
    end
    # Publish only after all workers succeed. A failed fast pass can still
    # fall back to the full rasterizer without leaving any cache behind.
    uncorrected = save_zenith && options.area_ratio ? buf.visible_count .* area : nothing
    return (; visible, hits, uncorrected)
end

function _front_worker!(results, cursor, failed, prepared, sectors, options)
    geometry = prepared.geometry
    original = geometry.projection_workspace
    # Share immutable inputs only. Each task reuses its own rotated coordinates
    # and pixel storage even if the scheduler migrates it between CPU threads.
    workspace = PerpendicularProjectionWorkspace(similar(original.vertices),
        original.used, original.center)
    buf = _FrontBuffer(_FrontPixel[], _FrontSensor[], zeros(Int, length(geometry.node_ids)),
        prepared.virtual_node_mask, Ref(false))
    while !failed[]
        k = Threads.atomic_add!(cursor, 1)
        k > length(sectors) && break
        direction = sectors[k].direction
        result = _front_sector!(buf, workspace, geometry, direction, options,
            _needs_zenith(prepared, direction))
        if result === nothing
            failed[] = true
            break
        end
        results[k] = result
    end
    return nothing
end

# Only a direct, finite, opaque first-order projection can discard the hidden
# stack. Finish every direction before the caller touches its accumulators so
# any failed guard can safely fall back to the full projector. The caller
# reduces results in turtle order, independent of task scheduling.
function _cpu_fast_sectors(prepared::PreparedInterceptionData, turtle::TurtleGrid,
                           options::LightOptions, max_workers::Integer)
    (max_workers < 1 || options.toricity || options.scattering || options.cache_radiation ||
        options.cache_pixel_table || prepared.cache_ctx !== nothing ||
        _cfg_debug_drop_leading_hit(options) !== nothing ||
        !isempty(prepared.emitter_nodes) || _sky_has_transmitting_geometry(prepared) ||
        any(_is_opaque_interception, prepared.node_interception_by_index)) && return nothing
    geometry = prepared.geometry
    geometry.projection_workspace === nothing && return nothing
    n = length(geometry.node_ids)
    sectors = turtle.sectors
    (n == 0 || n > typemax(Int32) || isempty(sectors)) && return nothing
    # Keep errors for invalid directions on the calling thread.
    for sector in sectors
        scale = norm(sector.direction)
        isfinite(scale) && scale > 0 || return nothing
    end
    # Budget per-sector results and estimated worker storage. Leave room for
    # scanlines and spare capacity as the pixel and sensor buffers grow.
    budget = Int64(2) * 1024^3
    n <= budget ÷ 16 ÷ length(sectors) || return nothing
    output_bytes = 16 * Int64(n) * length(sectors)
    worker_bytes = sizeof(geometry.projection_workspace.vertices) + 32 * n +
        2 * _FRONT_MAX_WIDTH * sizeof(Int) +
        3 * (_FRONT_MAX_PIXELS * sizeof(_FrontPixel) + _FRONT_MAX_SENSORS * sizeof(_FrontSensor)) ÷ 2
    workers = min(Int(max_workers), Threads.nthreads(:default), length(sectors),
        (budget - output_bytes) ÷ worker_bytes)
    workers < 1 && return nothing
    results = Vector{_FrontSector}(undef, length(sectors))
    cursor = Threads.Atomic{Int}(1)
    failed = Threads.Atomic{Bool}(false)
    if workers == 1
        _front_worker!(results, cursor, failed, prepared, sectors, options)
    else
        @sync for _ in 1:workers
            Threads.@spawn _front_worker!(results, cursor, failed, prepared, sectors, options)
        end
    end
    return failed[] ? nothing : results
end
