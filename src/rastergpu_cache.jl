# The GPU computes visibility once per direction. Cache only the reduced
# per-node responses used by the shared Float64 budget and PAR moment. In
# particular there are no pixel stacks in the cache and a warm step with an
# unchanged grid needs no host/device copy for first-order interception.
function _rastergpu_emitter_sector!(data, received, observed, escaped, fraction, emitter_info)
    prepared = data.prepared
    edges = Dict{UInt64,Int}()
    observed_edges = Dict{UInt64,Int}()
    total_from = Dict{Int,Int}()
    _accumulate_rastergpu_emitter_counts!(edges, observed_edges, total_from, data, emitter_info)
    _merge_emitter_direction_transfer!(
        received, observed, escaped, prepared.emitter_nodes, fraction, edges, observed_edges, total_from,
    )
    return nothing
end

function _rastergpu_sector_responses(
    data::RasterGPUSceneData,
    cache::LightSimulationCache,
    turtle::TurtleGrid,
    reserve_sun::Bool,
)
    prepared, options = data.prepared, cache.options
    n_nodes = length(prepared.geometry.node_ids)
    capacity = length(turtle.sectors) + Int(reserve_sun)
    areas = zeros(Float64, n_nodes, capacity)
    active = Int[]
    offsets = Vector{Int}(undef, capacity + 1)
    offsets[1] = 1
    hits = zeros(Int, n_nodes)
    sky_sum = options.include_sky_fraction ? zeros(Float64, n_nodes) : nothing
    sky_buffer = options.include_sky_fraction ? _rastergpu_sky_buffer(data) : nothing

    emitters = !isempty(prepared.emitter_nodes)
    emitter_info = data.emitter_info
    fractions = emitters ? _lambertian_sector_fractions(turtle) : nothing
    received = emitters ? Dict{Tuple{Int,Int},Float64}() : nothing
    observed = emitters ? Dict{Tuple{Int,Int},Float64}() : nothing
    escaped = emitters ? Dict{Int,Float64}() : nothing
    # An explicitly requested CPU scattering graph has its own projection.
    share_projection = options.scattering &&
        (cache.scattering_backend === nothing || cache.scattering_backend isa RasterGPUScatteringBackend)
    counts = share_projection ? _RasterGPUScatteringCounts(data) : nothing
    for (i, sector) in pairs(turtle.sectors)
        weight = counts === nothing ? 0.0 : _scattering_direction_weight(sector)
        _rastergpu_project_direction!(data, sector.direction, options;
            accumulate_dense_edges=weight > 0.0, sky_area=sector.source === :sky ? sky_buffer : nothing)
        sector_hits = _rastergpu_host_values!(data.node_counts_host, data.node_counts_dev)
        @inbounds for j in eachindex(hits)
            hits[j] += sector_hits[j]
        end
        weight > 0.0 && _accumulate_rastergpu_scattering!(counts, data, sector_hits, weight)
        if emitters && fractions[i] > 0.0
            _rastergpu_emitter_sector!(data, received, observed, escaped, fractions[i], emitter_info)
        end
        # Store every direction, even if it is dark in the PAR/NIR bands.
        # The host area buffer may be overwritten by the sky-view reduction.
        area = _rastergpu_host_values!(data.sector_area_host, data.sector_area_dev)
        _store_sector_area_and_active_indices!(areas, active, offsets, i, area, data.projection_area_scale)
        if sky_sum !== nothing && sector.source === :sky
            _rastergpu_accumulate_sky!(sky_sum, data, sky_buffer, sector)
        end
    end
    transfer = emitters ?
        _finish_emitter_transfer(received, observed, escaped, prepared.emitter_nodes, fractions) : nothing
    topology = if counts !== nothing
        _build_scattering_topology_cache(
            cache.scene, cache.models, prepared, _edge_counts_from_packed(counts.edges),
            counts.weighted_hits, Dict{Int,Float64}(),
        )
    elseif options.scattering
        _build_scattering_topology_cache(cache.scene, cache.models, prepared, turtle, options)
    end
    return _finish_sector_responses(
        prepared, areas, active, offsets, hits, transfer, topology, sky_sum, reserve_sun,
    )
end

function _rastergpu_sun_response!(hits, data::RasterGPUSceneData, direction, options)
    _rastergpu_project_direction!(data, direction, options)
    copyto!(hits, _rastergpu_host_values!(data.node_counts_host, data.node_counts_dev))
    area = _rastergpu_host_values!(data.sector_area_host, data.sector_area_dev)
    return Float64.(area) .* data.projection_area_scale
end

# The default scattering solver follows the interception device, just as
# it does on the streaming path. An explicit override remains independent.
_step_scattering_backend(ib, backend) = backend
_step_scattering_backend(ib::RasterGPUBackend, ::Nothing) = RasterGPUScatteringBackend(ib)

function _cached_scattering_backend(cache::LightSimulationCache)
    backend = _step_scattering_backend(cache.resolved_interception_backend, cache.scattering_backend)
    return _resolve_scattering_backend(cache.scattering_mode, backend)
end

# Device arrays own an external allocation. Walking their object graph would
# charge a shared command queue to each entry and miss the actual buffer.
# Host arrays (including the KA CPU backend) use ordinary summarysize.
function _rastergpu_retained_bytes(@nospecialize(retained), graph::DenseScatteringGraph)
    device_types = Union{}
    device_bytes = 0
    for buffers in (graph.static.device_cache, graph.device_cache)
        for record in values(buffers)
            # Edge indices and counts are cached together as a named tuple.
            for a in (record isa NamedTuple ? values(record) : (record,))
                a isa AbstractArray && !(a isa Array) || continue
                device_types = Union{device_types,typeof(a)}
                device_bytes += Core.sizeof(a) + length(a) * sizeof(eltype(a))
            end
        end
    end
    exclude = Union{DataType,Core.TypeName,Core.MethodInstance,device_types}
    return Base.summarysize(retained; exclude) + device_bytes
end
