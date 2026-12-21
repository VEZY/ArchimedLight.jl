# The sorted raster stacks contain Float32 depths. Compare against the same
# tolerance as _same_emitter_origin_depth without requiring device Float64.
# For depths close to zero, subtract the tolerance from the larger magnitude
# first. That subtraction is exact near the boundary, even if a small depth
# of the opposite sign would be lost by rounding their difference.
@inline function _rastergpu_same_emitter_depth(a::Float32, b::Float32)
    x, y = abs(a) >= abs(b) ? (a, b) : (b, a)
    tol = 16f0 * eps(Float32) * max(abs(x), 1f0)
    return abs(x) > 2f0 * tol ? abs(x - y) <= tol :
        abs(x) - tol <= ifelse(x < 0f0, -y, y)
end

# One column per lamp, including a bin for the number of source rays. A
# receiver is either an observer or a physical surface, never both.
function _rastergpu_emitter_info(prepared, backend)
    mask = prepared.emitter_node_mask
    sources = findall(mask)
    slots = zeros(Int32, length(mask))
    for (slot, i) in pairs(sources)
        slots[i] = slot
    end
    device_slots = KernelAbstractions.allocate(backend, Int32, length(mask);
        unified=KernelAbstractions.supports_unified(backend))
    copyto!(device_slots, slots)
    return (; sources, slots, device_slots)
end

@inline function _rastergpu_emitter_contact!(hist, slot, target, stride)
    bin = (slot - 1) * stride + target + 1
    @inbounds @atomic :monotonic hist[bin] += Int32(1)
    return nothing
end

@inline function _rastergpu_emitter_contact!(out::NamedTuple, slot, target, stride, count=1)
    source = out.ids[out.sources[slot]]
    if target == 0
        out.total[source] = get(out.total, source, 0) + count
    else
        edge = _pack_emitter_edge(out.ids[target], source)
        links = out.virtual[target] ? out.observed : out.received
        links[edge] = get(links, edge, 0) + count
    end
    return nothing
end

# Share the hit traversal with the host fallback for large lamp populations.
@inline function _rastergpu_emitter_pixel!(
    hist, nodes, heights, slots, virtual, ground, base, n_hits,
)
    stride = length(slots) + 1
    @inbounds for j in 1:n_hits
        source = _rastergpu_hit_node(nodes[base+j], ground)
        slot = Int(slots[source])
        iszero(slot) && continue
        origin = heights[base+j]
        duplicate = false
        for k in (j-1):-1:1
            _rastergpu_same_emitter_depth(heights[base+k], origin) || break
            if _rastergpu_hit_node(nodes[base+k], ground) == source
                duplicate = true
                break
            end
        end
        duplicate && continue

        _rastergpu_emitter_contact!(hist, slot, 0, stride)
        observer = 0
        observer_height = 0f0
        for k in (j+1):n_hits
            hit = nodes[base+k]
            target = _rastergpu_hit_node(hit, ground)
            height = heights[base+k]
            target == source && _rastergpu_same_emitter_depth(height, origin) && continue
            if virtual[target]
                if target != observer || !_rastergpu_same_emitter_depth(height, observer_height)
                    _rastergpu_emitter_contact!(hist, slot, target, stride)
                    observer = target
                    observer_height = height
                end
                continue
            end
            # A back-facing slope blocks the lamp but receives no power.
            if !(ground isa Val{true} && !iszero(hit & _GROUND_BACK))
                _rastergpu_emitter_contact!(hist, slot, target, stride)
            end
            break
        end
    end
    return nothing
end

KernelAbstractions.@kernel function _rastergpu_emitter_contacts_kernel!(
    hist, counts, nodes, heights, slots, virtual, ground, max_hits::Int,
)
    pixel = @index(Global, Linear)
    n = @inbounds Int(counts[pixel])
    if n > 0
        _rastergpu_emitter_pixel!(hist, nodes, heights, slots, virtual, ground,
            (pixel - 1) * max_hits, n)
    end
end

function _accumulate_rastergpu_emitter_counts!(received, observed, total, data, info)
    prepared = data.prepared
    ids, virtual = prepared.geometry.node_ids, prepared.virtual_node_mask
    out = (; received, observed, total, ids, virtual, sources=info.sources)
    pixels = data.active_plotbox.nx * data.active_plotbox.ny
    pixels == 0 && return nothing
    max_hits = data.max_hits_per_pixel
    stride = length(ids) + 1
    bins = length(info.sources) * stride
    ground = Val(data.opaque !== nothing)
    # The tile list is free after the projection and any scattering read.
    # Limit the worst-case count for coincident virtual sources and sensors.
    if bins <= length(data.tile_faces_dev) && bins < pixels * (1 + 2 * max_hits) &&
       Int128(pixels) * max_hits * max_hits <= typemax(Int32)
        hist = data.tile_faces_dev
        clear = _rastergpu_clear_dense_counts_kernel!(data.backend, data.workgroupsize)
        clear(hist; ndrange=bins)
        contacts = _rastergpu_emitter_contacts_kernel!(data.backend, data.workgroupsize)
        contacts(hist, data.counts_dev, data.nodes_dev, data.heights_dev,
            info.device_slots, data.virtual_node_mask_dev, ground, max_hits; ndrange=pixels)
        KernelAbstractions.synchronize(data.backend)
        host = data.counts_host
        length(host) < bins && resize!(host, bins)
        copyto!(host, 1, hist, 1, bins)
        for i in 1:bins
            count = Int(host[i])
            iszero(count) && continue
            col, target = divrem(i - 1, stride)
            _rastergpu_emitter_contact!(out, col + 1, target, stride, count)
        end
    else
        # A dense table would not fit or would cost more than the active stacks.
        stack_len = pixels * max_hits
        resize!(data.counts_host, pixels)
        resize!(data.nodes_host, stack_len)
        resize!(data.heights_host, stack_len)
        copyto!(data.counts_host, 1, data.counts_dev, 1, pixels)
        copyto!(data.nodes_host, 1, data.nodes_dev, 1, stack_len)
        copyto!(data.heights_host, 1, data.heights_dev, 1, stack_len)
        for pixel in 1:pixels
            n = Int(data.counts_host[pixel])
            n > 0 || continue
            _rastergpu_emitter_pixel!(out, data.nodes_host, data.heights_host, info.slots,
                virtual, ground, (pixel - 1) * max_hits, n)
        end
    end
    return nothing
end
