# Opaque ground needs the source facet's side before ray links are reduced to
# component IDs. Ordinary translucent scenes keep their existing projection and
# topology paths; only opaque scenes use these temporary facet identifiers.
_is_opaque_interception(::Nothing) = false
function _is_opaque_interception(model::InterceptionModel)
    name = model.model
    name == "Opaque" && return true
    name == "Translucent" && return false
    lowercase(strip(name)) == "opaque"
end

function _has_opaque_ground(models::LightModels)
    any(group -> any(type -> _is_opaque_interception(type.interception),
        values(group.types)), values(models))
end

function _opaque_ground_context(geometry::InterceptionSceneData, models::LightModels)
    _has_opaque_ground(models) || return nothing
    opaque_nodes = Set{Int}()
    for (index, node) in enumerate(geometry.node_ids)
        group = _normalize_group_name_local(geometry.node_group_by_index[index])
        kind = geometry.node_type_by_index[index]
        isempty(kind) && group == "pavement" && (kind = "Cobblestone")
        model = _type_model(models, group, strip(kind))
        model === nothing && continue
        _is_opaque_interception(model.interception) || continue
        _opaque_ground_coefficients(model)
        push!(opaque_nodes, node)
    end
    _opaque_ground_context(geometry, opaque_nodes)
end

function _opaque_ground_context(geometry::InterceptionSceneData, opaque_nodes::Set{Int})
    isempty(opaque_nodes) && return nothing
    face2node = copy(geometry.face2node)
    parents = Dict{Int,Int}()
    normals = Dict{Int,NTuple{3,Float64}}()
    offset = maximum(geometry.node_ids)
    for (face_index, face) in enumerate(geometry.faces)
        node = geometry.face2node[face_index]
        node in opaque_nodes || continue
        # The shared terrain helper rejects degenerate/vertical faces and
        # canonicalizes their exterior normal upward, independent of winding.
        normal, _ = _triangle_geometry(geometry.vertices, face)
        token = Base.Checked.checked_add(offset, face_index)
        face2node[face_index] = token
        parents[token] = node
        normals[token] = normal
    end
    (; face2node, parents, normals)
end

@inline _opaque_parent(context, token) = get(context.parents, token, token)

function _opaque_ground_edge!(edges, context, geometry, to, from, direction, weight)
    source_normal = get(context.normals, from, nothing)
    target_normal = get(context.normals, to, nothing)
    source_normal === nothing || dot(source_normal, direction) > 0 || return
    # Ground is a one-sided boundary: illumination from beneath does not enter
    # the above-ground reflection pool.
    target_normal === nothing || dot(target_normal, direction) < 0 || return
    to_node, from_node = _opaque_parent(context, to), _opaque_parent(context, from)
    if source_normal === nothing && target_normal === nothing
        _accept_scattering_link(geometry.node_group, to_node, from_node) || return
    end
    # The existing solver divides by 2H for paired ray directions. An opaque
    # facet emits into exactly one of each +/- pair, so double only its allowed
    # links. Keep all source hits, including those whose reflection escapes.
    edge = _pack_scattering_edge(to_node, from_node)
    edges[edge] = get(edges, edge, 0.0) + weight * (source_normal === nothing ? 1.0 : 2.0)
end

function _opaque_ground_stack!(edges, hits, stack, context, geometry, virtual_nodes,
    direction, weight, filtered, below)
    _sort_hit_stack!(stack)
    empty!(filtered)
    for hit in stack
        token, height = _hit_node(hit), _hit_height(hit)
        if !isempty(filtered) && haskey(context.parents, token)
            previous = last(filtered)
            previous_token = _hit_node(previous)
            if haskey(context.parents, previous_token) &&
                _opaque_parent(context, token) == _opaque_parent(context, previous_token) &&
                dot(context.normals[token], context.normals[previous_token]) > 1 - 64eps(Float64) &&
                _same_emitter_origin_depth(height, _hit_height(previous))
                continue # Shared edges of coplanar ground triangles.
            end
        end
        push!(filtered, (Float64(height), token))
        if haskey(context.parents, token)
            node = context.parents[token]
            hits[node] = get(hits, node, 0.0) + weight
        end
    end
    n = length(filtered)
    resize!(below, n)
    nearest = 0
    for index in n:-1:1
        _hit_node(filtered[index]) in virtual_nodes || (nearest = index)
        below[index] = nearest
    end
    above = 0
    reverse_direction = (-direction[1], -direction[2], -direction[3])
    for index in 1:(n - 1)
        _hit_node(filtered[index]) in virtual_nodes || (above = index)
        from_below = below[index + 1]
        from_below == 0 || _opaque_ground_edge!(edges, context, geometry,
            _hit_node(filtered[index]), _hit_node(filtered[from_below]), direction, weight)
        above == 0 || _opaque_ground_edge!(edges, context, geometry,
            _hit_node(filtered[index + 1]), _hit_node(filtered[above]), reverse_direction, weight)
    end
    nothing
end

function _opaque_ground_pair_counts(prepared::PreparedInterceptionData, models::LightModels,
    turtle::TurtleGrid, options::LightOptions, context=_opaque_ground_context(prepared.geometry, models))
    geometry = prepared.geometry
    context === nothing && throw(ArgumentError("opaque ground topology requires an opaque model"))
    cache = _projection_cache_context(geometry.vertices, geometry.faces,
        context.face2node, geometry.plotbox, options)
    edges, hits = Dict{UInt64,Float64}(), Dict{Int,Float64}()
    filtered, below = HitRecord[], Int[]
    for sector in turtle.sectors
        weight = _scattering_direction_weight(sector)
        weight > 0 || continue
        projection = _direction_projection_cached(geometry.vertices, geometry.faces,
            context.face2node, sector.direction, options, geometry.plotbox, cache;
            upper_hit=false, projection_workspace=geometry.projection_workspace)
        for (node, count) in projection.node_hits
            haskey(context.parents, node) && continue
            hits[node] = get(hits, node, 0.0) + weight * count
        end
        for stack in values(projection.pixel_hits)
            _opaque_ground_stack!(edges, hits, stack, context, geometry,
                prepared.virtual_nodes, sector.direction, weight, filtered, below)
        end
    end
    _edge_counts_from_packed(edges), hits
end

function _opaque_ground_topology(scene, models, prepared, turtle, options,
    context=_opaque_ground_context(prepared.geometry, models))
    counts, hits = _opaque_ground_pair_counts(prepared, models, turtle, options, context)
    _build_scattering_topology_cache(scene, models, prepared, counts, hits)
end

# For RasterGPU the face-to-node map assigns opaque triangles consecutive
# tokens after the ordinary component indices. Keep per-facet area correction
# and a world-space normal until each pixel's sorted hits have been reduced.
struct _RasterGPUFacet
    parent::Int32
    ground_index::Int32
    x::Float32
    y::Float32
    z::Float32
end

function _rastergpu_ground_facets(prepared, face2node_index)
    models = prepared.node_interception_by_index
    any(_is_opaque_interception, models) || return nothing
    geometry = prepared.geometry
    n_nodes = length(geometry.node_ids)
    n_nodes <= 0x3fffffff || error("Too many components for opaque RasterGPU hit indices")
    ground_nodes = findall(_is_opaque_interception, models)
    ground_indices = Dict(index => i for (i, index) in enumerate(ground_nodes))
    facets = _RasterGPUFacet[]
    for (i, face) in enumerate(geometry.faces)
        parent = geometry.face2node_index[i]
        _is_opaque_interception(models[parent]) || continue
        normal, _ = _triangle_geometry(geometry.vertices, face)
        push!(facets, _RasterGPUFacet(parent, ground_indices[parent], normal...))
        face2node_index[i] = Int32(n_nodes + length(facets))
    end
    return (; facets, ground_nodes)
end

function _rastergpu_ground_data(backend, ground, shared)
    ground === nothing && return nothing
    facets = _rastergpu_allocate(backend, _RasterGPUFacet, length(ground.facets))
    KernelAbstractions.copyto!(backend, facets, ground.facets)
    # First-order hit counts include shared triangle edges. Only scattering
    # normalisation subtracts these duplicates, once per ground component.
    n = length(ground.ground_nodes)
    duplicates = _rastergpu_allocate(backend, Int32, n; unified=shared)
    return (; facets, ground.ground_nodes, duplicates, duplicates_host=zeros(Int32, n))
end

@inline function _rastergpu_parent(facets, token, n_nodes)
    facets === nothing && return token
    return token <= n_nodes ? token : Int(@inbounds facets[token - n_nodes].parent)
end

# The sky view is a geometric quantity, so it uses the original component
# area ratio, independent of which sides receive first-order illumination.
KernelAbstractions.@kernel function _rastergpu_ground_sky_ratios!(mesh, pixels, facets, n_nodes)
    i = @index(Global, Linear)
    @inbounds begin
        parent = Int(facets[i].parent)
        @atomic :monotonic mesh[parent] += mesh[n_nodes + i]
        @atomic :monotonic pixels[parent] += pixels[n_nodes + i]
    end
end

# After first order, two high bits in each stack entry identify the facet's
# outward hemisphere. Ordinary components have no bits set. A tangential hit
# blocks both directions. No additional per-pixel allocation or transfer.
const _GROUND_NORMAL_TOL2 = Float32(128eps(Float64))
const _GROUND_FRONT = UInt32(0x40000000)
const _GROUND_BACK  = UInt32(0x80000000)
const _GROUND_SIDES = _GROUND_FRONT | _GROUND_BACK

@inline function _rastergpu_ground_side(facet, direction)
    d = facet.x * direction[1] + facet.y * direction[2] + facet.z * direction[3]
    return d > 0.0f0 ? _GROUND_FRONT : d < 0.0f0 ? _GROUND_BACK : _GROUND_SIDES
end

@inline _rastergpu_hit_node(token, ::Val{false}) = Int(token)
@inline _rastergpu_hit_node(token, ::Val{true}) = Int(token & ~_GROUND_SIDES)

@inline function _rastergpu_ground_duplicate(a, b, h1, h2)
    a.parent == b.parent || return false
    abs(h1 - h2) <= 16.0f0 * eps(Float32) * max(abs(h1), abs(h2), 1.0f0) || return false
    # Unit normals: |a-b|^2 = 2(1-dot(a,b)). Avoid subtracting two
    # nearly equal Float32 values in the CPU coplanarity criterion.
    x, y, z = a.x - b.x, a.y - b.y, a.z - b.z
    return x*x + y*y + z*z < _GROUND_NORMAL_TOL2
end

@inline function _rastergpu_ground_stack!(nodes, heights, facets, duplicates,
                                         direction, base, n_hits, n_nodes)
    kept = 0
    prev = 0
    @inbounds for h in 1:n_hits
        idx = base + h
        token = Int(nodes[idx])
        height = heights[idx]
        hit = nodes[idx]
        if token > n_nodes
            facet = facets[token - n_nodes]
            if prev > n_nodes &&
               _rastergpu_ground_duplicate(facet, facets[prev - n_nodes], height, heights[base + kept])
                @atomic :monotonic duplicates[Int(facet.ground_index)] += Int32(1)
                continue
            end
            hit = UInt32(facet.parent) | _rastergpu_ground_side(facet, direction)
        end
        prev = token
        kept += 1
        nodes[base + kept] = hit
        heights[base + kept] = height
    end
    return Int32(kept)
end

@inline function _rastergpu_accept_link(to, from, to_hit, from_hit, above, pavement, ground)
    if ground isa Val{true}
        to_side, from_side = to_hit & _GROUND_SIDES, from_hit & _GROUND_SIDES
        if !iszero(to_side) || !iszero(from_side)
            # If the receiver is above the source, the ray travels in
            # +direction. The receiver must face back towards the source.
            return (iszero(from_side) || from_side == (above ? _GROUND_FRONT : _GROUND_BACK)) &&
                   (iszero(to_side) || to_side == (above ? _GROUND_BACK : _GROUND_FRONT))
        end
    end
    return @inbounds !(pavement[to] && pavement[from])
end
