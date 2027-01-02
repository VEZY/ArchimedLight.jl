struct ProjectionCacheContext
    cache_dir::String
    scene_key::UInt64
end

const HitRecord = Tuple{Float64,Int}
const FlatPoolInt = Int32

"""
    SmallHitStack

Compact per-pixel hit stack optimized for the common short-stack case.

The first two hits are stored directly in the struct, so pixels with 0-2 hits
do not allocate a separate heap vector. When a third hit arrives, the stack
"spills" to a regular `Vector{HitRecord}` stored in `spill`.

This is a tradeoff:
- small inline capacity keeps each occupied pixel stack compact
- larger inline capacity would reduce spills in dense canopies, but would make
  every stack heavier even when it only contains one or two hits

The current inline capacity of 2 is a conservative default, not a universal
optimum. Execution-policy experiments can override it with, for example,
`LightOptions(pixel_hit_stack_mode=SmallPixelHitStack)`.
"""
mutable struct SmallHitStack <: AbstractVector{HitRecord}
    len::Int32
    hit1::HitRecord
    hit2::HitRecord
    spill::Union{Nothing,Vector{HitRecord}}
end

SmallHitStack() = SmallHitStack(0, (0.0, 0), (0.0, 0), nothing)

"""
    DensePixelHits

Dense storage for per-pixel hit stacks. This avoids hashing pixel indices during
projection when the plotbox is small enough that a flat table is cheaper than a
`Dict`.
"""
struct DensePixelHits{S}
    stacks::Vector{Union{Nothing,S}}

    DensePixelHits{S}(stacks::Vector{Union{Nothing,S}}) where {S} = new{S}(stacks)
end

struct DenseUpperPixelHits
    heights::Vector{Float64}
    nodes::Vector{Int}
    occupied::Vector{Int}
end

mutable struct FlatPixelHitBuilder
    counts::Vector{Int}
    occupied::Vector{Int}
    total_hits::Int
    pixels::Vector{FlatPoolInt}
    heights::Vector{Float32}
    nodes::Vector{FlatPoolInt}
end

FlatPixelHitBuilder(n_pixels::Int) =
    FlatPixelHitBuilder(zeros(Int, n_pixels), Int[], 0, FlatPoolInt[], Float32[], FlatPoolInt[])

mutable struct FlatPixelHits
    starts::Vector{Int}
    counts::Vector{Int}
    occupied::Vector{Int}
    sorted::BitVector
    heights::Vector{Float32}
    nodes::Vector{FlatPoolInt}
end

struct FlatPixelHitStack <: AbstractVector{HitRecord}
    parent::FlatPixelHits
    pixel_idx::Int
end

struct UpperHitStack <: AbstractVector{HitRecord}
    parent::DenseUpperPixelHits
    pixel_idx::Int
end

mutable struct RasterScanlineScratch
    minY::Vector{Int}
    maxY::Vector{Int}
end

RasterScanlineScratch() = RasterScanlineScratch(Int[], Int[])

struct DirectionProjectionResult{PH}
    pixel_hits::PH
    node_hits::Dict{Int,Int}
    projected_mesh_area::Dict{Int,Float64}
    projected_pixels_area::Dict{Int,Float64}
end

struct DenseDirectionProjectionResult{PH}
    pixel_hits::PH
    node_hits::Vector{Int}
    projected_mesh_area::Vector{Float64}
    projected_pixels_area::Vector{Float64}
end

struct PerpendicularProjectionWorkspace
    vertices::Vector{StaticArrays.SVector{3,Float64}}
    used::Vector{Int}
    center::StaticArrays.SVector{3,Float64}
end

function PerpendicularProjectionWorkspace(vertices, faces)
    # Enumerate used vertices in index order without sorting or temporary
    # broadcast/reduction containers; this also keeps the constructor portable
    # to the browser compiler. Preserve the input coordinate arithmetic.
    mask = zeros(Bool, length(vertices))
    n_used = 0
    for face in faces, index in face
        i = Int(index)
        if !mask[i]
            mask[i] = true
            n_used += 1
        end
    end
    used = Vector{Int}(undef, n_used)
    cursor = 0
    for i in eachindex(mask)
        if mask[i]
            used[cursor += 1] = i
        end
    end
    xlo, ylo, zlo = vertices[used[1]]
    xhi, yhi, zhi = xlo, ylo, zlo
    for i in used
        x, y, z = vertices[i]
        xlo = min(xlo, x); xhi = max(xhi, x)
        ylo = min(ylo, y); yhi = max(yhi, y)
        zlo = min(zlo, z); zhi = max(zhi, z)
    end
    center = StaticArrays.SVector{3,Float64}((xlo + xhi) / 2,
        (ylo + yhi) / 2, (zlo + zhi) / 2)
    return PerpendicularProjectionWorkspace(
        fill(zero(StaticArrays.SVector{3,Float64}), length(vertices)), used, center,
    )
end

struct InterceptionSceneData
    vertices::Vector{StaticArrays.SVector{3,Float64}}
    faces::Vector{PlantGeom.Face3}
    face2node::Vector{Int}
    face2node_index::Vector{Int}
    node_ids::Vector{Int}
    node_index::Dict{Int,Int}
    plotbox
    projection_workspace::Union{Nothing,PerpendicularProjectionWorkspace}
    node_group::Dict{Int,String}
    node_group_by_index::Vector{String}
    pavement_node_mask::Vector{Bool}
    node_type::Dict{Int,String}
    node_type_by_index::Vector{String}
end

struct PreparedInterceptionData
    geometry::InterceptionSceneData
    # Owned by this geometry/grid, independently of evictable sky responses.
    zenith::Base.RefValue{Union{Nothing,Vector{Float64}}}
    node_interception_by_index::Vector{Union{Nothing,InterceptionModel}}
    node_transparency_by_index::Vector{Float64}
    virtual_nodes::Set{Int}
    virtual_node_mask::Vector{Bool}
    upper_hit::Bool
    cache_ctx::Union{Nothing,ProjectionCacheContext}
    emitter_par_power_per_node::Dict{Int,Float64}
    emitter_nir_power_per_node::Dict{Int,Float64}
    emitter_par_power_by_index::Vector{Float64}
    emitter_nir_power_by_index::Vector{Float64}
    emitter_power_per_band_per_node::Dict{String,Dict{Int,Float64}}
    emitter_power_per_band_by_index::Dict{String,Vector{Float64}}
    emitter_nodes::Set{Int}
    emitter_node_mask::Vector{Bool}
    component_area_per_node::Union{Nothing,Dict{Int,Float64}}
    absorption_par_per_node::Union{Nothing,Dict{Int,Float64}}
    absorption_nir_per_node::Union{Nothing,Dict{Int,Float64}}
end

mutable struct RasterGPUSceneData{P,EI,OP,B,VX,VY,VZ,F,N,T,M,I,C,S,H,O,G,A,SA,D,K,KC,TC,TF,TU,TO,E,R}
    prepared::P
    emitter_info::EI
    opaque::OP
    backend::B
    vertex_x_dev::VX
    vertex_y_dev::VY
    vertex_z_dev::VZ
    face_i_dev::F
    face_j_dev::F
    face_k_dev::F
    face2node_index_dev::N
    sort_by_face::Bool
    node_transparency_dev::T
    virtual_node_mask_dev::M
    pavement_node_mask_dev::M
    node_ids_dev::I
    counts_dev::C
    nodes_dev::S
    heights_dev::H
    overflow_dev::O
    node_counts_dev::G
    visible_counts_dev::C
    projected_mesh_area_dev::A
    projected_pixels_area_dev::A
    sector_area_dev::SA
    sky_counts_dev::Union{Nothing,C}
    sky_area_dev::Union{Nothing,SA}
    dense_edge_counts_dev::D
    edge_keys_dev::K
    edge_key_counts_dev::KC
    tile_counts_dev::TC
    tile_faces_dev::TU
    tile_unwrapped_i_dev::TF
    tile_unwrapped_j_dev::TF
    tile_overflow_dev::TO
    counts_host::Vector{Int32}
    nodes_host::Vector{UInt32}
    heights_host::Vector{Float32}
    overflow_host::Vector{Int32}
    node_counts_host::Vector{Int32}
    sector_area_host::Vector{Float32}
    dense_edge_counts_host::E
    edge_keys_host::Vector{UInt64}
    edge_key_counts_host::Vector{Int32}
    edge_compact_host::Vector{UInt64}
    tile_counts_host::Vector{Int32}
    tile_overflow_host::Vector{Int32}
    workgroupsize::Int
    max_hits_per_pixel::Int
    tile_size::Int
    tile_face_capacity::Int
    edge_accumulation::Symbol
    dense_edge_limit_bytes::Int
    validate::Bool
    config::R
    active_plotbox
    projection_area_scale::Float64
    vertex_x_host::Vector{Float32}
    vertex_y_host::Vector{Float32}
    vertex_z_host::Vector{Float32}
end

# One isbits argument shared by the binning and projection kernels. Passing
# the scalars separately exceeds Metal's buffer limit in the top-hit kernel.
struct RasterGPUProjectionParams
    dirx::Float32
    diry::Float32
    dirz::Float32
    origin_x::Float32
    origin_y::Float32
    pix_x::Float32
    pix_y::Float32
    pixel_area::Float32
    nx::Int
    ny::Int
    n_tiles_x::Int
    n_tiles_y::Int
    tile_size::Int
    tile_face_capacity::Int
    toricity::Bool
    area_ratio::Bool
    max_hits::Int
    n_nodes::Int
    accumulate_dense_edges::Bool
    sort_by_face::Bool
end
const RASTERGPU_FUSED_DENSE_MAX_HITS = 128
_rastergpu_fused_dense_supported(config::RasterGPUBackendConfig) =
    !(config.backend isa KernelAbstractions.CPU) &&
    config.max_hits_per_pixel <= RASTERGPU_FUSED_DENSE_MAX_HITS

function _rastergpu_direct_bins(data::RasterGPUSceneData)
    return data.opaque === nothing && !data.prepared.upper_hit &&
           data.tile_size == 1 &&
           isempty(data.prepared.emitter_nodes) &&
           _rastergpu_fused_dense_supported(data.config) &&
           length(data.nodes_dev) == 1 &&
           length(data.heights_dev) == 1
end

_rastergpu_use_fused_dense_edges(data::RasterGPUSceneData) =
    data.dense_edge_counts_dev !== nothing && _rastergpu_direct_bins(data)

function _emitter_source_node_map(
    prepared::PreparedInterceptionData,
    values::AbstractVector{<:Real},
)
    out = Dict{Int,Float64}()
    sizehint!(out, length(prepared.emitter_nodes))
    for nid in prepared.emitter_nodes
        @inbounds out[nid] = Float64(values[prepared.geometry.node_index[nid]])
    end
    return out
end

"""
Discrete Lambertian transfer accounting for scene emitters.

`sector_fraction` is the cosine- and solid-angle-weighted hemispherical
quadrature, normalized to one over the non-solar turtle sectors.
`received_fraction` maps `(receiver, source)` to the fraction of the source's
hemispherical emission intercepted by the first physical receiver.
`observed_fraction` stores non-consuming observations by virtual sensors along
the same rays. `escaped_fraction_per_node` stores the complementary fraction
which leaves the represented scene without a physical hit. For every source,
physical receiver plus escaped fractions sum to one; sensor observations do not
participate in that closure.
"""
struct EmitterTransferResult
    received_fraction::Dict{Tuple{Int,Int},Float64}
    observed_fraction::Dict{Tuple{Int,Int},Float64}
    escaped_fraction_per_node::Dict{Int,Float64}
    sector_fraction::Vector{Float64}
end

Base.IndexStyle(::Type{<:SmallHitStack}) = IndexLinear()
Base.size(stack::SmallHitStack) = (Int(stack.len),)
Base.length(stack::SmallHitStack) = Int(stack.len)

Base.IndexStyle(::Type{UpperHitStack}) = IndexLinear()
Base.size(stack::UpperHitStack) = (length(stack),)
Base.length(stack::UpperHitStack) = @inbounds(stack.parent.nodes[stack.pixel_idx] == 0 ? 0 : 1)

function Base.getindex(stack::UpperHitStack, i::Int)
    @boundscheck checkbounds(stack, i)
    @inbounds return (stack.parent.heights[stack.pixel_idx], stack.parent.nodes[stack.pixel_idx])
end

function Base.setindex!(stack::UpperHitStack, hit::HitRecord, i::Int)
    @boundscheck checkbounds(stack, i)
    @inbounds begin
        stack.parent.heights[stack.pixel_idx] = hit[1]
        stack.parent.nodes[stack.pixel_idx] = hit[2]
    end
    return stack
end

function Base.deleteat!(stack::UpperHitStack, i::Int)
    @boundscheck checkbounds(stack, i)
    @inbounds begin
        stack.parent.heights[stack.pixel_idx] = 0.0
        stack.parent.nodes[stack.pixel_idx] = 0
    end
    return stack
end

function Base.getindex(stack::SmallHitStack, i::Int)
    @boundscheck checkbounds(stack, i)
    if stack.spill === nothing
        return i == 1 ? stack.hit1 : stack.hit2
    end
    return stack.spill[i]
end

function Base.setindex!(stack::SmallHitStack, hit::HitRecord, i::Int)
    @boundscheck checkbounds(stack, i)
    if stack.spill === nothing
        if i == 1
            stack.hit1 = hit
        else
            stack.hit2 = hit
        end
    else
        stack.spill[i] = hit
    end
    return stack
end

function Base.push!(stack::SmallHitStack, hit::HitRecord)
    len = length(stack)
    if len == 0
        stack.hit1 = hit
    elseif len == 1
        stack.hit2 = hit
    elseif len == 2
        stack.spill = HitRecord[stack.hit1, stack.hit2, hit]
    else
        push!(stack.spill, hit)
    end
    stack.len = Int32(len + 1)
    return stack
end

function Base.deleteat!(stack::SmallHitStack, i::Int)
    @boundscheck checkbounds(stack, i)
    len = length(stack)
    if stack.spill === nothing
        if len == 1
            stack.hit1 = (0.0, 0)
        elseif i == 1
            stack.hit1 = stack.hit2
            stack.hit2 = (0.0, 0)
        else
            stack.hit2 = (0.0, 0)
        end
    else
        deleteat!(stack.spill, i)
        if len - 1 == 2
            stack.hit1 = stack.spill[1]
            stack.hit2 = stack.spill[2]
            stack.spill = nothing
        elseif len - 1 == 1
            stack.hit1 = stack.spill[1]
            stack.hit2 = (0.0, 0)
            stack.spill = nothing
        elseif len - 1 == 0
            stack.hit1 = (0.0, 0)
            stack.hit2 = (0.0, 0)
            stack.spill = nothing
        end
    end
    stack.len = Int32(len - 1)
    return stack
end

function Base.sort!(stack::SmallHitStack; by=identity, rev::Bool=false, alg=Base.DEFAULT_STABLE)
    len = length(stack)
    len <= 1 && return stack
    if stack.spill === nothing
        a = by(stack.hit1)
        b = by(stack.hit2)
        swap = rev ? (a < b) : (a > b)
        if swap
            stack.hit1, stack.hit2 = stack.hit2, stack.hit1
        end
        return stack
    end
    sort!(stack.spill; by=by, rev=rev, alg=alg)
    return stack
end

@inline _stack_hit(stack, i::Int) = stack[i]
@inline function _stack_hit(stack::SmallHitStack, i::Int)
    if stack.spill === nothing
        return i == 1 ? stack.hit1 : stack.hit2
    end
    return @inbounds stack.spill[i]
end

@inline _hit_sort_lt(a, b) = _hit_height(a) > _hit_height(b)

@inline function _sort_hit_stack!(stack::SmallHitStack)
    len = length(stack)
    len <= 1 && return stack
    if stack.spill === nothing
        if _hit_height(stack.hit1) < _hit_height(stack.hit2)
            stack.hit1, stack.hit2 = stack.hit2, stack.hit1
        end
        return stack
    end
    sort!(stack.spill; lt=_hit_sort_lt, alg=Base.Sort.MergeSort)
    return stack
end

@inline function _sort_small_hit_vector!(stack::Vector{HitRecord})
    @inbounds for i in 2:length(stack)
        x = stack[i]
        xh = _hit_height(x)
        j = i - 1
        while j >= 1 && _hit_height(stack[j]) < xh
            stack[j+1] = stack[j]
            j -= 1
        end
        stack[j+1] = x
    end
    return stack
end

@inline function _sort_hit_stack!(stack::Vector{HitRecord})
    len = length(stack)
    len <= 1 && return stack
    if len <= 8
        return _sort_small_hit_vector!(stack)
    end
    sort!(stack; lt=_hit_sort_lt, alg=Base.Sort.MergeSort)
    return stack
end

@inline function _sort_small_hit_stack!(stack::FlatPixelHitStack)
    len = length(stack)
    start = _flat_stack_start(stack)
    heights = stack.parent.heights
    nodes = stack.parent.nodes
    @inbounds for i in 2:len
        idx = start + i - 1
        xh = heights[idx]
        xn = nodes[idx]
        j = i - 1
        while j >= 1 && heights[start+j-1] < xh
            src = start + j - 1
            dst = src + 1
            heights[dst] = heights[src]
            nodes[dst] = nodes[src]
            j -= 1
        end
        dst = start + j
        heights[dst] = xh
        nodes[dst] = xn
    end
    return stack
end

@inline function _sort_hit_stack!(stack::FlatPixelHitStack)
    stack.parent.sorted[stack.pixel_idx] && return stack
    len = length(stack)
    if len <= 1
        stack.parent.sorted[stack.pixel_idx] = true
        return stack
    end
    if len <= 8
        _sort_small_hit_stack!(stack)
        stack.parent.sorted[stack.pixel_idx] = true
        return stack
    end
    _sort_small_hit_stack!(stack)
    stack.parent.sorted[stack.pixel_idx] = true
    return stack
end

@inline _sort_hit_stack!(stack) = sort!(stack, by=_hit_height, rev=true, alg=Base.Sort.MergeSort)
@inline _sort_hit_stack!(stack::UpperHitStack) = stack

function _sort_projection_pixel_stacks!(projection)
    for stack in values(projection.pixel_hits)
        length(stack) <= 1 && continue
        _sort_hit_stack!(stack)
    end
    return projection
end

@inline _stack_hit_height(stack, i::Int) = _hit_height(_stack_hit(stack, i))
@inline _stack_hit_node(stack, i::Int) = _hit_node(_stack_hit(stack, i))
@inline function _stack_hit_height(stack::UpperHitStack, i::Int)
    @boundscheck checkbounds(stack, i)
    return @inbounds stack.parent.heights[stack.pixel_idx]
end
@inline function _stack_hit_node(stack::UpperHitStack, i::Int)
    @boundscheck checkbounds(stack, i)
    return @inbounds stack.parent.nodes[stack.pixel_idx]
end
@inline function _stack_hit_height(stack::FlatPixelHitStack, i::Int)
    @boundscheck checkbounds(stack, i)
    return @inbounds Float64(stack.parent.heights[_flat_stack_start(stack)+i-1])
end
@inline function _stack_hit_node(stack::FlatPixelHitStack, i::Int)
    @boundscheck checkbounds(stack, i)
    return @inbounds Int(stack.parent.nodes[_flat_stack_start(stack)+i-1])
end

@inline function _same_emitter_origin_depth(a::Real, b::Real)
    scale = max(abs(Float64(a)), abs(Float64(b)), 1.0)
    return abs(Float64(a) - Float64(b)) <= 16 * eps(Float32) * scale
end

@inline function _duplicate_emitter_origin(stack, j::Int, src::Int)
    j <= firstindex(stack) && return false
    origin_height = _stack_hit_height(stack, j)
    @inbounds for k in (j-1):-1:firstindex(stack)
        hit_height = _stack_hit_height(stack, k)
        _same_emitter_origin_depth(hit_height, origin_height) || break
        _stack_hit_node(stack, k) == src && return true
    end
    return false
end

@inline function _accumulate_emitter_transfer_counts_dense!(
    edge_counts::Dict{UInt64,Int},
    observed_edge_counts::Dict{UInt64,Int},
    total_from::Dict{Int,Int},
    stack,
    emitter_node_mask::Vector{Bool},
    virtual_node_mask::Vector{Bool},
    node_ids::Vector{Int},
)
    @inbounds for j in eachindex(stack)
        src_idx = _stack_hit_node(stack, j)
        emitter_node_mask[src_idx] || continue
        _duplicate_emitter_origin(stack, j, src_idx) && continue
        origin_height = _stack_hit_height(stack, j)

        src = node_ids[src_idx]
        total_from[src] = get(total_from, src, 0) + 1

        to_idx = 0
        last_observer_idx = 0
        last_observer_height = 0.0
        for k in (j+1):length(stack)
            node_idx = _stack_hit_node(stack, k)
            hit_height = _stack_hit_height(stack, k)
            # Adjacent triangles of the emitting surface can contribute the
            # same node/depth hit to a raster pixel. Skip that duplicate origin,
            # but let a distinct surface of the same component occlude normally.
            node_idx == src_idx && _same_emitter_origin_depth(hit_height, origin_height) && continue
            if virtual_node_mask[node_idx]
                if node_idx != last_observer_idx || !_same_emitter_origin_depth(hit_height, last_observer_height)
                    edge = _pack_emitter_edge(node_ids[node_idx], src)
                    observed_edge_counts[edge] = get(observed_edge_counts, edge, 0) + 1
                    last_observer_idx = node_idx
                    last_observer_height = hit_height
                end
                continue
            end
            to_idx = node_idx
            break
        end
        to_idx == 0 && continue

        to = node_ids[to_idx]
        edge = _pack_emitter_edge(to, src)
        edge_counts[edge] = get(edge_counts, edge, 0) + 1
    end
    return nothing
end

@inline function _accumulate_emitter_transfer_counts_dense!(
    edge_counts::Dict{UInt64,Int},
    observed_edge_counts::Dict{UInt64,Int},
    total_from::Dict{Int,Int},
    stack::FlatPixelHitStack,
    emitter_node_mask::Vector{Bool},
    virtual_node_mask::Vector{Bool},
    node_ids::Vector{Int},
)
    start = _flat_stack_start(stack)
    nodes = stack.parent.nodes
    n_hits = length(stack)
    @inbounds for j in 0:(n_hits-1)
        src_idx = Int(nodes[start+j])
        emitter_node_mask[src_idx] || continue

        origin_height = Float64(stack.parent.heights[start+j])
        duplicate_origin = false
        for k in (j-1):-1:0
            hit_height = Float64(stack.parent.heights[start+k])
            _same_emitter_origin_depth(hit_height, origin_height) || break
            if Int(nodes[start+k]) == src_idx
                duplicate_origin = true
                break
            end
        end
        duplicate_origin && continue

        src = node_ids[src_idx]
        total_from[src] = get(total_from, src, 0) + 1

        to_idx = 0
        last_observer_idx = 0
        last_observer_height = 0.0
        for k in (j+1):(n_hits-1)
            node_idx = Int(nodes[start+k])
            hit_height = Float64(stack.parent.heights[start+k])
            node_idx == src_idx && _same_emitter_origin_depth(hit_height, origin_height) && continue
            if virtual_node_mask[node_idx]
                if node_idx != last_observer_idx || !_same_emitter_origin_depth(hit_height, last_observer_height)
                    edge = _pack_emitter_edge(node_ids[node_idx], src)
                    observed_edge_counts[edge] = get(observed_edge_counts, edge, 0) + 1
                    last_observer_idx = node_idx
                    last_observer_height = hit_height
                end
                continue
            end
            to_idx = node_idx
            break
        end
        to_idx == 0 && continue

        to = node_ids[to_idx]
        edge = _pack_emitter_edge(to, src)
        edge_counts[edge] = get(edge_counts, edge, 0) + 1
    end
    return nothing
end

@inline function _accumulate_visible_area_dense!(
    visible_area::Vector{Float64},
    projection::DenseDirectionProjectionResult,
    stack::UpperHitStack,
    options::LightOptions,
    pixel_area::Float64,
    virtual_node_mask::Vector{Bool},
    node_transparency_by_index::Vector{Float64},
)
    isempty(stack) && return nothing
    node_idx = _stack_hit_node(stack, 1)
    intercepted_fraction = 1.0 - node_transparency_by_index[node_idx]
    intercepted_fraction > 0.0 || return nothing
    ratio = _projection_area_ratio(projection, options, node_idx)
    visible_area[node_idx] += pixel_area * intercepted_fraction * ratio
    return nothing
end

@inline function _accumulate_visible_area_dense!(
    visible_area::Vector{Float64},
    projection::DenseDirectionProjectionResult,
    stack,
    options::LightOptions,
    pixel_area::Float64,
    virtual_node_mask::Vector{Bool},
    node_transparency_by_index::Vector{Float64},
)
    @inbounds for hit in stack
        node_idx = _hit_node(hit)
        if virtual_node_mask[node_idx]
            ratio = _projection_area_ratio(projection, options, node_idx)
            visible_area[node_idx] += pixel_area * ratio
            continue
        end

        transparency = node_transparency_by_index[node_idx]
        intercepted_fraction = 1.0 - transparency
        if intercepted_fraction > 0.0
            ratio = _projection_area_ratio(projection, options, node_idx)
            visible_area[node_idx] += pixel_area * intercepted_fraction * ratio
        end
        transparency > 0.0 || break
    end
    return nothing
end

@inline function _accumulate_visible_area_dense!(
    visible_area::Vector{Float64},
    projection::DenseDirectionProjectionResult,
    stack::FlatPixelHitStack,
    options::LightOptions,
    pixel_area::Float64,
    virtual_node_mask::Vector{Bool},
    node_transparency_by_index::Vector{Float64},
)
    start = _flat_stack_start(stack)
    nodes = stack.parent.nodes
    n_hits = length(stack)
    @inbounds for h in 0:(n_hits-1)
        node_idx = Int(nodes[start+h])
        if virtual_node_mask[node_idx]
            ratio = _projection_area_ratio(projection, options, node_idx)
            visible_area[node_idx] += pixel_area * ratio
            continue
        end

        transparency = node_transparency_by_index[node_idx]
        intercepted_fraction = 1.0 - transparency
        if intercepted_fraction > 0.0
            ratio = _projection_area_ratio(projection, options, node_idx)
            visible_area[node_idx] += pixel_area * intercepted_fraction * ratio
        end
        transparency > 0.0 || break
    end
    return nothing
end

# Dense tables avoid hash traffic on packed canopies, but above this size the empty-cell
# overhead starts to outweigh the benefit on sparse scenes.
const _DENSE_PIXEL_HITS_MAX_CELLS = 500_000
const _AUTO_VECTOR_PIXEL_HITS_MIN_CELLS = 300_000

DensePixelHits(::Type{S}, n::Int) where {S} =
    DensePixelHits{S}(Vector{Union{Nothing,S}}(nothing, n))
function DenseUpperPixelHits(n::Int)
    occupied = Int[]
    # Dense upper-hit tables already commit to per-pixel arrays, so reserving
    # the occupied index list up front avoids repeated growth in the hot append path.
    sizehint!(occupied, n)
    return DenseUpperPixelHits(zeros(Float64, n), zeros(Int, n), occupied)
end

Base.get(pixel_hits::DensePixelHits, idx::Int, default) =
    (1 <= idx <= length(pixel_hits.stacks) && pixel_hits.stacks[idx] !== nothing) ? pixel_hits.stacks[idx] : default

Base.get(pixel_hits::DenseUpperPixelHits, idx::Int, default) =
    (1 <= idx <= length(pixel_hits.nodes) && pixel_hits.nodes[idx] != 0) ? UpperHitStack(pixel_hits, idx) : default

function Base.get!(f::Function, pixel_hits::DensePixelHits, idx::Int)
    stack = pixel_hits.stacks[idx]
    if stack === nothing
        stack = f()
        pixel_hits.stacks[idx] = stack
    end
    return stack
end

function Base.delete!(pixel_hits::DensePixelHits, idx::Int)
    1 <= idx <= length(pixel_hits.stacks) && (pixel_hits.stacks[idx] = nothing)
    return pixel_hits
end

function Base.delete!(pixel_hits::DenseUpperPixelHits, idx::Int)
    if 1 <= idx <= length(pixel_hits.nodes)
        pixel_hits.heights[idx] = 0.0
        pixel_hits.nodes[idx] = 0
    end
    return pixel_hits
end

Base.values(pixel_hits::DensePixelHits) = (stack for stack in pixel_hits.stacks if stack !== nothing)
Base.values(pixel_hits::DenseUpperPixelHits) =
    (UpperHitStack(pixel_hits, idx) for idx in pixel_hits.occupied if pixel_hits.nodes[idx] != 0)

Base.IndexStyle(::Type{FlatPixelHitStack}) = IndexLinear()
Base.size(stack::FlatPixelHitStack) = (length(stack),)
Base.length(stack::FlatPixelHitStack) = stack.parent.counts[stack.pixel_idx]

@inline _flat_stack_start(stack::FlatPixelHitStack) = stack.parent.starts[stack.pixel_idx]

function Base.getindex(stack::FlatPixelHitStack, i::Int)
    @boundscheck checkbounds(stack, i)
    idx = _flat_stack_start(stack) + i - 1
    return (Float64(stack.parent.heights[idx]), Int(stack.parent.nodes[idx]))
end

function Base.setindex!(stack::FlatPixelHitStack, hit::HitRecord, i::Int)
    @boundscheck checkbounds(stack, i)
    idx = _flat_stack_start(stack) + i - 1
    stack.parent.heights[idx] = Float32(hit[1])
    stack.parent.nodes[idx] = FlatPoolInt(hit[2])
    stack.parent.sorted[stack.pixel_idx] = false
    return stack
end

function Base.deleteat!(stack::FlatPixelHitStack, i::Int)
    @boundscheck checkbounds(stack, i)
    count = length(stack)
    start = _flat_stack_start(stack)
    @inbounds for pos in i:(count-1)
        src = start + pos
        dst = start + pos - 1
        stack.parent.heights[dst] = stack.parent.heights[src]
        stack.parent.nodes[dst] = stack.parent.nodes[src]
    end
    stack.parent.counts[stack.pixel_idx] = count - 1
    return stack
end

Base.get(pixel_hits::FlatPixelHits, idx::Int, default) =
    (1 <= idx <= length(pixel_hits.counts) && pixel_hits.counts[idx] > 0) ? FlatPixelHitStack(pixel_hits, idx) : default

function Base.delete!(pixel_hits::FlatPixelHits, idx::Int)
    if 1 <= idx <= length(pixel_hits.counts)
        pixel_hits.counts[idx] = 0
        pixel_hits.sorted[idx] = false
    end
    return pixel_hits
end

Base.values(pixel_hits::FlatPixelHits) =
    (FlatPixelHitStack(pixel_hits, idx) for idx in pixel_hits.occupied if pixel_hits.counts[idx] > 0)

@inline _use_dense_pixel_hits(plotbox) = (plotbox.nx * plotbox.ny) <= _DENSE_PIXEL_HITS_MAX_CELLS

"""
    _pixel_hit_stack_policy(options)

Return the typed pixel-hit stack storage policy.

Text from an ARCHIMED configuration file is converted to
[`PixelHitStackPolicy`](@ref) by [`read_options`](@ref). The raster runtime does
not interpret strings.

With `AutoPixelHitStack`, finite CPU loops can reuse flat storage when
each projection is consumed before computing the next direction. See
`_raster_hit_workspace` for the conditions that allow reuse.

For independent projections, `AutoPixelHitStack` keeps `SmallHitStack` for sparse and
mid-density cases, but switches to the legacy `Vector{HitRecord}` storage when
the plot raster is large enough that dense canopies are likely to spill
`SmallHitStack` constantly. This favors large toric canopies like the bundled
coffee example without changing the behavior for the smaller regression
fixtures.
"""
@inline _pixel_hit_stack_policy(options::LightOptions) = options.pixel_hit_stack_mode

@inline function _pixel_hit_stack_type(options::LightOptions)
    policy = _pixel_hit_stack_policy(options)
    return policy == VectorPixelHitStack ? Vector{HitRecord} : SmallHitStack
end

@inline function _pixel_hit_stack_type(options::LightOptions, plotbox)
    policy = _pixel_hit_stack_policy(options)
    if policy == AutoPixelHitStack
        n_cells = plotbox.nx * plotbox.ny
        if n_cells >= _AUTO_VECTOR_PIXEL_HITS_MIN_CELLS && _use_dense_pixel_hits(plotbox)
            return Vector{HitRecord}
        end
        return SmallHitStack
    end
    return policy == VectorPixelHitStack ? Vector{HitRecord} : SmallHitStack
end

@inline _new_hit_stack(::Type{SmallHitStack}) = SmallHitStack()
@inline _new_hit_stack(::Type{Vector{HitRecord}}) = HitRecord[]

function _pixel_hits_table(::Type{S}, dense::Bool, plotbox) where {S}
    if dense
        return DensePixelHits(S, plotbox.nx * plotbox.ny)
    end
    return Dict{Int,S}()
end

function _pixel_hits_table(::Type{S}, dense::Bool, plotbox, upper_hit::Bool) where {S}
    if dense && upper_hit
        return DenseUpperPixelHits(plotbox.nx * plotbox.ny)
    end
    return _pixel_hits_table(S, dense, plotbox)
end

@inline function _append_hit!(pixel_hits, idx::Int, hit::HitRecord, stack_type::Type)
    h = get!(pixel_hits, idx) do
        _new_hit_stack(stack_type)
    end
    push!(h, hit)
    return nothing
end

@inline function _append_upper_hit!(pixel_hits, idx::Int, hit::HitRecord, stack_type::Type)
    h = get!(pixel_hits, idx) do
        _new_hit_stack(stack_type)
    end
    if isempty(h)
        push!(h, hit)
    elseif hit[1] > _stack_hit_height(h, 1)
        h[1] = hit
    end
    return nothing
end

@inline function _append_upper_hit!(pixel_hits::DenseUpperPixelHits, idx::Int, hit::HitRecord, ::Type)
    @inbounds begin
        if pixel_hits.nodes[idx] == 0
            pixel_hits.heights[idx] = hit[1]
            pixel_hits.nodes[idx] = hit[2]
            push!(pixel_hits.occupied, idx)
        elseif hit[1] > pixel_hits.heights[idx]
            pixel_hits.heights[idx] = hit[1]
            pixel_hits.nodes[idx] = hit[2]
        end
    end
    return nothing
end

@inline function _append_hit!(pixel_hits::FlatPixelHitBuilder, idx::Int, hit::HitRecord, ::Type)
    if pixel_hits.counts[idx] == 0
        push!(pixel_hits.occupied, idx)
    end
    push!(pixel_hits.pixels, FlatPoolInt(idx))
    push!(pixel_hits.heights, Float32(hit[1]))
    push!(pixel_hits.nodes, FlatPoolInt(hit[2]))
    pixel_hits.counts[idx] += 1
    pixel_hits.total_hits += 1
    return nothing
end

@inline function _append_upper_hit!(pixel_hits::FlatPixelHitBuilder, idx::Int, hit::HitRecord, ::Type)
    error("FlatPixelHitBuilder does not support upper-hit mode.")
end

# Streaming loops consume a direction completely before reusing its buffers.
# A page maps 16 consecutive pixels to a contiguous range in the existing
# flat pool. Bound the page directory to 4 MiB even for very low sun angles.
const _HIT_PAGE_SIZE = 16
const _MAX_PAGED_CELLS = _HIT_PAGE_SIZE * (4 * 1024^2 ÷ sizeof(FlatPoolInt))

struct RasterHitWorkspace
    pages::Vector{FlatPoolInt}
    sparse_slots::Dict{Int,Int}
    builder::FlatPixelHitBuilder
    hits::FlatPixelHits
end

function _raster_hit_workspace(prepared, options, opaque_ground)
    if options.toricity || prepared.upper_hit || prepared.cache_ctx !== nothing ||
       options.pixel_hit_stack_mode != AutoPixelHitStack || options.debug_drop_leading_hit !== nothing ||
       opaque_ground !== nothing || !isempty(prepared.emitter_nodes) ||
       length(prepared.geometry.node_ids) > typemax(FlatPoolInt)
        return nothing
    end
    builder = FlatPixelHitBuilder(0)
    hits = FlatPixelHits(Int[], builder.counts, builder.occupied, BitVector(), Float32[], FlatPoolInt[])
    return RasterHitWorkspace(FlatPoolInt[], Dict{Int,Int}(), builder, hits)
end

function _reset_hits!(work::RasterHitWorkspace, cells)
    # For larger grids, map only touched pixels to slots and keep using
    # the same flat buffers. An empty page directory selects this mode.
    empty!(work.sparse_slots)
    pages = cells <= _MAX_PAGED_CELLS ? cld(cells, _HIT_PAGE_SIZE) : 0
    fill!(resize!(work.pages, pages), 0)
    builder = work.builder
    empty!(builder.counts)
    empty!(builder.occupied)
    empty!(builder.pixels)
    empty!(builder.heights)
    empty!(builder.nodes)
    builder.total_hits = 0
    return work
end

# Finite grids can have large empty regions at low solar elevation. Index
# the flat pool by compact slots assigned in order of first contact.
@inline function _hit_slot!(work::RasterHitWorkspace, idx::Int)
    counts = work.builder.counts
    if isempty(work.pages)
        slot = get!(work.sparse_slots, idx, length(counts) + 1)
        slot > length(counts) && push!(counts, 0)
        return slot
    end
    page = (idx - 1) ÷ _HIT_PAGE_SIZE + 1
    base = Int(@inbounds work.pages[page])
    if iszero(base)
        base = length(counts) + 1
        resize!(counts, base + _HIT_PAGE_SIZE - 1)
        @inbounds for k in base:(base+_HIT_PAGE_SIZE-1)
            counts[k] = 0
        end
        @inbounds work.pages[page] = FlatPoolInt(base)
    end
    return base + (idx - 1) % _HIT_PAGE_SIZE
end

@inline function _append_hit!(work::RasterHitWorkspace, idx::Int, hit::HitRecord, policy::Type)
    slot = _hit_slot!(work, idx)
    # The rasterizer computes the depth in Float32 before widening it to
    # HitRecord, so the existing flat pool stores the original depth exactly.
    _append_hit!(work.builder, slot, hit, policy)
end

Base.values(work::RasterHitWorkspace) = values(work.hits)
function Base.get(work::RasterHitWorkspace, idx::Int, default)
    idx > 0 || return default
    if isempty(work.pages)
        return get(work.hits, get(work.sparse_slots, idx, 0), default)
    end
    base = Int(get(work.pages, (idx - 1) ÷ _HIT_PAGE_SIZE + 1, 0))
    iszero(base) && return default
    slot = base + (idx - 1) % _HIT_PAGE_SIZE
    return get(work.hits, slot, default)
end

function _finalize_flat_pixel_hits(builder::FlatPixelHitBuilder, reuse=nothing)
    n_pixels = length(builder.counts)
    total_hits = builder.total_hits
    if reuse === nothing
        # A standalone projection (e.g. the moving sun) owns exact-size arrays.
        starts = zeros(Int, n_pixels)
        heights = Vector{Float32}(undef, total_hits)
        nodes = Vector{FlatPoolInt}(undef, total_hits)
    else
        starts = resize!(reuse.starts, n_pixels)
        heights = resize!(reuse.heights, total_hits)
        nodes = resize!(reuse.nodes, total_hits)
        fill!(resize!(reuse.sorted, n_pixels), false)
    end

    cursor = 1
    counts = builder.counts
    occupied = builder.occupied
    @inbounds for idx in occupied
        count = counts[idx]
        starts[idx] = cursor
        counts[idx] = cursor
        cursor += count
    end

    pixels = builder.pixels
    @inbounds for pos in eachindex(pixels)
        idx = Int(pixels[pos])
        out = counts[idx]
        heights[out] = builder.heights[pos]
        nodes[out] = builder.nodes[pos]
        counts[idx] = out + 1
    end
    @inbounds for idx in occupied
        counts[idx] -= starts[idx]
        # The sparse path used a stable merge sort for deep stacks. Avoid
        # quadratic insertion work when a whole crown overlaps one pixel.
        if reuse !== nothing && counts[idx] > 32
            sort!(FlatPixelHitStack(reuse, idx); lt=_hit_sort_lt, alg=Base.Sort.MergeSort)
            reuse.sorted[idx] = true
        end
    end
    reuse === nothing || return reuse
    return FlatPixelHits(starts, counts, occupied, falses(n_pixels), heights, nodes)
end

function _dense_float_node_map(node_ids::Vector{Int}, values::Vector{Float64})
    out = Dict{Int,Float64}()
    @inbounds for i in eachindex(node_ids)
        v = values[i]
        v == 0.0 && continue
        out[node_ids[i]] = v
    end
    return out
end

function _dense_int_node_map(node_ids::Vector{Int}, values::Vector{Int})
    out = Dict{Int,Int}()
    @inbounds for i in eachindex(node_ids)
        v = values[i]
        v == 0 && continue
        out[node_ids[i]] = v
    end
    return out
end

function _all_dense_float_node_map(node_ids::Vector{Int}, values::Vector{Float64})
    out = Dict{Int,Float64}()
    sizehint!(out, length(node_ids))
    @inbounds for i in eachindex(node_ids)
        out[node_ids[i]] = values[i]
    end
    return out
end

function _all_dense_int_node_map(node_ids::Vector{Int}, values::Vector{Int})
    out = Dict{Int,Int}()
    sizehint!(out, length(node_ids))
    @inbounds for i in eachindex(node_ids)
        out[node_ids[i]] = values[i]
    end
    return out
end

function _first_order_result_from_dense(
    node_ids::Vector{Int},
    projected_area_per_node::Vector{Float64},
    incident_power_par::Vector{Float64},
    incident_power_nir::Vector{Float64},
    hits_per_node::Vector{Int},
    materialize_public::Bool=true,
    ;
    emitter_escaped_power::SpectralNodeValues=SpectralNodeValues(
        Dict{Int,Float64}(),
        Dict{Int,Float64}(),
    ),
)
    projected_area_map =
        materialize_public ? _all_dense_float_node_map(node_ids, projected_area_per_node) : Dict{Int,Float64}()
    incident_par_map =
        materialize_public ? _all_dense_float_node_map(node_ids, incident_power_par) : Dict{Int,Float64}()
    incident_nir_map =
        materialize_public ? _all_dense_float_node_map(node_ids, incident_power_nir) : Dict{Int,Float64}()
    hits_map =
        materialize_public ? _all_dense_int_node_map(node_ids, hits_per_node) : Dict{Int,Int}()
    return FirstOrderResult(
        projected_area_map,
        SpectralNodeValues(
            incident_par_map,
            incident_nir_map,
        ),
        hits_map,
        emitter_escaped_power,
        DenseFirstOrderResult(
            node_ids,
            projected_area_per_node,
            DenseSpectralNodeValues(incident_power_par, incident_power_nir),
            hits_per_node,
        ),
    )
end

function _materialize_first_order_result(first::FirstOrderResult)
    dense = first.dense
    dense === nothing && return first
    expected = length(dense.node_ids)
    if length(first.projected_area_per_node) == expected &&
       length(first.incident_power.par) == expected &&
       length(first.incident_power.nir) == expected &&
       length(first.hits_per_node) == expected
        return first
    end
    return _first_order_result_from_dense(
        dense.node_ids,
        dense.projected_area_per_node,
        dense.incident_power.par,
        dense.incident_power.nir,
        dense.hits_per_node,
        true,
        emitter_escaped_power=first.emitter_escaped_power,
    )
end

function _as_bool_local(x, default::Bool)
    x === nothing && return default
    x isa Bool && return x
    x isa Number && return x != 0
    x isa String && return lowercase(strip(x)) in ("1", "true", "yes", "y", "on")
    return default
end

function _normalize_group_name_local(x)
    s = strip(string(x))
    isempty(s) && return s
    s = replace(s, r"^#\[[^\]]+\]\s*" => "")
    strip(s)
end

function _cfg_toricity(options::LightOptions)
    options.toricity
end

function _cfg_debug_drop_leading_hit(options::LightOptions)
    options.debug_drop_leading_hit
end

function _apply_debug_drop_leading_hit!(
    pixel_hits,
    node_hits,
    projected_pixels_area,
    plotbox,
    options::LightOptions,
)
    spec = _cfg_debug_drop_leading_hit(options)
    spec === nothing && return nothing
    idx = spec.x + 1 + spec.y * plotbox.nx
    stack = get(pixel_hits, idx, nothing)
    (stack === nothing || isempty(stack)) && return nothing

    _sort_hit_stack!(stack)
    top_nid = _stack_hit_node(stack, 1)
    top_nid == spec.node_id || return nothing

    deleteat!(stack, 1)
    isempty(stack) && delete!(pixel_hits, idx)
    node_hits[top_nid] = max(0, get(node_hits, top_nid, 0) - 1)
    projected_pixels_area[top_nid] =
        max(0.0, get(projected_pixels_area, top_nid, 0.0) - plotbox.pixel_area)
    return nothing
end

function _apply_debug_drop_leading_hit!(
    pixel_hits,
    node_hits::Vector{Int},
    projected_pixels_area::Vector{Float64},
    plotbox,
    options::LightOptions,
    node_ids::Vector{Int},
)
    spec = _cfg_debug_drop_leading_hit(options)
    spec === nothing && return nothing
    idx = spec.x + 1 + spec.y * plotbox.nx
    stack = get(pixel_hits, idx, nothing)
    (stack === nothing || isempty(stack)) && return nothing

    _sort_hit_stack!(stack)
    top_idx = _stack_hit_node(stack, 1)
    node_ids[top_idx] == spec.node_id || return nothing

    deleteat!(stack, 1)
    isempty(stack) && delete!(pixel_hits, idx)
    node_hits[top_idx] = max(0, node_hits[top_idx] - 1)
    projected_pixels_area[top_idx] =
        max(0.0, projected_pixels_area[top_idx] - plotbox.pixel_area)
    return nothing
end

function _is_sensor_interception(interception::InterceptionModel)
    interception.sensor || return lowercase(strip(interception.model)) == "virtualsensor"
    return true
end

function _virtual_sensor_node_ids(node_group::Dict{Int,String}, node_type::Dict{Int,String}, models::LightModels)
    out = Set{Int}()
    for (nid, g) in node_group
        type_model = _type_model(models, _normalize_group_name_local(g), strip(get(node_type, nid, "")))
        type_model === nothing && continue
        interception = type_model.interception
        interception === nothing && continue
        _is_sensor_interception(interception) || continue
        push!(out, nid)
    end
    out
end

function _virtual_sensor_node_ids(geometry::InterceptionSceneData, models::LightModels)
    out = Set{Int}()
    @inbounds for i in eachindex(geometry.node_ids)
        g = geometry.node_group_by_index[i]
        type_model = _type_model(models, _normalize_group_name_local(g), strip(geometry.node_type_by_index[i]))
        type_model === nothing && continue
        interception = type_model.interception
        interception === nothing && continue
        _is_sensor_interception(interception) || continue
        push!(out, geometry.node_ids[i])
    end
    return out
end

function _virtual_sensor_node_ids(geometry::InterceptionSceneData, node_interception_by_index::Vector{Union{Nothing,InterceptionModel}})
    out = Set{Int}()
    @inbounds for i in eachindex(geometry.node_ids)
        interception = node_interception_by_index[i]
        interception === nothing && continue
        _is_sensor_interception(interception) || continue
        push!(out, geometry.node_ids[i])
    end
    return out
end

function _has_sensor_models(models::LightModels)
    for group_model in values(models)
        for type_model in values(group_model.types)
            interception = type_model.interception
            interception === nothing && continue
            _is_sensor_interception(interception) && return true
        end
    end
    return false
end

function _ignored_group_types(models::LightModels)
    out = Dict{String,Set{String}}()
    for group_model in values(models)
        group = _normalize_group_name_local(group_model.group)
        isempty(group) && continue
        for (type_name, type_model) in group_model.types
            interception = type_model.interception
            interception === nothing && continue
            lowercase(strip(interception.model)) == "ignore" || continue
            tname = strip(type_name)
            isempty(tname) && continue
            s = get!(out, group) do
                Set{String}()
            end
            push!(s, tname)
        end
    end
    out
end

function _is_ignored_node(node_id::Int, scene::PlantGeom.SceneGeometry, ignored::Dict{String,Set{String}})
    isempty(ignored) && return false
    g = _normalize_group_name_local(_scene_group(scene, node_id, ""))
    t = strip(_scene_type(scene, node_id, ""))
    return haskey(ignored, g) && (t in ignored[g])
end

function _is_ignored_node_metadata(group::AbstractString, type_name::AbstractString, ignored::Dict{String,Set{String}})
    isempty(ignored) && return false
    g = _normalize_group_name_local(group)
    t = strip(type_name)
    return haskey(ignored, g) && (t in ignored[g])
end

function _ignored_node_ids(scene::PlantGeom.SceneGeometry, node_ids, ignored::Dict{String,Set{String}})
    out = Set{Int}()
    isempty(ignored) && return out
    for nid in node_ids
        _is_ignored_node(nid, scene, ignored) && push!(out, nid)
    end
    return out
end

function _ignored_node_ids(
    node_ids,
    node_group::Dict{Int,String},
    node_type::Dict{Int,String},
    ignored::Dict{String,Set{String}},
)
    out = Set{Int}()
    isempty(ignored) && return out
    for nid in node_ids
        _is_ignored_node_metadata(get(node_group, nid, ""), get(node_type, nid, ""), ignored) && push!(out, nid)
    end
    return out
end

function _scene_type_from_mtg_node(node, default="")
    for key in (:type, :Type, :functional_type, :functionalType, :organ_type, :organType)
        v = _mtg_node_attr(node, key)
        if v !== nothing
            s = strip(string(v))
            isempty(s) || return s
        end
    end
    node === nothing && return default
    s = string(MultiScaleTreeGraph.symbol(node))
    isempty(s) ? default : s
end

function _scene_group_type_maps(scene::PlantGeom.SceneGeometry, node_ids; object_values=nothing)
    node_group = Dict{Int,String}()
    node_type = Dict{Int,String}()
    wanted = Set{Int}(Int(nid) for nid in node_ids)

    if scene.mtg !== nothing
        inherited_group = Dict{Int,String}()
        MultiScaleTreeGraph.traverse!(scene.mtg) do node
            nid = MultiScaleTreeGraph.node_id(node)
            local_group = nothing
            for key in (:group, :functional_group)
                local_group = _mtg_node_attr(node, key)
                local_group === nothing || break
            end
            parent_group = ""
            if !MultiScaleTreeGraph.isroot(node)
                parent_node = MultiScaleTreeGraph.parent(node)
                parent_node === nothing || (parent_group = get(inherited_group, MultiScaleTreeGraph.node_id(parent_node), ""))
            end
            group = local_group === nothing ? parent_group : string(local_group)
            inherited_group[nid] = group
            if nid in wanted
                node_group[nid] = group
                node_type[nid] = _scene_type_from_mtg_node(node, "")
                object_values === nothing || _node_metadata_object_value!(object_values, node)
            end
            return nothing
        end
    end

    for nid in wanted
        # The traversal already covered the whole MTG. Missing IDs (including
        # geometry-only scenes) have the same empty defaults as a failed lookup.
        haskey(node_group, nid) || (node_group[nid] = "")
        haskey(node_type, nid) || (node_type[nid] = "")
    end

    return node_group, node_type
end

function _emitter_gamma_coefficients(emitter::EmitterModel)
    coefficients = Dict{String,Float64}()
    gamma = emitter.gamma
    get(gamma.extras, "__has_par", true) && (coefficients["PAR"] = gamma.par)
    get(gamma.extras, "__has_nir", true) && (coefficients["NIR"] = gamma.nir)
    for (name, raw_value) in gamma.extras
        band = uppercase(strip(String(name)))
        (isempty(band) || startswith(band, "__") || band == "TIR") && continue
        value = try
            _as_float(raw_value, NaN)
        catch
            NaN
        end
        isfinite(value) || continue
        coefficients[band] = value
    end
    return coefficients
end

@inline function _is_active_lambertian_emitter(emitter)
    emitter === nothing && return false
    lowercase(strip(emitter.model)) == "lambertianemitter" || return false
    return emitter.radiance > 0.0
end

function _resolved_type_key(group_model::GroupModel, type_name::AbstractString)
    key = String(type_name)
    haskey(group_model.types, key) && return key
    haskey(group_model.types, "*") && return "*"

    stripped = lowercase(strip(key))
    if length(group_model.types) == 1 && (isempty(stripped) || stripped == "mesh")
        return first(keys(group_model.types))
    end

    if stripped == "mesh"
        first_key = nothing
        first_sig = nothing
        equivalent = true
        for (type_key, type_model) in group_model.types
            sig = (
                interception=
                if type_model.interception === nothing
                    nothing
                else
                    interception = type_model.interception
                    (
                        interception.use,
                        interception.model,
                        interception.transparency,
                        interception.optical_properties === nothing ? nothing :
                        (
                            interception.optical_properties.par,
                            interception.optical_properties.nir,
                            interception.optical_properties.extras,
                        ),
                    )
                end,
                emitter=
                if type_model.light_emitter === nothing
                    nothing
                else
                    emitter = type_model.light_emitter
                    (
                        emitter.model,
                        emitter.radiance,
                        emitter.gamma.par,
                        emitter.gamma.nir,
                        emitter.gamma.extras,
                    )
                end,
            )
            # Preserved optical metadata may contain `missing`; comparison
            # must still produce a Boolean for this fallback decision.
            if first_sig === nothing
                first_key = type_key
                first_sig = sig
            elseif !isequal(sig, first_sig)
                equivalent = false
                break
            end
        end
        equivalent && first_key !== nothing && return first_key
    end

    return nothing
end

function _type_model(models::LightModels, group::AbstractString, type_name::AbstractString)
    for group_key in (String(group), "*")
        haskey(models, group_key) || continue
        group_model = models[group_key]
        resolved = _resolved_type_key(group_model, type_name)
        resolved === nothing || return group_model.types[resolved]
    end
    return nothing
end

function _resolved_node_interception_models(geometry::InterceptionSceneData, models::LightModels)
    out = Vector{Union{Nothing,InterceptionModel}}(undef, length(geometry.node_ids))
    @inbounds for i in eachindex(geometry.node_ids)
        group = geometry.node_group_by_index[i]
        type_name0 = geometry.node_type_by_index[i]
        type_name = isempty(type_name0) && group == "pavement" ? "Cobblestone" : type_name0
        type_model = _type_model(models, _normalize_group_name_local(group), strip(type_name))
        out[i] = type_model === nothing ? nothing : type_model.interception
    end
    return out
end

function _validate_scene_models(scene::PlantGeom.SceneGeometry, face2node::Vector{Int}, models::LightModels, ignored::Dict{String,Set{String}})
    missing = Set{Tuple{String,String}}()
    node_ids = unique(face2node)
    node_group, node_type = _scene_group_type_maps(scene, node_ids)
    ignored_nodes = _ignored_node_ids(node_ids, node_group, node_type, ignored)
    for nid in node_ids
        nid in ignored_nodes && continue
        group = strip(get(node_group, nid, ""))
        type_name = strip(get(node_type, nid, ""))
        _type_model(models, group, type_name) === nothing && push!(missing, (group, type_name))
    end
    isempty(missing) && return nothing
    details = join(["($(repr(g)), $(repr(t)))" for (g, t) in sort!(collect(missing))], ", ")
    error("Missing models for simulated geometry nodes: $details")
end

# Empty group names also participate in the model resolver's fallback.
_has_active_emitters(models) = any(group -> any(type -> _is_active_lambertian_emitter(type.light_emitter),
    values(group.types)), values(models))

function _use_upper_hit_pixel_table(models::LightModels, options::LightOptions)
    # First-order interception uses the upper hit unless downstream transfer
    # logic requires the full per-pixel stack.
    if options.scattering
        return false
    end
    _has_sensor_models(models) && return false
    _has_active_emitters(models) && return false
    return true
end

function _emitter_power_per_band_per_node(
    scene::PlantGeom.SceneGeometry,
    models::LightModels,
    node_group=nothing,
    node_type=nothing,
)
    power_per_band = Dict{String,Dict{Int,Float64}}()
    _has_active_emitters(models) || return power_per_band
    if node_group === nothing || node_type === nothing
        node_group, node_type = _scene_group_type_maps(scene, keys(scene.nodes))
    else
        # Ignored or geometry-free nodes can be absent from interception maps.
        missing_ids = [nid for nid in keys(scene.nodes)
            if !haskey(node_group, nid) || !haskey(node_type, nid)]
        if !isempty(missing_ids)
            extra_group, extra_type = _scene_group_type_maps(scene, missing_ids)
            node_group = merge(node_group, extra_group)
            node_type = merge(node_type, extra_type)
        end
    end
    for nid in keys(scene.nodes)
        group = _normalize_group_name_local(node_group[nid])
        type_name = strip(node_type[nid])
        type_model = _type_model(models, group, type_name)
        type_model === nothing && continue
        emitter = type_model.light_emitter
        _is_active_lambertian_emitter(emitter) || continue

        # `radiance` is a Lambertian spectral radiance per unit emitting area
        # and solid angle. Integrating L*cos(theta) over a hemisphere gives
        # pi*L, so pi*A*L*gamma is the node's total emitted power in each band.
        area = max(_scene_area(scene, nid, 0.0), 0.0)
        scale = pi * area * emitter.radiance
        for (band, gamma) in _emitter_gamma_coefficients(emitter)
            band_power = get!(power_per_band, band) do
                Dict{Int,Float64}()
            end
            band_power[nid] = scale * gamma
        end
    end
    return power_per_band
end

function _emitter_power_per_node(scene::PlantGeom.SceneGeometry, models::LightModels)
    power_per_band = _emitter_power_per_band_per_node(scene, models)
    return (
        get(power_per_band, "PAR", Dict{Int,Float64}()),
        get(power_per_band, "NIR", Dict{Int,Float64}()),
    )
end

@inline function _pack_emitter_edge(to::Int, from::Int)
    return (UInt64(UInt32(to)) << 32) | UInt64(UInt32(from))
end

@inline _unpack_emitter_to(edge::UInt64) = Int(UInt32(edge >> 32))
@inline _unpack_emitter_from(edge::UInt64) = Int(UInt32(edge & 0xffffffff))

function _lambertian_projected_solid_angles(turtle::TurtleGrid)
    projected = zeros(Float64, length(turtle.sectors))
    for i in eachindex(turtle.sectors)
        sector = turtle.sectors[i]
        sector.source == :sun && continue

        # Turtle weights are normalized solid-angle shares of the upward
        # hemisphere. Convert them to steradians before applying Lambert's
        # cosine law.
        solid_angle = 2pi * max(sector.weight, 0.0)
        projected[i] = solid_angle * max(Float64(sector.direction[3]), 0.0)
    end

    quadrature = sum(projected)
    quadrature > 0.0 || return projected

    # Coarse turtles do not integrate cos(theta) exactly. Apply one global
    # quadrature correction so that the discrete hemisphere still integrates
    # to integral(cos(theta) dOmega) = pi while retaining all relative
    # cosine/solid-angle weights.
    projected .*= pi / quadrature
    return projected
end

function _lambertian_sector_fractions(turtle::TurtleGrid)
    return _lambertian_projected_solid_angles(turtle) ./ pi
end

function _merge_emitter_direction_transfer!(
    received_fraction::Dict{Tuple{Int,Int},Float64},
    observed_fraction::Dict{Tuple{Int,Int},Float64},
    escaped_fraction_per_node::Dict{Int,Float64},
    emitter_nodes::Set{Int},
    sector_fraction::Float64,
    edge_counts::Dict{UInt64,Int},
    observed_edge_counts::Dict{UInt64,Int},
    total_from::Dict{Int,Int},
)
    sector_fraction > 0.0 || return nothing

    received_counts = Dict{Int,Int}()
    for (edge, count) in edge_counts
        src = _unpack_emitter_from(edge)
        n = get(total_from, src, 0)
        n > 0 || continue

        to = _unpack_emitter_to(edge)
        key = (to, src)
        received_fraction[key] = get(received_fraction, key, 0.0) + sector_fraction * count / n
        received_counts[src] = get(received_counts, src, 0) + count
    end

    for (edge, count) in observed_edge_counts
        src = _unpack_emitter_from(edge)
        n = get(total_from, src, 0)
        n > 0 || continue

        observer = _unpack_emitter_to(edge)
        key = (observer, src)
        observed_fraction[key] = get(observed_fraction, key, 0.0) + sector_fraction * count / n
    end

    for src in emitter_nodes
        n = get(total_from, src, 0)
        escaped_share = n == 0 ? 1.0 : max(0.0, 1.0 - get(received_counts, src, 0) / n)
        escaped_fraction_per_node[src] =
            get(escaped_fraction_per_node, src, 0.0) + sector_fraction * escaped_share
    end
    return nothing
end

function _finish_emitter_transfer(
    received_fraction::Dict{Tuple{Int,Int},Float64},
    observed_fraction::Dict{Tuple{Int,Int},Float64},
    escaped_fraction_per_node::Dict{Int,Float64},
    emitter_nodes::Set{Int},
    sector_fraction::Vector{Float64},
)
    for src in emitter_nodes
        received = sum(
            (value for ((_, from), value) in received_fraction if from == src);
            init=0.0,
        )
        escaped = get(escaped_fraction_per_node, src, 0.0)
        residual = 1.0 - received - escaped
        if residual > 0.0 || abs(residual) <= 64 * eps(Float64)
            escaped_fraction_per_node[src] = escaped + residual
        end
    end
    return EmitterTransferResult(
        received_fraction,
        observed_fraction,
        escaped_fraction_per_node,
        sector_fraction,
    )
end

function _accumulate_emitter_transfer_counts!(
    edge_counts::Dict{UInt64,Int},
    observed_edge_counts::Dict{UInt64,Int},
    total_from::Dict{Int,Int},
    projection::DirectionProjectionResult,
    emitter_nodes::Set{Int};
    virtual_nodes::Set{Int}=Set{Int}(),
    stacks_sorted::Bool=false,
)
    for stack in values(projection.pixel_hits)
        isempty(stack) && continue
        stacks_sorted || _sort_hit_stack!(stack)

        for j in eachindex(stack)
            src = _stack_hit_node(stack, j)
            src in emitter_nodes || continue
            _duplicate_emitter_origin(stack, j, src) && continue
            origin_height = _stack_hit_height(stack, j)

            total_from[src] = get(total_from, src, 0) + 1

            to = 0
            last_observer = 0
            last_observer_height = 0.0
            for k in (j+1):length(stack)
                nid = _stack_hit_node(stack, k)
                hit_height = _stack_hit_height(stack, k)
                nid == src && _same_emitter_origin_depth(hit_height, origin_height) && continue
                if nid in virtual_nodes
                    if nid != last_observer || !_same_emitter_origin_depth(hit_height, last_observer_height)
                        edge = _pack_emitter_edge(nid, src)
                        observed_edge_counts[edge] = get(observed_edge_counts, edge, 0) + 1
                        last_observer = nid
                        last_observer_height = hit_height
                    end
                    continue
                end
                to = nid
                break
            end
            to == 0 && continue

            edge = _pack_emitter_edge(to, src)
            edge_counts[edge] = get(edge_counts, edge, 0) + 1
        end
    end
    return nothing
end

function _accumulate_emitter_transfer_counts!(
    edge_counts::Dict{UInt64,Int},
    observed_edge_counts::Dict{UInt64,Int},
    total_from::Dict{Int,Int},
    projection::DenseDirectionProjectionResult,
    emitter_node_mask::Vector{Bool},
    virtual_node_mask::Vector{Bool},
    node_ids::Vector{Int};
    stacks_sorted::Bool=false,
)
    for stack in values(projection.pixel_hits)
        isempty(stack) && continue
        stacks_sorted || _sort_hit_stack!(stack)
        _accumulate_emitter_transfer_counts_dense!(
            edge_counts,
            observed_edge_counts,
            total_from,
            stack,
            emitter_node_mask,
            virtual_node_mask,
            node_ids,
        )
    end
    return nothing
end

function _emitter_transfer_weights(
    vertices,
    faces,
    face2node,
    turtle::TurtleGrid,
    options::LightOptions,
    plotbox,
    emitter_nodes::Set{Int},
    emitter_node_mask::Vector{Bool},
    virtual_nodes::Set{Int},
    virtual_node_mask::Vector{Bool},
    node_ids::Vector{Int},
    cache_ctx;
    projection_workspace=nothing,
    prepared=nothing,
    opaque_ground=nothing,
)
    sector_fraction = _lambertian_sector_fractions(turtle)
    isempty(emitter_nodes) &&
        return EmitterTransferResult(
            Dict{Tuple{Int,Int},Float64}(),
            Dict{Tuple{Int,Int},Float64}(),
            Dict{Int,Float64}(),
            sector_fraction,
        )

    received_fraction = Dict{Tuple{Int,Int},Float64}()
    observed_fraction = Dict{Tuple{Int,Int},Float64}()
    escaped_fraction_per_node = Dict{Int,Float64}()

    for i in eachindex(turtle.sectors)
        sector_fraction[i] > 0.0 || continue
        sector = turtle.sectors[i]
        projection =
            _direction_projection_cached(vertices, faces, face2node, sector.direction, options, plotbox, cache_ctx;
                upper_hit=false, projection_workspace)
        edge_counts = Dict{UInt64,Int}()
        observed_edge_counts = Dict{UInt64,Int}()
        total_from = Dict{Int,Int}()
        if opaque_ground !== nothing
            _first_order_emitter_counts!(edge_counts, observed_edge_counts, total_from,
                projection, prepared, sector.direction, options, opaque_ground)
        elseif projection isa DenseDirectionProjectionResult
            _accumulate_emitter_transfer_counts!(
                edge_counts,
                observed_edge_counts,
                total_from,
                projection,
                emitter_node_mask,
                virtual_node_mask,
                node_ids;
                stacks_sorted=false,
            )
        else
            _accumulate_emitter_transfer_counts!(
                edge_counts,
                observed_edge_counts,
                total_from,
                projection,
                emitter_nodes;
                virtual_nodes=virtual_nodes,
                stacks_sorted=false,
            )
        end
        _merge_emitter_direction_transfer!(
            received_fraction,
            observed_fraction,
            escaped_fraction_per_node,
            emitter_nodes,
            sector_fraction[i],
            edge_counts,
            observed_edge_counts,
            total_from,
        )
    end

    return _finish_emitter_transfer(
        received_fraction,
        observed_fraction,
        escaped_fraction_per_node,
        emitter_nodes,
        sector_fraction,
    )
end

function _emitter_transfer_weights_from_projections(
    projections::AbstractVector,
    turtle::TurtleGrid,
    emitter_nodes::Set{Int},
    stacks_sorted::Bool=false;
    emitter_node_mask::Union{Nothing,Vector{Bool}}=nothing,
    virtual_nodes::Set{Int}=Set{Int}(),
    virtual_node_mask::Union{Nothing,Vector{Bool}}=nothing,
    node_ids::Union{Nothing,Vector{Int}}=nothing,
)
    sector_fraction = _lambertian_sector_fractions(turtle)
    isempty(emitter_nodes) &&
        return EmitterTransferResult(
            Dict{Tuple{Int,Int},Float64}(),
            Dict{Tuple{Int,Int},Float64}(),
            Dict{Int,Float64}(),
            sector_fraction,
        )

    received_fraction = Dict{Tuple{Int,Int},Float64}()
    observed_fraction = Dict{Tuple{Int,Int},Float64}()
    escaped_fraction_per_node = Dict{Int,Float64}()

    for i in eachindex(turtle.sectors)
        sector_fraction[i] > 0.0 || continue
        projection = projections[i]
        edge_counts = Dict{UInt64,Int}()
        observed_edge_counts = Dict{UInt64,Int}()
        total_from = Dict{Int,Int}()
        if projection isa DenseDirectionProjectionResult
            emitter_node_mask === nothing && error("Dense emitter projections require emitter_node_mask")
            virtual_node_mask === nothing && error("Dense emitter projections require virtual_node_mask")
            node_ids === nothing && error("Dense emitter projections require node_ids")
            _accumulate_emitter_transfer_counts!(
                edge_counts,
                observed_edge_counts,
                total_from,
                projection,
                emitter_node_mask,
                virtual_node_mask,
                node_ids;
                stacks_sorted=stacks_sorted,
            )
        else
            _accumulate_emitter_transfer_counts!(
                edge_counts,
                observed_edge_counts,
                total_from,
                projection,
                emitter_nodes;
                virtual_nodes=virtual_nodes,
                stacks_sorted=stacks_sorted,
            )
        end
        _merge_emitter_direction_transfer!(
            received_fraction,
            observed_fraction,
            escaped_fraction_per_node,
            emitter_nodes,
            sector_fraction[i],
            edge_counts,
            observed_edge_counts,
            total_from,
        )
    end

    return _finish_emitter_transfer(
        received_fraction,
        observed_fraction,
        escaped_fraction_per_node,
        emitter_nodes,
        sector_fraction,
    )
end

function _emitter_band_power_by_index(
    prepared::PreparedInterceptionData,
    band::Union{Nothing,AbstractString},
)
    band === nothing && return nothing
    return get(prepared.emitter_power_per_band_by_index, uppercase(String(band)), nothing)
end

function _accumulate_emitter_band_power!(
    incident_power::Vector{Float64},
    escaped_power::Vector{Float64},
    transfer::EmitterTransferResult,
    source_power::Union{Nothing,Vector{Float64}},
    geometry::InterceptionSceneData,
)
    source_power === nothing && return nothing
    for fractions in (transfer.received_fraction, transfer.observed_fraction)
        for ((to, src), fraction) in fractions
            idx = geometry.node_index[to]
            src_idx = geometry.node_index[src]
            incident_power[idx] += fraction * source_power[src_idx]
        end
    end
    for (src, fraction) in transfer.escaped_fraction_per_node
        src_idx = geometry.node_index[src]
        escaped_power[src_idx] += fraction * source_power[src_idx]
    end
    return nothing
end

function _cfg_cache_pixel_table(options::LightOptions)
    options.cache_pixel_table
end

function _projection_cache_dir(options::LightOptions)
    options.cache_pixel_table || return joinpath(tempdir(), "archimedlight-pixel_tables_cache")
    joinpath(tempdir(), "archimedlight-pixel_tables_cache")
end

const _FNV64_OFFSET_BASIS = UInt64(0xcbf29ce484222325)
const _FNV64_PRIME = UInt64(0x00000100000001b3)

@inline function _stable_mix_u64(h::UInt64, x::UInt64)
    return (h ⊻ x) * _FNV64_PRIME
end

@inline function _stable_mix_i64(h::UInt64, x::Int)
    return _stable_mix_u64(h, reinterpret(UInt64, Int64(x)))
end

@inline function _stable_mix_f64(h::UInt64, x::Float64)
    y = ifelse(x == 0.0, 0.0, x)
    return _stable_mix_u64(h, reinterpret(UInt64, y))
end

function _projection_scene_key(vertices, faces, face2node, plotbox, options::LightOptions)
    h = _FNV64_OFFSET_BASIS
    # Tables serialized before the scanline and depth fixes contain different hits.
    h = _stable_mix_u64(h, UInt64(0x7261737465727632)) # rasterv2
    h = _stable_mix_i64(h, length(vertices))
    h = _stable_mix_i64(h, length(faces))
    h = _stable_mix_i64(h, length(face2node))
    h = _stable_mix_u64(h, _cfg_toricity(options) ? UInt64(1) : UInt64(0))
    # The debug edit is applied before serialization. Even a normal run
    # needs a fresh key because an older table may already contain the edit.
    drop = _cfg_debug_drop_leading_hit(options)
    h = _stable_mix_u64(h, UInt64(drop !== nothing))
    if drop !== nothing
        h = _stable_mix_i64(h, drop.node_id)
        h = _stable_mix_i64(h, drop.x)
        h = _stable_mix_i64(h, drop.y)
    end
    if !options.toricity
        # Invalidate historical clipped-ground tables, and distinguish nominal
        # pitches even when they produce the same fitted physical plotbox.
        h = _stable_mix_u64(h, UInt64(0x7065727067726431))
        h = _stable_mix_f64(h, options.pixel_size)
    end
    h = _stable_mix_f64(h, plotbox.origin_x)
    h = _stable_mix_f64(h, plotbox.origin_y)
    h = _stable_mix_f64(h, plotbox.xdim)
    h = _stable_mix_f64(h, plotbox.ydim)
    h = _stable_mix_i64(h, plotbox.nx)
    h = _stable_mix_i64(h, plotbox.ny)
    h = _stable_mix_f64(h, plotbox.pix_x)
    h = _stable_mix_f64(h, plotbox.pix_y)
    h = _stable_mix_f64(h, plotbox.pixel_area)

    @inbounds for v in vertices
        h = _stable_mix_f64(h, Float64(v[1]))
        h = _stable_mix_f64(h, Float64(v[2]))
        h = _stable_mix_f64(h, Float64(v[3]))
    end

    @inbounds for i in eachindex(faces)
        f = faces[i]
        h = _stable_mix_i64(h, Int(f[1]))
        h = _stable_mix_i64(h, Int(f[2]))
        h = _stable_mix_i64(h, Int(f[3]))
        h = _stable_mix_i64(h, Int(face2node[i]))
    end

    h
end

function _projection_dir_key(direction)
    h = _FNV64_OFFSET_BASIS
    h = _stable_mix_f64(h, Float64(direction[1]))
    h = _stable_mix_f64(h, Float64(direction[2]))
    h = _stable_mix_f64(h, Float64(direction[3]))
    h
end

function _projection_cache_context(vertices, faces, face2node, plotbox, options::LightOptions)
    _cfg_cache_pixel_table(options) || return nothing
    return ProjectionCacheContext(
        _projection_cache_dir(options),
        _projection_scene_key(vertices, faces, face2node, plotbox, options),
    )
end

function _projection_cache_path(cache_ctx::ProjectionCacheContext, direction, upper_hit::Bool=false)
    scene_hex = string(cache_ctx.scene_key, base=16, pad=16)
    dir_hex = string(_projection_dir_key(direction), base=16, pad=16)
    mode = upper_hit ? "u1" : "u0"
    joinpath(cache_ctx.cache_dir, "proj_" * scene_hex * "_" * dir_hex * "_" * mode * ".jls")
end

function _read_projection_cache(path::AbstractString)
    try
        open(path, "r") do io
            payload = Serialization.deserialize(io)
            payload isa NamedTuple || return nothing
            (:version in propertynames(payload) && getproperty(payload, :version) == 1) || return nothing
            req = (:pixel_hits, :node_hits, :projected_mesh_area, :projected_pixels_area)
            all(n -> n in propertynames(payload), req) || return nothing
            return DirectionProjectionResult(
                getproperty(payload, :pixel_hits),
                getproperty(payload, :node_hits),
                getproperty(payload, :projected_mesh_area),
                getproperty(payload, :projected_pixels_area),
            )
        end
    catch
        return nothing
    end
end

function _write_projection_cache(path::AbstractString, result::DirectionProjectionResult)
    mkpath(dirname(path))
    tmp = path * ".tmp-" * string(getpid()) * "-" * string(time_ns())
    payload = (
        version=1,
        pixel_hits=result.pixel_hits,
        node_hits=result.node_hits,
        projected_mesh_area=result.projected_mesh_area,
        projected_pixels_area=result.projected_pixels_area,
    )
    open(tmp, "w") do io
        Serialization.serialize(io, payload)
    end
    mv(tmp, path; force=true)
end

function _extract_scene_xy_bounds(scene::PlantGeom.SceneGeometry, vertices)
    if scene.scene_xy_bounds !== nothing
        return scene.scene_xy_bounds
    end

    attrs = MultiScaleTreeGraph.attributes(scene.mtg)
    if hasproperty(attrs, :scene_dimensions)
        dims = getproperty(attrs, :scene_dimensions)
        p0 = dims[1]
        p1 = dims[2]
        x0 = Float64(p0[1])
        y0 = Float64(p0[2])
        x1 = Float64(p1[1])
        y1 = Float64(p1[2])
        return (min(x0, x1), min(y0, y1), max(x0, x1), max(y0, y1))
    end

    xs = Float64[p[1] for p in vertices]
    ys = Float64[p[2] for p in vertices]
    (minimum(xs), minimum(ys), maximum(xs), maximum(ys))
end

function _plotbox(scene::PlantGeom.SceneGeometry, vertices, pixel_size::Float64)
    pixel_size > 0.0 || error("pixel_size must be > 0 m")
    # Java fixtures enforce a strict upper bound at 50 cm.
    pixel_size <= 0.5 || error("pixel_size must be <= 0.5 m (50 cm)")

    # Match Java PlotBox numeric path:
    # - scene corners are Point2f (Float32)
    # - table size uses double division from float-backed plot dimensions
    # - pixel dimensions are stored as float
    x0_raw, y0_raw, x1_raw, y1_raw = _extract_scene_xy_bounds(scene, vertices)
    x0 = Float32(min(x0_raw, x1_raw))
    y0 = Float32(min(y0_raw, y1_raw))
    x1 = Float32(max(x0_raw, x1_raw))
    y1 = Float32(max(y0_raw, y1_raw))

    xdim = max(Float64(x1 - x0), pixel_size)
    ydim = max(Float64(y1 - y0), pixel_size)

    nx = max(1, floor(Int, xdim / pixel_size))
    ny = max(1, floor(Int, ydim / pixel_size))

    pix_x = Float64(Float32(xdim / nx))
    pix_y = Float64(Float32(ydim / ny))
    plot_area = Float64(Float32(Float32(xdim) * Float32(ydim)))
    pixel_area = plot_area / (nx * ny)

    (
        origin_x=Float64(x0),
        origin_y=Float64(y0),
        xdim=xdim,
        ydim=ydim,
        nx=nx,
        ny=ny,
        pix_x=pix_x,
        pix_y=pix_y,
        pixel_area=pixel_area,
    )
end

@inline _projection_pixel_area(options::LightOptions, plotbox) =
    options.toricity ? plotbox.pixel_area : options.pixel_size^2

# Write rotated coordinates directly into the three host arrays for the
# device. Keep the bounds in Float64, including near pixel boundaries.
struct _RasterXYZ{A}
    x::A
    y::A
    z::A
end

@inline function Base.setindex!(dest::_RasterXYZ, q, i)
    @inbounds begin
        dest.x[i] = Float32(q[1])
        dest.y[i] = Float32(q[2])
        dest.z[i] = Float32(q[3])
    end
    return q
end

function _project_bounds!(target, vertices, used, center, u, v, d, indices)
    xmin = ymin = Inf
    xmax = ymax = -Inf
    @inbounds for k in indices
        i = used[k]
        p = vertices[i] - center
        q = StaticArrays.SVector{3,Float64}(dot(p, u), dot(p, v), dot(p, d))
        target === nothing || (target[i] = q)
        xmin = min(xmin, q[1]); xmax = max(xmax, q[1])
        ymin = min(ymin, q[2]); ymax = max(ymax, q[2])
    end
    return (xmin, xmax, ymin, ymax)
end

# Used vertices are unique and ordered. Tasks write disjoint coordinate
# ranges and combine only extrema, retaining the original Float64 pitch.
function _frame_bounds!(target, vertices, workspace, u, v, d)
    used, center = workspace.used, workspace.center
    n = length(used)
    if !(target isa _RasterXYZ || target === nothing)
        return _project_bounds!(target, vertices, used, center, u, v, d, eachindex(used))
    end
    parts = min(Threads.nthreads(:default), n ÷ 65536, 8)
    if parts < 2
        return _project_bounds!(target, vertices, used, center, u, v, d, eachindex(used))
    end
    bounds = Vector{NTuple{4,Float64}}(undef, parts)
    Threads.@threads :dynamic for j in 1:parts
        r = (fld((j-1)*n, parts)+1):fld(j*n, parts)
        bounds[j] = _project_bounds!(target, vertices, used, center, u, v, d, r)
    end
    return (minimum(first, bounds), maximum(x->x[2], bounds),
            minimum(x->x[3], bounds), maximum(last, bounds))
end

function _perpendicular_projection_frame!(workspace, vertices, direction, pixel_size, target=workspace.vertices)
    d = StaticArrays.SVector{3,Float64}(direction)
    magnitude = norm(d)
    isfinite(magnitude) && magnitude > 0 || throw(ArgumentError("light direction must be finite and nonzero"))
    d /= magnitude
    dx, dy, dz = d
    # Horizontal directions have no ground footprint and contributed no raster
    # hits in the historical ground projector. Keep that zero-hit behavior.
    dz == 0 && return nothing
    a = inv(1 + abs(dz))
    u = StaticArrays.SVector{3,Float64}(1 - dx * dx * a, -dx * dy * a, -dx * sign(dz))
    v = StaticArrays.SVector{3,Float64}(-dx * dy * a, 1 - dy * dy * a, -dy * sign(dz))
    h = hypot(dx, dy)
    if h > eps(Float64)
        u = StaticArrays.SVector{3,Float64}(-dy / h, dx / h, 0.0)
        v = StaticArrays.SVector{3,Float64}(-dz * dx / h, -dz * dy / h, h)
    end
    xmin, xmax, ymin, ymax = _frame_bounds!(target, vertices, workspace, u, v, d)
    px, py = pixel_size, pixel_size * abs(dz)
    ix = floor(Int, xmin / px) - 1
    iy = floor(Int, ymin / py) - 1
    nx = max(1, ceil(Int, xmax / px) - ix + 1)
    ny = max(1, ceil(Int, ymax / py) - iy + 1)
    box = (origin_x=ix * px, origin_y=iy * py, xdim=nx * px, ydim=ny * py,
        nx=nx, ny=ny, pix_x=px, pix_y=py, pixel_area=px * py)
    return (;vertices=target, plotbox=box,
        direction=StaticArrays.SVector{3,Float64}(0.0, 0.0, 1.0), area_scale=inv(abs(dz)))
end

function _projection_raster_inputs(vertices, faces, direction, options, plotbox, workspace=nothing)
    options.toricity && return (;vertices, direction, plotbox)
    workspace === nothing && (workspace = PerpendicularProjectionWorkspace(vertices, faces))
    frame = _perpendicular_projection_frame!(workspace, vertices, direction, options.pixel_size)
    return frame === nothing ? (;vertices, direction, plotbox) : frame
end

function _project_point_ground(point, direction)
    dzden = Float32(direction[3])
    dzden == 0.0f0 && return nothing
    pz = Float32(point[3])
    dz = -pz / dzden
    x = Float32(point[1]) + Float32(direction[1]) * dz
    y = Float32(point[2]) + Float32(direction[2]) * dz
    # Keep source altitude for stack sorting as in Java.
    StaticArrays.SVector{3,Float64}(Float64(x), Float64(y), Float64(pz))
end

function _triangle_area_xy(p1, p2, p3)
    abs(p1[1] * (p2[2] - p3[2]) + p2[1] * (p3[2] - p1[2]) + p3[1] * (p1[2] - p2[2])) * 0.5
end

function _compute_normal(points)
    n = length(points)
    n < 3 && return StaticArrays.SVector{3,Float64}(0.0, 0.0, 0.0)
    for k in 1:(n-2)
        p0 = points[k]
        p1 = points[k+1]
        p2 = points[k+2]

        v1x = Float32(p1[1] - p0[1])
        v1y = Float32(p1[2] - p0[2])
        v1z = Float32(p1[3] - p0[3])
        n1 = sqrt((v1x * v1x) + (v1y * v1y) + (v1z * v1z))
        n1 <= 0.0f0 && continue
        v1x /= n1
        v1y /= n1
        v1z /= n1

        v2x = Float32(p2[1] - p1[1])
        v2y = Float32(p2[2] - p1[2])
        v2z = Float32(p2[3] - p1[3])
        n2 = sqrt((v2x * v2x) + (v2y * v2y) + (v2z * v2z))
        n2 <= 0.0f0 && continue
        v2x /= n2
        v2y /= n2
        v2z /= n2

        nx = (v1y * v2z) - (v1z * v2y)
        ny = (v1z * v2x) - (v1x * v2z)
        nz = (v1x * v2y) - (v1y * v2x)
        nnorm = sqrt((nx * nx) + (ny * ny) + (nz * nz))
        nnorm <= 0.0f0 && continue
        return StaticArrays.SVector{3,Float64}(Float64(nx / nnorm), Float64(ny / nnorm), Float64(nz / nnorm))
    end
    StaticArrays.SVector{3,Float64}(0.0, 0.0, 0.0)
end

# The two ends of a periodic tile can round to opposite sides of an integer
# after the Float32 origin subtraction and pitch division. Use the same
# tolerance at both ends of each axis, capped at 0.001 pixel.
@inline function _raster_coord(x, origin, pitch, n)
    coord = (x - origin) / pitch
    nearest = round(coord)
    tol = min(0.001f0, 4f0 * eps(Float32) * max(Float32(n), abs(origin / pitch)))
    return abs(coord - nearest) <= tol ? nearest : coord
end

# Scan x in [left, right) so a shared vertex belongs to the outgoing edge.
# Rows floor(lower):floor(upper)-1 sample lower < j + 1 <= upper, including
# negative rows before wrapping. Evaluate depth at this same point.
@inline _raster_last_column(x) = ceil(Int, x) - 1
@inline _raster_row(y) = floor(Int, y)
@inline _raster_depth_offset(j, jmin) = Float32(j - jmin + 1)

@inline function _project_vertex_to_ground_pixel(v, dirx::Float32, diry::Float32, dirz::Float32, ox::Float32, oy::Float32, pxs::Float32, pys::Float32, u::Float32, nx, ny)
    pz = Float32(v[3]) * u
    dz = -pz / dirz
    xw = Float32(v[1]) * u + dirx * dz
    yw = Float32(v[2]) * u + diry * dz
    projected = StaticArrays.SVector{3,Float64}(Float64(xw / u), Float64(yw / u), 0.0)
    pix = StaticArrays.SVector{3,Float64}(_raster_coord(xw, ox, pxs, nx), _raster_coord(yw, oy, pys, ny), Float64(pz))
    return projected, pix
end

function _get_border_pixels(p1, p2, i_origin::Int, minY::Vector{Int}, maxY::Vector{Int})
    p_min, p_max = p1[1] < p2[1] ? (p1, p2) : (p2, p1)
    dx = Float32(p_max[1] - p_min[1])
    dx < 1e-6 && return

    slope = Float32((Float32(p_max[2]) - Float32(p_min[2])) / dx)
    i_min = ceil(Int, Float32(p_min[1]))
    i_max = _raster_last_column(Float32(p_max[1]))

    @inbounds for i in i_min:i_max
        i0 = i - i_origin
        yi = slope * Float32(i - Float32(p_min[1])) + Float32(p_min[2])
        j = _raster_row(yi)
        if 0 <= i0 < length(minY)
            idx = i0 + 1
            minY[idx] = min(minY[idx], j)
            maxY[idx] = max(maxY[idx], j)
        end
    end
end

function _wrap_index(i::Int, n::Int)
    ii = i
    while ii < 0
        ii += n
    end
    while ii >= n
        ii -= n
    end
    ii
end

function _project_triangle!(
    pixel_hits,
    node_hits::Vector{Int},
    projected_mesh_area::Vector{Float64},
    projected_pixels_area::Vector{Float64},
    stack_node::Int,
    node_idx::Int,
    p1,
    p2,
    p3,
    direction,
    origin_x::Float64,
    origin_y::Float64,
    x_pix::Float64,
    y_pix::Float64,
    pixel_area::Float64,
    nx::Int,
    ny::Int,
    toricity::Bool,
    upper_hit::Bool,
    stack_type::Type{S},
) where {S}
    _project_triangle!(
        pixel_hits,
        node_hits,
        projected_mesh_area,
        projected_pixels_area,
        stack_node,
        node_idx,
        p1,
        p2,
        p3,
        direction,
        origin_x,
        origin_y,
        x_pix,
        y_pix,
        pixel_area,
        nx,
        ny,
        toricity,
        upper_hit,
        1.0f0,
        stack_type,
    )
end

function _project_triangle!(
    pixel_hits,
    node_hits::Vector{Int},
    projected_mesh_area::Vector{Float64},
    projected_pixels_area::Vector{Float64},
    stack_node::Int,
    node_idx::Int,
    p1,
    p2,
    p3,
    direction,
    origin_x::Float64,
    origin_y::Float64,
    x_pix::Float64,
    y_pix::Float64,
    pixel_area::Float64,
    nx::Int,
    ny::Int,
    toricity::Bool,
    upper_hit::Bool,
    unit_scale::Float32,
    stack_type::Type{S},
) where {S}
    return _project_triangle!(pixel_hits, node_hits, projected_mesh_area,
        projected_pixels_area, stack_node, node_idx, p1, p2, p3, direction,
        origin_x, origin_y, x_pix, y_pix, pixel_area, nx, ny, toricity,
        upper_hit, unit_scale, stack_type, RasterScanlineScratch())
end

@inline function _scanline_bounds!(scratch::RasterScanlineScratch, iLength::Int, jMin::Int, jMax::Int)
    resize!(scratch.minY, iLength)
    resize!(scratch.maxY, iLength)
    fill!(scratch.minY, jMax)
    fill!(scratch.maxY, jMin)
    return scratch.minY, scratch.maxY
end

function _project_triangle!(
    pixel_hits,
    node_hits::Vector{Int},
    projected_mesh_area::Vector{Float64},
    projected_pixels_area::Vector{Float64},
    stack_node::Int,
    node_idx::Int,
    p1,
    p2,
    p3,
    direction,
    origin_x::Float64,
    origin_y::Float64,
    x_pix::Float64,
    y_pix::Float64,
    pixel_area::Float64,
    nx::Int,
    ny::Int,
    toricity::Bool,
    upper_hit::Bool,
    unit_scale::Float32,
    stack_type::Type{S},
    scratch::RasterScanlineScratch,
) where {S}
    write_hit! = (storage, idx, hit) -> upper_hit ?
        _append_upper_hit!(storage, idx, hit, S) :
        _append_hit!(storage, idx, hit, S)
    return _rasterize_triangle!(write_hit!, pixel_hits, node_hits,
        projected_mesh_area, projected_pixels_area, stack_node, node_idx,
        p1, p2, p3, direction, origin_x, origin_y, x_pix, y_pix, pixel_area,
        nx, ny, toricity, unit_scale, scratch)
end

# Storage is an independent policy: native and browser callers share every
# projection, scanline, depth and area calculation below.
function _rasterize_triangle!(
    write_hit!::F,
    pixel_hits,
    node_hits::Vector{Int},
    projected_mesh_area::Vector{Float64},
    projected_pixels_area::Vector{Float64},
    stack_node::Int,
    node_idx::Int,
    p1,
    p2,
    p3,
    direction,
    origin_x::Float64,
    origin_y::Float64,
    x_pix::Float64,
    y_pix::Float64,
    pixel_area::Float64,
    nx::Int,
    ny::Int,
    toricity::Bool,
    unit_scale::Float32,
    scratch::RasterScanlineScratch,
) where {F}
    u = unit_scale > 0.0f0 ? unit_scale : 1.0f0
    ox = Float32(origin_x) * u
    oy = Float32(origin_y) * u
    pxs = Float32(x_pix) * u
    pys = Float32(y_pix) * u
    dirx = Float32(direction[1])
    diry = Float32(direction[2])
    dirz = Float32(direction[3])
    dirz == 0.0f0 && return

    projected1, pix1 = _project_vertex_to_ground_pixel(p1, dirx, diry, dirz, ox, oy, pxs, pys, u, nx, ny)
    projected2, pix2 = _project_vertex_to_ground_pixel(p2, dirx, diry, dirz, ox, oy, pxs, pys, u, nx, ny)
    projected3, pix3 = _project_vertex_to_ground_pixel(p3, dirx, diry, dirz, ox, oy, pxs, pys, u, nx, ny)

    iMin = min(floor(Int, pix1[1]), floor(Int, pix2[1]), floor(Int, pix3[1]))
    iMax = max(ceil(Int, pix1[1]), ceil(Int, pix2[1]), ceil(Int, pix3[1]))
    jMin = min(floor(Int, pix1[2]), floor(Int, pix2[2]), floor(Int, pix3[2]))
    jMax = max(ceil(Int, pix1[2]), ceil(Int, pix2[2]), ceil(Int, pix3[2]))
    kMin = min(floor(Int, pix1[3]), floor(Int, pix2[3]), floor(Int, pix3[3]))
    kMax = max(ceil(Int, pix1[3]), ceil(Int, pix2[3]), ceil(Int, pix3[3]))

    iLength = (iMax - iMin) + 1
    iLength <= 0 && return

    minY, maxY = _scanline_bounds!(scratch, iLength, jMin, jMax)

    _get_border_pixels(pix1, pix2, iMin, minY, maxY)
    _get_border_pixels(pix2, pix3, iMin, minY, maxY)
    _get_border_pixels(pix3, pix1, iMin, minY, maxY)

    normal = _compute_normal((pix1, pix2, pix3))
    slopeX_f32, slopeY_f32 =
        if abs(normal[3]) > 1e-5
            (Float32(normal[1] / normal[3]), Float32(normal[2] / normal[3]))
        else
            dz = Float32(direction[3])
            (dz * Float32(normal[1]), dz * Float32(normal[2]))
        end

    z0 = Float32(pix1[3])
    z0 += slopeX_f32 * (Float32(pix1[1]) - Float32(iMin))
    z0 += slopeY_f32 * (Float32(pix1[2]) - Float32(jMin))

    tri_proj_area = _triangle_area_xy(projected1, projected2, projected3)
    nb_hits = 0
    node_hit_count = node_hits[node_idx]
    @inbounds for i in iMin:(iMax-1)
        ni = i - iMin
        zi = z0 - slopeX_f32 * Float32(ni)
        ymin_i = minY[ni+1]
        ymax_i = maxY[ni+1]

        for j in ymin_i:(ymax_i-1)
            zpix = zi - slopeY_f32 * _raster_depth_offset(j, jMin)
            zpix = clamp(zpix, Float32(kMin), Float32(kMax))
            nb_hits += 1

            ii, jj =
                if toricity
                    (_wrap_index(i, nx), _wrap_index(j, ny))
                else
                    (i, j)
                end

            if toricity || ((0 <= ii < nx) && (0 <= jj < ny))
                idx = ii + 1 + jj * nx
                zpix_f32 = Float64(zpix / u)
                hit = (zpix_f32, stack_node)
                write_hit!(pixel_hits, idx, hit)
                node_hit_count += 1
            end
        end
    end

    node_hits[node_idx] = node_hit_count
    projected_mesh_area[node_idx] += tri_proj_area
    projected_pixels_area[node_idx] += nb_hits * pixel_area
end

@inline function _rastergpu_project_vertex(
    x::Float32,
    y::Float32,
    z::Float32,
    dirx::Float32,
    diry::Float32,
    dirz::Float32,
    ox::Float32,
    oy::Float32,
    pxs::Float32,
    pys::Float32,
    nx,
    ny,
)
    dz = -z / dirz
    # Round the product before the translation, as in the CPU rasterizer.
    # CUDA can otherwise contract the two operations and shift a pixel boundary.
    xw = x + fma(dirx, dz, 0.0f0)
    yw = y + fma(diry, dz, 0.0f0)
    return xw, yw, _raster_coord(xw, ox, pxs, nx), _raster_coord(yw, oy, pys, ny), z
end

@inline function _rastergpu_triangle_area_xy(
    x1::Float32,
    y1::Float32,
    x2::Float32,
    y2::Float32,
    x3::Float32,
    y3::Float32,
)
    # Form the determinant from local edges. Absolute coordinates lose
    # significant digits for small facets away from the origin in Float32.
    return abs((x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1)) * 0.5f0
end

@inline function _rastergpu_normal(
    x1::Float32,
    y1::Float32,
    z1::Float32,
    x2::Float32,
    y2::Float32,
    z2::Float32,
    x3::Float32,
    y3::Float32,
    z3::Float32,
)
    v1x = x2 - x1
    v1y = y2 - y1
    v1z = z2 - z1
    n1 = sqrt(v1x * v1x + v1y * v1y + v1z * v1z)
    n1 <= 0.0f0 && return 0.0f0, 0.0f0, 0.0f0
    v1x /= n1
    v1y /= n1
    v1z /= n1

    v2x = x3 - x2
    v2y = y3 - y2
    v2z = z3 - z2
    n2 = sqrt(v2x * v2x + v2y * v2y + v2z * v2z)
    n2 <= 0.0f0 && return 0.0f0, 0.0f0, 0.0f0
    v2x /= n2
    v2y /= n2
    v2z /= n2

    nx = (v1y * v2z) - (v1z * v2y)
    ny = (v1z * v2x) - (v1x * v2z)
    nz = (v1x * v2y) - (v1y * v2x)
    nnorm = sqrt(nx * nx + ny * ny + nz * nz)
    nnorm <= 0.0f0 && return 0.0f0, 0.0f0, 0.0f0
    return nx / nnorm, ny / nnorm, nz / nnorm
end

@inline function _rastergpu_edge_bounds(
    i::Int,
    ymin::Int,
    ymax::Int,
    x1::Float32,
    y1::Float32,
    x2::Float32,
    y2::Float32,
)
    pminx = x1
    pminy = y1
    pmaxx = x2
    pmaxy = y2
    if pmaxx < pminx
        pminx = x2
        pminy = y2
        pmaxx = x1
        pmaxy = y1
    end
    dx = pmaxx - pminx
    dx < 1.0f-6 && return ymin, ymax
    i >= ceil(Int, pminx) || return ymin, ymax
    i <= _raster_last_column(pmaxx) || return ymin, ymax
    slope = (pmaxy - pminy) / dx
    # As in projection, round before the addition that precedes rounding.
    yi = fma(slope, Float32(i) - pminx, 0.0f0) + pminy
    j = _raster_row(yi)
    return min(ymin, j), max(ymax, j)
end

@inline function _rastergpu_wrap_index(i::Int, n::Int)
    ii = i
    while ii < 0
        ii += n
    end
    while ii >= n
        ii -= n
    end
    return ii
end

@inline function _rastergpu_tile_coord(i::Int, tile_size::Int)
    return fld(i, tile_size)
end

# Keep overflow checks cheap on the successful path. Only an overflow
# needs the full counts on the host for pixel/tile diagnostics.
@inline function _rastergpu_flag_overflow!(flag)
    @inbounds @atomic :monotonic max(flag[1], Int32(1))
    return nothing
end

KernelAbstractions.@kernel function _rastergpu_clear_direction_kernel!(
    counts,
    overflow,
    node_counts,
    visible_counts,
    projected_mesh_area,
    projected_pixels_area,
    sector_area,
    sky_counts,
    n_pixels::Int,
    n_nodes::Int,
)
    idx = @index(Global, Linear)
    @inbounds begin
        if idx <= n_pixels
            counts[idx] = Int32(0)
            idx == 1 && (overflow[1] = Int32(0))
        end
        if idx <= length(projected_mesh_area)
            visible_counts[idx] = Int32(0)
            projected_mesh_area[idx] = 0.0f0
            projected_pixels_area[idx] = 0.0f0
        end
        if idx <= n_nodes
            node_counts[idx] = Int32(0)
            sector_area[idx] = 0.0f0
            sky_counts === nothing || (sky_counts[idx] = Int32(0))
        end
    end
end

KernelAbstractions.@kernel function _rastergpu_clear_tile_bins_kernel!(
    tile_counts,
    tile_overflow,
    n_tiles::Int,
)
    tile_idx = @index(Global, Linear)
    @inbounds begin
        if tile_idx <= n_tiles
            tile_counts[tile_idx] = Int32(0)
            tile_idx == 1 && (tile_overflow[1] = Int32(0))
        end
    end
end

KernelAbstractions.@kernel function _rastergpu_bin_faces_to_tiles_kernel!(
    tile_counts,
    tile_faces,
    tile_unwrapped_i,
    tile_unwrapped_j,
    tile_overflow,
    projected_mesh_area,
    projected_pixels_area,
    vertex_x,
    vertex_y,
    vertex_z,
    face_i,
    face_j,
    face_k,
    face2node_index,
    params::RasterGPUProjectionParams,
    direct_counts,
)
    fi = @index(Global, Linear)
    @inbounds begin
        (; dirx, diry, dirz, origin_x, origin_y, pix_x, pix_y,
            pixel_area, nx, ny, n_tiles_x, n_tiles_y, tile_size, tile_face_capacity, toricity) = params
        if dirz != 0.0f0
            vi = Int(face_i[fi])
            vj = Int(face_j[fi])
            vk = Int(face_k[fi])
            node_idx = Int(face2node_index[fi])

            x1 = vertex_x[vi]
            y1 = vertex_y[vi]
            z1 = vertex_z[vi]
            x2 = vertex_x[vj]
            y2 = vertex_y[vj]
            z2 = vertex_z[vj]
            x3 = vertex_x[vk]
            y3 = vertex_y[vk]
            z3 = vertex_z[vk]

            px1, py1, pix1x, pix1y, _ =
                _rastergpu_project_vertex(x1, y1, z1, dirx, diry, dirz, origin_x, origin_y, pix_x, pix_y, nx, ny)
            px2, py2, pix2x, pix2y, _ =
                _rastergpu_project_vertex(x2, y2, z2, dirx, diry, dirz, origin_x, origin_y, pix_x, pix_y, nx, ny)
            px3, py3, pix3x, pix3y, _ =
                _rastergpu_project_vertex(x3, y3, z3, dirx, diry, dirz, origin_x, origin_y, pix_x, pix_y, nx, ny)

            i_min = min(floor(Int, pix1x), floor(Int, pix2x), floor(Int, pix3x))
            i_max = max(ceil(Int, pix1x), ceil(Int, pix2x), ceil(Int, pix3x))
            j_min = min(floor(Int, pix1y), floor(Int, pix2y), floor(Int, pix3y))
            j_max = max(ceil(Int, pix1y), ceil(Int, pix2y), ceil(Int, pix3y))

            if i_max > i_min && j_max > j_min
                tri_proj_area = _rastergpu_triangle_area_xy(px1, py1, px2, py2, px3, py3)
                nb_hits = Int32(0)
                for i in i_min:(i_max - 1)
                    ymin_i = j_max
                    ymax_i = j_min
                    ymin_i, ymax_i = _rastergpu_edge_bounds(i, ymin_i, ymax_i, pix1x, pix1y, pix2x, pix2y)
                    ymin_i, ymax_i = _rastergpu_edge_bounds(i, ymin_i, ymax_i, pix2x, pix2y, pix3x, pix3y)
                    ymin_i, ymax_i = _rastergpu_edge_bounds(i, ymin_i, ymax_i, pix3x, pix3y, pix1x, pix1y)
                    for _ in ymin_i:(ymax_i - 1)
                        nb_hits += Int32(1)
                    end
                end
                @atomic :monotonic projected_mesh_area[node_idx] += tri_proj_area
                @atomic :monotonic projected_pixels_area[node_idx] += Float32(nb_hits) * pixel_area

                tile_i_min = _rastergpu_tile_coord(i_min, tile_size)
                tile_i_max = _rastergpu_tile_coord(i_max - 1, tile_size)
                tile_j_min = _rastergpu_tile_coord(j_min, tile_size)
                tile_j_max = _rastergpu_tile_coord(j_max - 1, tile_size)
                if !toricity
                    tile_i_min = max(tile_i_min, 0)
                    tile_j_min = max(tile_j_min, 0)
                    tile_i_max = min(tile_i_max, n_tiles_x - 1)
                    tile_j_max = min(tile_j_max, n_tiles_y - 1)
                end

                for tile_j in tile_j_min:tile_j_max
                    for tile_i in tile_i_min:tile_i_max
                        wrapped_i = toricity ? _rastergpu_wrap_index(tile_i, n_tiles_x) : tile_i
                        wrapped_j = toricity ? _rastergpu_wrap_index(tile_j, n_tiles_y) : tile_j
                        if (0 <= wrapped_i) && (wrapped_i < n_tiles_x) &&
                           (0 <= wrapped_j) && (wrapped_j < n_tiles_y)
                            tile_idx = wrapped_i + 1 + wrapped_j * n_tiles_x
                            new_count = @atomic :monotonic tile_counts[tile_idx] += Int32(1)
                            slot = Int(new_count)
                            if slot <= tile_face_capacity
                                candidate_idx = (tile_idx - 1) * tile_face_capacity + slot
                                tile_faces[candidate_idx] = Int32(fi)
                                tile_unwrapped_i[candidate_idx] = Int32(tile_i)
                                tile_unwrapped_j[candidate_idx] = Int32(tile_j)
                            else
                                _rastergpu_flag_overflow!(tile_overflow)
                            end
                        end
                    end
                end
            end
        end
    end
end

KernelAbstractions.@kernel function _rastergpu_bin_faces_to_covered_pixel_tiles_kernel!(
    tile_counts,
    tile_faces,
    tile_unwrapped_i,
    tile_unwrapped_j,
    tile_overflow,
    projected_mesh_area,
    projected_pixels_area,
    vertex_x,
    vertex_y,
    vertex_z,
    face_i,
    face_j,
    face_k,
    face2node_index,
    params::RasterGPUProjectionParams,
    direct_counts,
)
    fi = @index(Global, Linear)
    @inbounds begin
        (; dirx, diry, dirz, origin_x, origin_y, pix_x, pix_y,
            pixel_area, nx, ny, tile_face_capacity, toricity) = params
        if dirz != 0.0f0
            vi = Int(face_i[fi])
            vj = Int(face_j[fi])
            vk = Int(face_k[fi])
            node_idx = Int(face2node_index[fi])

            x1 = vertex_x[vi]
            y1 = vertex_y[vi]
            z1 = vertex_z[vi]
            x2 = vertex_x[vj]
            y2 = vertex_y[vj]
            z2 = vertex_z[vj]
            x3 = vertex_x[vk]
            y3 = vertex_y[vk]
            z3 = vertex_z[vk]

            px1, py1, pix1x, pix1y, pix1z =
                _rastergpu_project_vertex(x1, y1, z1, dirx, diry, dirz, origin_x, origin_y, pix_x, pix_y, nx, ny)
            px2, py2, pix2x, pix2y, pix2z =
                _rastergpu_project_vertex(x2, y2, z2, dirx, diry, dirz, origin_x, origin_y, pix_x, pix_y, nx, ny)
            px3, py3, pix3x, pix3y, pix3z =
                _rastergpu_project_vertex(x3, y3, z3, dirx, diry, dirz, origin_x, origin_y, pix_x, pix_y, nx, ny)

            i_min = min(floor(Int, pix1x), floor(Int, pix2x), floor(Int, pix3x))
            i_max = max(ceil(Int, pix1x), ceil(Int, pix2x), ceil(Int, pix3x))
            j_min = min(floor(Int, pix1y), floor(Int, pix2y), floor(Int, pix3y))
            j_max = max(ceil(Int, pix1y), ceil(Int, pix2y), ceil(Int, pix3y))

            if i_max > i_min && j_max > j_min
                tri_proj_area = _rastergpu_triangle_area_xy(px1, py1, px2, py2, px3, py3)
                nb_hits = Int32(0)
                hits_in_canvas = Int32(0)
                # With one pixel per tile, coverage has already been resolved.
                # Preserve the height here instead of projecting each triangle
                # a second time for every covered pixel.
                if direct_counts !== nothing
                    k_min = min(floor(Int, pix1z), floor(Int, pix2z), floor(Int, pix3z))
                    k_max = max(ceil(Int, pix1z), ceil(Int, pix2z), ceil(Int, pix3z))
                    normal_x, normal_y, normal_z =
                        _rastergpu_normal(pix1x, pix1y, pix1z, pix2x, pix2y, pix2z, pix3x, pix3y, pix3z)
                    slope_x, slope_y = abs(normal_z) > 1.0f-5 ?
                        (normal_x / normal_z, normal_y / normal_z) : (dirz * normal_x, dirz * normal_y)
                    z0 = pix1z + slope_x * Float32(pix1x - Float32(i_min)) + slope_y * Float32(pix1y - Float32(j_min))
                end
                for i in i_min:(i_max - 1)
                    ymin_i = j_max
                    ymax_i = j_min
                    ymin_i, ymax_i = _rastergpu_edge_bounds(i, ymin_i, ymax_i, pix1x, pix1y, pix2x, pix2y)
                    ymin_i, ymax_i = _rastergpu_edge_bounds(i, ymin_i, ymax_i, pix2x, pix2y, pix3x, pix3y)
                    ymin_i, ymax_i = _rastergpu_edge_bounds(i, ymin_i, ymax_i, pix3x, pix3y, pix1x, pix1y)
                    for j in ymin_i:(ymax_i - 1)
                        nb_hits += Int32(1)
                        ii = i
                        jj = j
                        if toricity
                            ii = _rastergpu_wrap_index(i, nx)
                            jj = _rastergpu_wrap_index(j, ny)
                        end
                        if toricity || ((0 <= ii) && (ii < nx) && (0 <= jj) && (jj < ny))
                            tile_idx = ii + 1 + jj * nx
                            new_count = @atomic :monotonic tile_counts[tile_idx] += Int32(1)
                            slot = Int(new_count)
                            if slot <= tile_face_capacity
                                if direct_counts === nothing
                                    candidate_idx = (tile_idx - 1) * tile_face_capacity + slot
                                    tile_faces[candidate_idx] = Int32(fi)
                                    tile_unwrapped_i[candidate_idx] = Int32(i)
                                    tile_unwrapped_j[candidate_idx] = Int32(j)
                                else
                                    # Adjacent GPU lanes read adjacent pixels at each depth.
                                    pos = tile_idx + (slot - 1) * nx * ny
                                    z = (z0 - slope_x * Float32(i - i_min)) - slope_y * _raster_depth_offset(j, j_min)
                                    tile_faces[pos] = Int32(params.sort_by_face ? fi : node_idx)
                                    tile_unwrapped_i[pos] = reinterpret(Int32, clamp(z, Float32(k_min), Float32(k_max)))
                                    hits_in_canvas += Int32(1)
                                end
                            else
                                _rastergpu_flag_overflow!(tile_overflow)
                            end
                        end
                    end
                end
                if direct_counts !== nothing && hits_in_canvas > 0
                    @atomic :monotonic direct_counts[node_idx] += hits_in_canvas
                end
                @atomic :monotonic projected_mesh_area[node_idx] += tri_proj_area
                @atomic :monotonic projected_pixels_area[node_idx] += Float32(nb_hits) * pixel_area
            end
        end
    end
end

KernelAbstractions.@kernel function _rastergpu_project_tile_bins_kernel!(
    counts,
    nodes,
    heights,
    overflow,
    node_counts,
    tile_counts,
    tile_faces,
    tile_unwrapped_i,
    tile_unwrapped_j,
    vertex_x,
    vertex_y,
    vertex_z,
    face_i,
    face_j,
    face_k,
    face2node_index,
    params::RasterGPUProjectionParams,
    facets,
)
    work_idx = @index(Global, Linear)
    @inbounds begin
        (; dirx, diry, dirz, origin_x, origin_y, pix_x, pix_y,
            nx, ny, n_tiles_x, tile_size, tile_face_capacity, toricity, max_hits) = params
        tile_area = tile_size * tile_size
        tile_idx = fld(work_idx - 1, tile_area) + 1
        local_idx = (work_idx - 1) - (tile_idx - 1) * tile_area
        local_i = local_idx - fld(local_idx, tile_size) * tile_size
        local_j = fld(local_idx, tile_size)

        candidate_count = Int(tile_counts[tile_idx])
        candidate_count > tile_face_capacity && (candidate_count = tile_face_capacity)
        candidate_base = (tile_idx - 1) * tile_face_capacity
        for candidate in 1:candidate_count
            candidate_idx = candidate_base + candidate
            fi = Int(tile_faces[candidate_idx])
            tile_i = Int(tile_unwrapped_i[candidate_idx])
            tile_j = Int(tile_unwrapped_j[candidate_idx])

            vi = Int(face_i[fi])
            vj = Int(face_j[fi])
            vk = Int(face_k[fi])
            node_idx = Int(face2node_index[fi])

            x1 = vertex_x[vi]
            y1 = vertex_y[vi]
            z1 = vertex_z[vi]
            x2 = vertex_x[vj]
            y2 = vertex_y[vj]
            z2 = vertex_z[vj]
            x3 = vertex_x[vk]
            y3 = vertex_y[vk]
            z3 = vertex_z[vk]

            _, _, pix1x, pix1y, pix1z =
                _rastergpu_project_vertex(x1, y1, z1, dirx, diry, dirz, origin_x, origin_y, pix_x, pix_y, nx, ny)
            _, _, pix2x, pix2y, pix2z =
                _rastergpu_project_vertex(x2, y2, z2, dirx, diry, dirz, origin_x, origin_y, pix_x, pix_y, nx, ny)
            _, _, pix3x, pix3y, pix3z =
                _rastergpu_project_vertex(x3, y3, z3, dirx, diry, dirz, origin_x, origin_y, pix_x, pix_y, nx, ny)

            i_min = min(floor(Int, pix1x), floor(Int, pix2x), floor(Int, pix3x))
            i_max = max(ceil(Int, pix1x), ceil(Int, pix2x), ceil(Int, pix3x))
            j_min = min(floor(Int, pix1y), floor(Int, pix2y), floor(Int, pix3y))
            j_max = max(ceil(Int, pix1y), ceil(Int, pix2y), ceil(Int, pix3y))
            k_min = min(floor(Int, pix1z), floor(Int, pix2z), floor(Int, pix3z))
            k_max = max(ceil(Int, pix1z), ceil(Int, pix2z), ceil(Int, pix3z))

            if i_max > i_min && j_max > j_min
                normal_x, normal_y, normal_z =
                    _rastergpu_normal(pix1x, pix1y, pix1z, pix2x, pix2y, pix2z, pix3x, pix3y, pix3z)
                slope_x, slope_y =
                    if abs(normal_z) > 1.0f-5
                        normal_x / normal_z, normal_y / normal_z
                    else
                        dirz * normal_x, dirz * normal_y
                    end
                z0 = pix1z + slope_x * (pix1x - Float32(i_min)) + slope_y * (pix1y - Float32(j_min))

                i = tile_i * tile_size + local_i
                j = tile_j * tile_size + local_j
                if (i_min <= i) && (i <= i_max - 1) && (j_min <= j) && (j < j_max)
                    ymin_i = j_max
                    ymax_i = j_min
                    ymin_i, ymax_i = _rastergpu_edge_bounds(i, ymin_i, ymax_i, pix1x, pix1y, pix2x, pix2y)
                    ymin_i, ymax_i = _rastergpu_edge_bounds(i, ymin_i, ymax_i, pix2x, pix2y, pix3x, pix3y)
                    ymin_i, ymax_i = _rastergpu_edge_bounds(i, ymin_i, ymax_i, pix3x, pix3y, pix1x, pix1y)

                    if (ymin_i <= j) && (j <= ymax_i - 1)
                        ni = i - i_min
                        zi = z0 - slope_x * Float32(ni)
                        zpix = zi - slope_y * _raster_depth_offset(j, j_min)
                        zpix = clamp(zpix, Float32(k_min), Float32(k_max))

                        ii = i
                        jj = j
                        if toricity
                            ii = _rastergpu_wrap_index(i, nx)
                            jj = _rastergpu_wrap_index(j, ny)
                        end

                        if toricity || ((0 <= ii) && (ii < nx) && (0 <= jj) && (jj < ny))
                            pixel_idx = ii + 1 + jj * nx
                            new_count = @atomic :monotonic counts[pixel_idx] += Int32(1)
                            slot = Int(new_count)
                            if slot <= max_hits
                                stack_idx = (pixel_idx - 1) * max_hits + slot
                                # Map source faces back to node or facet tokens after sorting.
                                nodes[stack_idx] = UInt32(params.sort_by_face ? fi : node_idx)
                                heights[stack_idx] = zpix
                            else
                                _rastergpu_flag_overflow!(overflow)
                            end
                            parent = _rastergpu_parent(facets, node_idx, params.n_nodes)
                            @atomic :monotonic node_counts[parent] += Int32(1)
                        end
                    end
                end
            end
        end
    end
end

KernelAbstractions.@kernel function _rastergpu_project_tile_bins_top_hit_kernel!(
    node_counts,
    visible_counts,
    tile_counts,
    tile_faces,
    tile_unwrapped_i,
    tile_unwrapped_j,
    vertex_x,
    vertex_y,
    vertex_z,
    face_i,
    face_j,
    face_k,
    face2node_index,
    sky_counts,
    params::RasterGPUProjectionParams,
)
    work_idx = @index(Global, Linear)
    @inbounds begin
        (; dirx, diry, dirz, origin_x, origin_y, pix_x, pix_y,
            nx, ny, n_tiles_x, tile_size, tile_face_capacity, toricity) = params
        tile_area = tile_size * tile_size
        tile_idx = fld(work_idx - 1, tile_area) + 1
        local_idx = (work_idx - 1) - (tile_idx - 1) * tile_area
        local_i = local_idx - fld(local_idx, tile_size) * tile_size
        local_j = fld(local_idx, tile_size)
        found_top = false
        top_height = -typemax(Float32)
        top_face = 0

        candidate_count = Int(tile_counts[tile_idx])
        candidate_count > tile_face_capacity && (candidate_count = tile_face_capacity)
        candidate_base = (tile_idx - 1) * tile_face_capacity
        for candidate in 1:candidate_count
            candidate_idx = candidate_base + candidate
            fi = Int(tile_faces[candidate_idx])
            tile_i = Int(tile_unwrapped_i[candidate_idx])
            tile_j = Int(tile_unwrapped_j[candidate_idx])

            vi = Int(face_i[fi])
            vj = Int(face_j[fi])
            vk = Int(face_k[fi])
            node_idx = Int(face2node_index[fi])

            x1 = vertex_x[vi]
            y1 = vertex_y[vi]
            z1 = vertex_z[vi]
            x2 = vertex_x[vj]
            y2 = vertex_y[vj]
            z2 = vertex_z[vj]
            x3 = vertex_x[vk]
            y3 = vertex_y[vk]
            z3 = vertex_z[vk]

            _, _, pix1x, pix1y, pix1z =
                _rastergpu_project_vertex(x1, y1, z1, dirx, diry, dirz, origin_x, origin_y, pix_x, pix_y, nx, ny)
            _, _, pix2x, pix2y, pix2z =
                _rastergpu_project_vertex(x2, y2, z2, dirx, diry, dirz, origin_x, origin_y, pix_x, pix_y, nx, ny)
            _, _, pix3x, pix3y, pix3z =
                _rastergpu_project_vertex(x3, y3, z3, dirx, diry, dirz, origin_x, origin_y, pix_x, pix_y, nx, ny)

            i_min = min(floor(Int, pix1x), floor(Int, pix2x), floor(Int, pix3x))
            i_max = max(ceil(Int, pix1x), ceil(Int, pix2x), ceil(Int, pix3x))
            j_min = min(floor(Int, pix1y), floor(Int, pix2y), floor(Int, pix3y))
            j_max = max(ceil(Int, pix1y), ceil(Int, pix2y), ceil(Int, pix3y))
            k_min = min(floor(Int, pix1z), floor(Int, pix2z), floor(Int, pix3z))
            k_max = max(ceil(Int, pix1z), ceil(Int, pix2z), ceil(Int, pix3z))

            if i_max > i_min && j_max > j_min
                normal_x, normal_y, normal_z =
                    _rastergpu_normal(pix1x, pix1y, pix1z, pix2x, pix2y, pix2z, pix3x, pix3y, pix3z)
                slope_x, slope_y =
                    if abs(normal_z) > 1.0f-5
                        normal_x / normal_z, normal_y / normal_z
                    else
                        dirz * normal_x, dirz * normal_y
                    end
                z0 = pix1z + slope_x * (pix1x - Float32(i_min)) + slope_y * (pix1y - Float32(j_min))

                i = tile_i * tile_size + local_i
                j = tile_j * tile_size + local_j
                if (i_min <= i) && (i <= i_max - 1) && (j_min <= j) && (j < j_max)
                    ymin_i = j_max
                    ymax_i = j_min
                    ymin_i, ymax_i = _rastergpu_edge_bounds(i, ymin_i, ymax_i, pix1x, pix1y, pix2x, pix2y)
                    ymin_i, ymax_i = _rastergpu_edge_bounds(i, ymin_i, ymax_i, pix2x, pix2y, pix3x, pix3y)
                    ymin_i, ymax_i = _rastergpu_edge_bounds(i, ymin_i, ymax_i, pix3x, pix3y, pix1x, pix1y)

                    if (ymin_i <= j) && (j <= ymax_i - 1)
                        ni = i - i_min
                        zi = z0 - slope_x * Float32(ni)
                        zpix = zi - slope_y * _raster_depth_offset(j, j_min)
                        zpix = clamp(zpix, Float32(k_min), Float32(k_max))

                        ii = i
                        jj = j
                        if toricity
                            ii = _rastergpu_wrap_index(i, nx)
                            jj = _rastergpu_wrap_index(j, ny)
                        end

                        if toricity || ((0 <= ii) && (ii < nx) && (0 <= jj) && (jj < ny))
                            if !found_top || zpix > top_height || (zpix == top_height && fi < top_face)
                                found_top = true
                                top_height = zpix
                                top_face = fi
                            end
                            @atomic :monotonic node_counts[node_idx] += Int32(1)
                        end
                    end
                end
            end
        end

        if found_top
            top_node = Int(face2node_index[top_face])
            if sky_counts !== nothing
                @atomic :monotonic sky_counts[top_node] += Int32(1)
            end
            @atomic :monotonic visible_counts[top_node] += Int32(1)
        end
    end
end

@inline function _rastergpu_area_ratio(mesh, pixels, token)
    @inbounds area = pixels[token]
    return area > 0.0f0 ? (@inbounds mesh[token]) / area : 1.0f0
end

KernelAbstractions.@kernel function _rastergpu_sort_and_reduce_kernel!(
    counts,
    nodes,
    heights,
    visible_counts,
    virtual_node_mask,
    node_transparency,
    max_hits::Int,
    n_nodes::Int,
    upper_hit::Bool,
    facets,
    duplicates,
    world_direction,
    sky_counts,
    face_tokens,
)
    pixel_idx = @index(Global, Linear)
    @inbounds begin
        n_hits = Int(counts[pixel_idx])
        if n_hits > 0
            stack_base = (pixel_idx - 1) * max_hits

            for h in 2:n_hits
                idx = stack_base + h
                xh = heights[idx]
                xn = nodes[idx]
                j = h - 1
                while j >= 1 &&
                          (heights[stack_base+j] < xh ||
                           (heights[stack_base+j] == xh && nodes[stack_base+j] > xn))
                    heights[stack_base+j+1] = heights[stack_base+j]
                    nodes[stack_base+j+1] = nodes[stack_base+j]
                    j -= 1
                end
                heights[stack_base+j+1] = xh
                nodes[stack_base+j+1] = xn
            end

            if face_tokens !== nothing
                for h in 1:n_hits
                    idx = stack_base + h
                    nodes[idx] = UInt32(face_tokens[Int(nodes[idx])])
                end
            end

            # Geometric sky view includes virtual sensors and stops at
            # the first physical obstacle, regardless of transmission or side.
            sky_active = sky_counts !== nothing
            for h in 1:n_hits
                token = Int(nodes[stack_base+h])
                node_idx = _rastergpu_parent(facets, token, n_nodes)
                virtual = virtual_node_mask[node_idx]
                if sky_counts !== nothing && sky_active
                    @atomic :monotonic sky_counts[node_idx] += Int32(1)
                    sky_active = virtual
                end
                if facets !== nothing && token > n_nodes
                    facet = facets[token - n_nodes]
                    if _rastergpu_ground_side(facet, world_direction) == _GROUND_FRONT
                        @atomic :monotonic visible_counts[token] += Int32(1)
                    end
                    break # A back-facing ground hit still blocks the ray.
                end
                @atomic :monotonic visible_counts[token] += Int32(1)
                virtual && continue
                (upper_hit || node_transparency[node_idx] <= 0.0f0) && break
            end
            if facets !== nothing && duplicates !== nothing
                counts[pixel_idx] = _rastergpu_ground_stack!(nodes, heights, facets,
                    duplicates, world_direction, stack_base, n_hits, n_nodes)
            end
        end
    end
end

KernelAbstractions.@kernel function _rastergpu_clear_dense_counts_kernel!(dense_counts)
    pair_idx = @index(Global, Linear)
    @inbounds dense_counts[pair_idx] = Int32(0)
end

# Reduce one already rasterized pixel per lane. The depth-major bin arrays
# double as the sorted stack, without a fixed private array per thread.
KernelAbstractions.@kernel function _rastergpu_reduce_bins_kernel!(
    counts, overflow, visible_counts, dense_edge_counts,
    tile_counts, nodes, heights, face_tokens, virtual_node_mask, pavement_node_mask,
    node_transparency, sky_counts, params::RasterGPUProjectionParams, top_only::Val{Top},
) where {Top}
    pixel = @index(Global, Linear)
    @inbounds begin
        (; nx, ny, tile_face_capacity,
            max_hits, n_nodes, accumulate_dense_edges) = params
        stride = nx * ny
        observed = min(Int(tile_counts[pixel]), tile_face_capacity)
        if observed > 0
            if !Top
                counts[pixel] = Int32(observed)
                observed > max_hits && _rastergpu_flag_overflow!(overflow)
            end
            n_hits = Top ? 1 : min(observed, max_hits)
            for h in 2:(Top ? observed : n_hits)
                pos = pixel + (h - 1) * stride
                z = reinterpret(Float32, heights[pos])
                node = nodes[pos]
                if Top
                    previous = reinterpret(Float32, heights[pixel])
                    if z > previous || (z == previous && node < nodes[pixel])
                        heights[pixel] = reinterpret(Int32, z)
                        nodes[pixel] = node
                    end
                else
                    while pos > stride
                        previous = reinterpret(Float32, heights[pos - stride])
                        (previous > z || (previous == z && nodes[pos - stride] <= node)) && break
                        heights[pos] = heights[pos - stride]
                        nodes[pos] = nodes[pos - stride]
                        pos -= stride
                    end
                    heights[pos] = reinterpret(Int32, z)
                    nodes[pos] = node
                end
            end
            # Restore every token before visibility can stop at an opaque
            # hit. The fused scattering pass still needs the entire stack.
            if face_tokens !== nothing
                for h in 1:n_hits
                    pos = pixel + (h - 1) * stride
                    nodes[pos] = face_tokens[Int(nodes[pos])]
                end
            end
            if n_hits > 0
                area_active = true
                sky_active = sky_counts !== nothing
                for h in 1:n_hits
                    node_idx = Int(nodes[pixel + (h - 1) * stride])
                    1 <= node_idx <= n_nodes || continue
                    area_active || break
                    if sky_counts !== nothing && sky_active
                        @atomic :monotonic sky_counts[node_idx] += Int32(1)
                        sky_active = virtual_node_mask[node_idx]
                    end

                    @atomic :monotonic visible_counts[node_idx] += Int32(1)
                    area_active = virtual_node_mask[node_idx] || node_transparency[node_idx] > 0.0f0
                end
            end

            if dense_edge_counts !== nothing && accumulate_dense_edges && n_hits > 1
                nearest_above_idx = 0
                for h in 1:(n_hits - 1)
                    current_idx = Int(nodes[pixel + (h - 1) * stride])
                    if !virtual_node_mask[current_idx]
                        nearest_above_idx = current_idx
                    end

                    from_below_idx = 0
                    for k in (h + 1):n_hits
                        candidate_idx = Int(nodes[pixel + (k - 1) * stride])
                        if !virtual_node_mask[candidate_idx]
                            from_below_idx = candidate_idx
                            break
                        end
                    end

                    if from_below_idx != 0 &&
                       !(pavement_node_mask[current_idx] && pavement_node_mask[from_below_idx])
                        dense_idx = (current_idx - 1) * n_nodes + from_below_idx
                        @atomic :monotonic dense_edge_counts[dense_idx] += 1
                    end

                    next_idx = Int(nodes[pixel + h * stride])
                    if nearest_above_idx != 0 &&
                       !(pavement_node_mask[next_idx] && pavement_node_mask[nearest_above_idx])
                        dense_idx = (next_idx - 1) * n_nodes + nearest_above_idx
                        @atomic :monotonic dense_edge_counts[dense_idx] += 1
                    end
                end
            end
        end
    end
end

@inline _hit_height(hit) = hit[1]
@inline _hit_node(hit) = hit[2]

function _node_transparency_by_index(
    node_interception_by_index::Vector{Union{Nothing,InterceptionModel}},
    virtual_node_mask::Vector{Bool},
)
    out = zeros(Float64, length(node_interception_by_index))
    @inbounds for i in eachindex(node_interception_by_index)
        if virtual_node_mask[i]
            out[i] = 1.0
            continue
        end
        interception = node_interception_by_index[i]
        out[i] = interception === nothing ? 0.0 : clamp(interception.transparency, 0.0, 1.0)
    end
    return out
end

@inline function _projection_area_ratio(
    projection::DirectionProjectionResult,
    options::LightOptions,
    node_id::Int,
)
    options.area_ratio || return 1.0
    projected_pixels = get(projection.projected_pixels_area, node_id, 0.0)
    projected_pixels > 0.0 || return 1.0
    return get(projection.projected_mesh_area, node_id, 0.0) / projected_pixels
end

@inline function _projection_area_ratio(
    projection::DenseDirectionProjectionResult,
    options::LightOptions,
    node_idx::Int,
)
    options.area_ratio || return 1.0
    projected_pixels = projection.projected_pixels_area[node_idx]
    projected_pixels > 0.0 || return 1.0
    return projection.projected_mesh_area[node_idx] / projected_pixels
end

function _dense_projection_hits(projection::DirectionProjectionResult, geometry::InterceptionSceneData)
    return _dense_sector_int(projection.node_hits, geometry).values
end

function _dense_projection_hits(projection::DenseDirectionProjectionResult, geometry::InterceptionSceneData)
    return projection.node_hits
end

function _copy_projection_hits!(
    hits_per_node::Vector{Int},
    projection::DirectionProjectionResult,
    geometry::InterceptionSceneData,
)
    fill!(hits_per_node, 0)
    for (nid, h) in projection.node_hits
        hits_per_node[geometry.node_index[nid]] = h
    end
    return hits_per_node
end

function _copy_projection_hits!(
    hits_per_node::Vector{Int},
    projection::DenseDirectionProjectionResult,
    geometry::InterceptionSceneData,
)
    copyto!(hits_per_node, projection.node_hits)
    return hits_per_node
end

function _accumulate_projection_hits!(hits_per_node::Vector{Int}, projection::DirectionProjectionResult, geometry::InterceptionSceneData)
    for (nid, h) in projection.node_hits
        hits_per_node[geometry.node_index[nid]] += h
    end
    return nothing
end

function _accumulate_projection_hits!(
    hits_per_node::Vector{Int},
    projection::DenseDirectionProjectionResult,
    geometry::InterceptionSceneData,
)
    @inbounds for i in eachindex(hits_per_node)
        hits_per_node[i] += projection.node_hits[i]
    end
    return nothing
end

function _visible_area_from_projection(
    projection::DirectionProjectionResult,
    options::LightOptions,
    plotbox,
    virtual_nodes::Set{Int},
    stacks_sorted::Bool=false,
)
    visible_area = Dict{Int,Float64}()
    sizehint!(visible_area, length(projection.node_hits))
    pixel_area = _projection_pixel_area(options, plotbox)
    for stack in values(projection.pixel_hits)
        isempty(stack) && continue
        stacks_sorted || _sort_hit_stack!(stack)

        non_virtual_seen = false
        first_non_virtual = 0
        for hit in stack
            nid = _hit_node(hit)
            if nid in virtual_nodes
                if !non_virtual_seen
                    ratio = _projection_area_ratio(projection, options, nid)
                    visible_area[nid] = get(visible_area, nid, 0.0) + pixel_area * ratio
                end
            else
                first_non_virtual = nid
                non_virtual_seen = true
                break
            end
        end
        if first_non_virtual != 0
            ratio = _projection_area_ratio(projection, options, first_non_virtual)
            visible_area[first_non_virtual] = get(visible_area, first_non_virtual, 0.0) + pixel_area * ratio
        end
    end

    return visible_area
end

function _visible_area_from_projection_dense(
    projection::DirectionProjectionResult,
    options::LightOptions,
    plotbox,
    virtual_nodes::Set{Int},
    geometry::InterceptionSceneData,
    stacks_sorted::Bool=false,
)
    visible_area = zeros(Float64, length(geometry.node_ids))
    pixel_area = _projection_pixel_area(options, plotbox)
    for stack in values(projection.pixel_hits)
        isempty(stack) && continue
        stacks_sorted || _sort_hit_stack!(stack)

        non_virtual_seen = false
        first_non_virtual = 0
        for hit in stack
            nid = _hit_node(hit)
            if nid in virtual_nodes
                if !non_virtual_seen
                    ratio = _projection_area_ratio(projection, options, nid)
                    visible_area[geometry.node_index[nid]] += pixel_area * ratio
                end
            else
                first_non_virtual = nid
                non_virtual_seen = true
                break
            end
        end
        if first_non_virtual != 0
            ratio = _projection_area_ratio(projection, options, first_non_virtual)
            visible_area[geometry.node_index[first_non_virtual]] += pixel_area * ratio
        end
    end

    return visible_area
end

function _visible_area_from_projection_dense(
    projection::DirectionProjectionResult,
    options::LightOptions,
    plotbox,
    virtual_node_mask::Vector{Bool},
    node_transparency_by_index::Vector{Float64},
    geometry::InterceptionSceneData,
    stacks_sorted::Bool=false,
)
    visible_area = zeros(Float64, length(geometry.node_ids))
    return _visible_area_from_projection_dense!(
        visible_area,
        projection,
        options,
        plotbox,
        virtual_node_mask,
        node_transparency_by_index,
        geometry,
        stacks_sorted,
    )
end

function _visible_area_from_projection_dense!(
    visible_area::Vector{Float64},
    projection::DirectionProjectionResult,
    options::LightOptions,
    plotbox,
    virtual_node_mask::Vector{Bool},
    node_transparency_by_index::Vector{Float64},
    geometry::InterceptionSceneData,
    stacks_sorted::Bool=false,
)
    fill!(visible_area, 0.0)
    pixel_area = _projection_pixel_area(options, plotbox)
    for stack in values(projection.pixel_hits)
        isempty(stack) && continue
        stacks_sorted || _sort_hit_stack!(stack)

        for hit in stack
            nid = _hit_node(hit)
            node_idx = geometry.node_index[nid]
            if virtual_node_mask[node_idx]
                ratio = _projection_area_ratio(projection, options, nid)
                visible_area[node_idx] += pixel_area * ratio
                continue
            end

            transparency = node_transparency_by_index[node_idx]
            intercepted_fraction = 1.0 - transparency
            if intercepted_fraction > 0.0
                ratio = _projection_area_ratio(projection, options, nid)
                visible_area[node_idx] += pixel_area * intercepted_fraction * ratio
            end
            transparency > 0.0 || break
        end
    end

    return visible_area
end

function _visible_area_from_projection_dense(
    projection::DenseDirectionProjectionResult,
    options::LightOptions,
    plotbox,
    virtual_nodes::Set{Int},
    geometry::InterceptionSceneData,
    stacks_sorted::Bool=false,
)
    visible_area = zeros(Float64, length(geometry.node_ids))
    pixel_area = _projection_pixel_area(options, plotbox)
    for stack in values(projection.pixel_hits)
        isempty(stack) && continue
        stacks_sorted || _sort_hit_stack!(stack)

        non_virtual_seen = false
        first_non_virtual_idx = 0
        for hit in stack
            node_idx = _hit_node(hit)
            if geometry.node_ids[node_idx] in virtual_nodes
                if !non_virtual_seen
                    ratio = _projection_area_ratio(projection, options, node_idx)
                    visible_area[node_idx] += pixel_area * ratio
                end
            else
                first_non_virtual_idx = node_idx
                non_virtual_seen = true
                break
            end
        end
        if first_non_virtual_idx != 0
            ratio = _projection_area_ratio(projection, options, first_non_virtual_idx)
            visible_area[first_non_virtual_idx] += pixel_area * ratio
        end
    end

    return visible_area
end

function _visible_area_from_projection_dense(
    projection::DenseDirectionProjectionResult,
    options::LightOptions,
    plotbox,
    virtual_node_mask::Vector{Bool},
    node_transparency_by_index::Vector{Float64},
    geometry::InterceptionSceneData,
    stacks_sorted::Bool=false,
)
    visible_area = zeros(Float64, length(geometry.node_ids))
    return _visible_area_from_projection_dense!(
        visible_area,
        projection,
        options,
        plotbox,
        virtual_node_mask,
        node_transparency_by_index,
        geometry,
        stacks_sorted,
    )
end

function _visible_area_from_projection_dense!(
    visible_area::Vector{Float64},
    projection::DenseDirectionProjectionResult,
    options::LightOptions,
    plotbox,
    virtual_node_mask::Vector{Bool},
    node_transparency_by_index::Vector{Float64},
    geometry::InterceptionSceneData,
    stacks_sorted::Bool=false,
)
    fill!(visible_area, 0.0)
    pixel_area = _projection_pixel_area(options, plotbox)
    for stack in values(projection.pixel_hits)
        isempty(stack) && continue
        stacks_sorted || _sort_hit_stack!(stack)
        _accumulate_visible_area_dense!(
            visible_area,
            projection,
            stack,
            options,
            pixel_area,
            virtual_node_mask,
            node_transparency_by_index,
        )
    end

    return visible_area
end

# A projection borrowed from a workspace is valid until the next call
# using that workspace. Callers retaining projections always omit it.
function _prepared_direction_projection(
    prepared::PreparedInterceptionData,
    direction,
    options::LightOptions,
    workspace=nothing,
)
    return _direction_projection_cached(prepared.geometry, direction, options, prepared.cache_ctx;
        upper_hit=prepared.upper_hit, workspace)
end

function _prepared_opaque_ground_context(prepared::PreparedInterceptionData)
    any(_is_opaque_interception, prepared.node_interception_by_index) || return nothing
    nodes = Set(prepared.geometry.node_ids[i] for i in eachindex(prepared.node_interception_by_index)
        if _is_opaque_interception(prepared.node_interception_by_index[i]))
    return _opaque_ground_context(prepared.geometry, nodes)
end

function _opaque_first_order_projection(prepared, direction, options, context)
    geometry = prepared.geometry
    cache = _projection_cache_context(geometry.vertices, geometry.faces,
        context.face2node, geometry.plotbox, options)
    _direction_projection_cached(geometry.vertices, geometry.faces, context.face2node,
        direction, options, geometry.plotbox, cache; upper_hit=false,
        projection_workspace=geometry.projection_workspace)
end

@inline _is_zenith(d) = iszero(d[1]) && iszero(d[2]) && d[3] == 1
@inline _needs_zenith(prepared, direction) = isnothing(prepared.zenith[]) && _is_zenith(direction)

# Use the original pixel stacks before their workspace is recycled. Unlike
# light, geometric contact ignores transmission, facet side and area ratios.
function _geometric_zenith(prepared, projection, options; sorted=false)
    raw = options.area_ratio ? LightOptions(options; area_ratio=false) : options
    area = zeros(Float64, length(prepared.geometry.node_ids))
    return _opaque_sky_area!(area, prepared, projection, raw, zero(area); stacks_sorted=sorted)
end

function _first_order_visible_area(prepared, projection, direction, options, ::Nothing)
    visible = _visible_area_from_projection_dense(projection, options, prepared.geometry.plotbox,
        prepared.virtual_node_mask, prepared.node_transparency_by_index, prepared.geometry)
    if _needs_zenith(prepared, direction)
        prepared.zenith[] = options.area_ratio || _sky_has_transmitting_geometry(prepared) ?
            _geometric_zenith(prepared, projection, options; sorted=true) : visible
    end
    return visible
end

function _first_order_visible_area(prepared, projection, direction, options, context)
    geometry = prepared.geometry
    if _needs_zenith(prepared, direction)
        prepared.zenith[] = _geometric_zenith(prepared, projection, options)
    end
    facets = _opaque_first_order_projection(prepared, direction, options, context)
    visible = zeros(Float64, length(geometry.node_ids))
    pixel_area = _projection_pixel_area(options, geometry.plotbox)
    for stack in values(facets.pixel_hits)
        isempty(stack) && continue
        _sort_hit_stack!(stack)
        for hit in stack
            token = _hit_node(hit)
            node = _opaque_parent(context, token)
            index = geometry.node_index[node]
            normal = get(context.normals, token, nothing)
            if normal !== nothing
                if dot(normal, direction) > 0
                    visible[index] += pixel_area * _projection_area_ratio(facets, options, token)
                end
                break # The back side still blocks everything behind the ground.
            elseif prepared.virtual_node_mask[index]
                visible[index] += pixel_area * _projection_area_ratio(facets, options, token)
                continue
            end
            transparency = prepared.node_transparency_by_index[index]
            if transparency < 1
                visible[index] += pixel_area * (1 - transparency) *
                    _projection_area_ratio(facets, options, token)
            end
            prepared.upper_hit && break
            transparency > 0 || break
        end
    end
    return visible
end

# Emitters launch down the upward turtle direction. Reject a back-facing ground
# receiver, but stop the ray there rather than illuminating anything beneath it.
function _first_order_emitter_counts!(edges, observed, totals, projection,
    prepared, direction, options, context)
    if context === nothing
        if projection isa DenseDirectionProjectionResult
            _accumulate_emitter_transfer_counts!(edges, observed, totals, projection,
                prepared.emitter_node_mask, prepared.virtual_node_mask,
                prepared.geometry.node_ids; stacks_sorted=true)
        else
            _accumulate_emitter_transfer_counts!(edges, observed, totals, projection,
                prepared.emitter_nodes; virtual_nodes=prepared.virtual_nodes,
                stacks_sorted=true)
        end
        return nothing
    end
    facets = _opaque_first_order_projection(prepared, direction, options, context)
    for stack in values(facets.pixel_hits)
        isempty(stack) && continue
        _sort_hit_stack!(stack)
        for j in eachindex(stack)
            source = _stack_hit_node(stack, j)
            source in prepared.emitter_nodes || continue
            _duplicate_emitter_origin(stack, j, source) && continue
            origin_height = _stack_hit_height(stack, j)
            totals[source] = get(totals, source, 0) + 1
            last_observer, last_height = 0, 0.0
            for k in (j + 1):length(stack)
                token, height = _stack_hit_node(stack, k), _stack_hit_height(stack, k)
                node = _opaque_parent(context, token)
                node == source && _same_emitter_origin_depth(height, origin_height) && continue
                if node in prepared.virtual_nodes
                    if node != last_observer || !_same_emitter_origin_depth(height, last_height)
                        edge = _pack_emitter_edge(node, source)
                        observed[edge] = get(observed, edge, 0) + 1
                        last_observer, last_height = node, height
                    end
                    continue
                end
                normal = get(context.normals, token, nothing)
                if normal === nothing || dot(normal, direction) > 0
                    edge = _pack_emitter_edge(node, source)
                    edges[edge] = get(edges, edge, 0) + 1
                end
                break
            end
        end
    end
    return nothing
end

function _build_direction_projections(
    prepared::PreparedInterceptionData,
    turtle::TurtleGrid,
    options::LightOptions,
)
    n = length(turtle.sectors)
    n == 0 && return Any[]
    first_projection = _prepared_direction_projection(prepared, turtle.sectors[1].direction, options)
    projections = Vector{typeof(first_projection)}(undef, n)
    projections[1] = first_projection
    for i in 2:n
        projections[i] = _prepared_direction_projection(prepared, turtle.sectors[i].direction, options)
    end
    return projections
end

function _rasterize_direction_java(
    vertices,
    faces,
    face2node,
    direction,
    options::LightOptions,
    plotbox;
    cache_ctx=nothing,
    virtual_nodes=Set{Int}(),
    upper_hit::Bool=false,
)
    projection =
        _direction_projection_cached(vertices, faces, face2node, direction, options, plotbox, cache_ctx; upper_hit=upper_hit)
    return _visible_area_from_projection(projection, options, plotbox, virtual_nodes), projection.node_hits
end

function _accumulate_direction_projection!(
    pixel_hits,
    node_hits::Vector{Int},
    projected_mesh_area::Vector{Float64},
    projected_pixels_area::Vector{Float64},
    vertices,
    faces,
    stack_nodes::Vector{Int},
    face2node_index::Vector{Int},
    direction,
    plotbox,
    toricity::Bool,
    use_upper_hit::Bool,
    unit_scale::Float32,
    stack_type::Type{S},
) where {S}
    origin_x = plotbox.origin_x
    origin_y = plotbox.origin_y
    pix_x = plotbox.pix_x
    pix_y = plotbox.pix_y
    pixel_area = plotbox.pixel_area
    nx = plotbox.nx
    ny = plotbox.ny
    @inbounds for fi in eachindex(faces)
        f = faces[fi]
        _project_triangle!(
            pixel_hits,
            node_hits,
            projected_mesh_area,
            projected_pixels_area,
            stack_nodes[fi],
            face2node_index[fi],
            vertices[f[1]],
            vertices[f[2]],
            vertices[f[3]],
            direction,
            origin_x,
            origin_y,
            pix_x,
            pix_y,
            pixel_area,
            nx,
            ny,
            toricity,
            use_upper_hit,
            unit_scale,
            stack_type,
        )
    end
    return nothing
end

function _accumulate_direction_projection_prepared!(
    pixel_hits,
    node_hits::Vector{Int},
    projected_mesh_area::Vector{Float64},
    projected_pixels_area::Vector{Float64},
    vertices,
    faces,
    face2node_index::Vector{Int},
    direction,
    plotbox,
    toricity::Bool,
    use_upper_hit::Bool,
    unit_scale::Float32,
    stack_type::Type{S},
) where {S}
    origin_x = plotbox.origin_x
    origin_y = plotbox.origin_y
    pix_x = plotbox.pix_x
    pix_y = plotbox.pix_y
    pixel_area = plotbox.pixel_area
    nx = plotbox.nx
    ny = plotbox.ny
    scratch = RasterScanlineScratch()
    @inbounds for fi in eachindex(faces)
        f = faces[fi]
        node_idx = face2node_index[fi]
        _project_triangle!(
            pixel_hits,
            node_hits,
            projected_mesh_area,
            projected_pixels_area,
            node_idx,
            node_idx,
            vertices[f[1]],
            vertices[f[2]],
            vertices[f[3]],
            direction,
            origin_x,
            origin_y,
            pix_x,
            pix_y,
            pixel_area,
            nx,
            ny,
            toricity,
            use_upper_hit,
            unit_scale,
            stack_type,
            scratch,
        )
    end
    return nothing
end

function _direction_projection_materialized(
    vertices,
    faces,
    face2node,
    face2node_index::Vector{Int},
    node_ids::Vector{Int},
    direction,
    options::LightOptions,
    plotbox;
    upper_hit::Union{Nothing,Bool}=nothing,
    dense_pixel_hits::Bool=true,
)
    toricity = _cfg_toricity(options)
    use_upper_hit = upper_hit === nothing ? false : Bool(upper_hit)
    unit_scale = 1.0f0
    stack_type = _pixel_hit_stack_type(options, plotbox)
    use_dense_table = dense_pixel_hits && _use_dense_pixel_hits(plotbox)
    pixel_hits = _pixel_hits_table(stack_type, use_dense_table, plotbox, use_upper_hit)
    node_hits = zeros(Int, length(node_ids))
    projected_mesh_area = zeros(Float64, length(node_ids))
    projected_pixels_area = zeros(Float64, length(node_ids))
    _accumulate_direction_projection!(
        pixel_hits,
        node_hits,
        projected_mesh_area,
        projected_pixels_area,
        vertices,
        faces,
        face2node,
        face2node_index,
        direction,
        plotbox,
        toricity,
        use_upper_hit,
        unit_scale,
        stack_type,
    )
    node_hits_map = _dense_int_node_map(node_ids, node_hits)
    projected_mesh_area_map = _dense_float_node_map(node_ids, projected_mesh_area)
    projected_pixels_area_map = _dense_float_node_map(node_ids, projected_pixels_area)
    _apply_debug_drop_leading_hit!(
        pixel_hits,
        node_hits_map,
        projected_pixels_area_map,
        plotbox,
        options,
    )
    return DirectionProjectionResult(pixel_hits, node_hits_map, projected_mesh_area_map, projected_pixels_area_map)
end

function _direction_projection_prepared(
    vertices,
    faces,
    face2node_index::Vector{Int},
    node_ids::Vector{Int},
    direction,
    options::LightOptions,
    plotbox;
    upper_hit::Union{Nothing,Bool}=nothing,
    dense_pixel_hits::Bool=true,
    workspace=nothing,
)
    cells = Base.checked_mul(plotbox.nx, plotbox.ny)
    toricity = _cfg_toricity(options)
    use_upper_hit = upper_hit === nothing ? false : Bool(upper_hit)
    unit_scale = 1.0f0
    stack_type = _pixel_hit_stack_type(options, plotbox)
    use_dense_table = dense_pixel_hits && _use_dense_pixel_hits(plotbox)
    use_flat_hit_pool =
        use_dense_table &&
        !use_upper_hit &&
        (stack_type === Vector{HitRecord}) &&
        (cells <= typemax(FlatPoolInt)) &&
        (length(node_ids) <= typemax(FlatPoolInt))
    # A flat pool slot must fit in FlatPoolInt even at full occupancy.
    if workspace !== nothing && cells > typemax(FlatPoolInt)
        workspace = nothing
    end
    pixel_hits =
        if workspace !== nothing
            _reset_hits!(workspace, cells)
        elseif use_flat_hit_pool
            FlatPixelHitBuilder(cells)
        else
            _pixel_hits_table(stack_type, use_dense_table, plotbox, use_upper_hit)
        end
    node_hits = zeros(Int, length(node_ids))
    projected_mesh_area = zeros(Float64, length(node_ids))
    projected_pixels_area = zeros(Float64, length(node_ids))
    _accumulate_direction_projection_prepared!(
        pixel_hits,
        node_hits,
        projected_mesh_area,
        projected_pixels_area,
        vertices,
        faces,
        face2node_index,
        direction,
        plotbox,
        toricity,
        use_upper_hit,
        unit_scale,
        stack_type,
    )
    if workspace !== nothing
        _finalize_flat_pixel_hits(workspace.builder, workspace.hits)
    elseif use_flat_hit_pool
        pixel_hits = _finalize_flat_pixel_hits(pixel_hits)
    end
    _apply_debug_drop_leading_hit!(
        pixel_hits,
        node_hits,
        projected_pixels_area,
        plotbox,
        options,
        node_ids,
    )
    return DenseDirectionProjectionResult(pixel_hits, node_hits, projected_mesh_area, projected_pixels_area)
end

function _direction_projection(vertices, faces, face2node, direction, options::LightOptions, plotbox;
    upper_hit::Union{Nothing,Bool}=nothing, projection_workspace=nothing)
    node_ids = unique(face2node)
    node_index = Dict{Int,Int}(nid => i for (i, nid) in enumerate(node_ids))
    face2node_index = [node_index[nid] for nid in face2node]
    frame = _projection_raster_inputs(vertices, faces, direction, options, plotbox, projection_workspace)
    return _direction_projection_materialized(
        frame.vertices,
        faces,
        face2node,
        face2node_index,
        node_ids,
        frame.direction,
        options,
        frame.plotbox;
        upper_hit=upper_hit,
        dense_pixel_hits=false,
    )
end

function _direction_projection(
    geometry::InterceptionSceneData,
    direction,
    options::LightOptions;
    upper_hit::Union{Nothing,Bool}=nothing,
)
    frame = _projection_raster_inputs(geometry.vertices, geometry.faces, direction,
        options, geometry.plotbox, geometry.projection_workspace)
    return _direction_projection_materialized(
        frame.vertices,
        geometry.faces,
        geometry.face2node,
        geometry.face2node_index,
        geometry.node_ids,
        frame.direction,
        options,
        frame.plotbox;
        upper_hit=upper_hit,
        dense_pixel_hits=true,
    )
end

function _direction_projection_cached(vertices, faces, face2node, direction, options::LightOptions, plotbox, cache_ctx;
    upper_hit::Bool=false, projection_workspace=nothing)
    if cache_ctx === nothing
        return _direction_projection(vertices, faces, face2node, direction, options, plotbox; upper_hit, projection_workspace)
    end

    path = _projection_cache_path(cache_ctx, direction, upper_hit)
    if isfile(path)
        cached = _read_projection_cache(path)
        cached !== nothing && return cached
        rm(path; force=true)
    end

    result = _direction_projection(vertices, faces, face2node, direction, options, plotbox; upper_hit, projection_workspace)
    _write_projection_cache(path, result)
    return result
end

function _direction_projection_cached(
    geometry::InterceptionSceneData,
    direction,
    options::LightOptions,
    cache_ctx;
    upper_hit::Bool=false,
    workspace=nothing,
)
    if cache_ctx === nothing
        frame = _projection_raster_inputs(geometry.vertices, geometry.faces, direction,
            options, geometry.plotbox, geometry.projection_workspace)
        return _direction_projection_prepared(
            frame.vertices,
            geometry.faces,
            geometry.face2node_index,
            geometry.node_ids,
            frame.direction,
            options,
            frame.plotbox;
            upper_hit=upper_hit,
            dense_pixel_hits=true,
            workspace,
        )
    end

    path = _projection_cache_path(cache_ctx, direction, upper_hit)
    if isfile(path)
        cached = _read_projection_cache(path)
        cached !== nothing && return cached
        rm(path; force=true)
    end

    frame = _projection_raster_inputs(geometry.vertices, geometry.faces, direction,
        options, geometry.plotbox, geometry.projection_workspace)
    result = _direction_projection_materialized(
        frame.vertices,
        geometry.faces,
        geometry.face2node,
        geometry.face2node_index,
        geometry.node_ids,
        frame.direction,
        options,
        frame.plotbox;
        upper_hit=upper_hit,
        dense_pixel_hits=false,
    )
    _write_projection_cache(path, result)
    return result
end

function _paving_mesh(plotbox, cobble_count::Int, first_node_id::Int)
    # Match Java BoxPaving behavior: compute paving in cm with float-based coordinates.
    x_min_m = Float32(plotbox.origin_x)
    y_min_m = Float32(plotbox.origin_y)
    x_max_m = Float32(plotbox.origin_x + plotbox.xdim)
    y_max_m = Float32(plotbox.origin_y + plotbox.ydim)

    plot_x_m = Float64(Float32(x_max_m - x_min_m))
    plot_y_m = Float64(Float32(y_max_m - y_min_m))
    plot_area_m2 = plot_x_m * plot_y_m
    cobble_area_m2 = plot_area_m2 / max(cobble_count, 1)
    cobble_edge_m = sqrt(cobble_area_m2)

    nx = max(1, floor(Int, plot_x_m / cobble_edge_m))
    ny = max(1, floor(Int, plot_y_m / cobble_edge_m))
    cobble_x_cm = (plot_x_m / nx) * 100.0
    cobble_y_cm = (plot_y_m / ny) * 100.0

    x_min_cm = Float64(Float32(x_min_m * 100.0f0))
    y_min_cm = Float64(Float32(y_min_m * 100.0f0))
    x_max_cm = Float64(Float32(x_max_m * 100.0f0))
    y_max_cm = Float64(Float32(y_max_m * 100.0f0))

    min_size_cm = 1e-4
    z_cm = Float32(0.5)

    vertices = StaticArrays.SVector{3,Float64}[]
    faces = PlantGeom.Face3[]
    face2node = Int[]
    node_area = Dict{Int,Float64}()

    node_id = first_node_id
    x_cm = x_min_cm
    while x_cm < x_max_cm
        x_size_cm = (x_cm + cobble_x_cm > x_max_cm) ? (x_max_cm - x_cm) : cobble_x_cm
        if x_size_cm > min_size_cm
            y_cm = y_min_cm
            while y_cm < y_max_cm
                y_size_cm = (y_cm + cobble_y_cm > y_max_cm) ? (y_max_cm - y_cm) : cobble_y_cm
                if y_size_cm > min_size_cm
                    x_center_cm = x_cm + (x_size_cm / 2.0)
                    y_center_cm = y_cm + (y_size_cm / 2.0)

                    x0 = Float32(-x_size_cm / 2.0)
                    x1 = Float32(x_size_cm / 2.0)
                    y0 = Float32(-y_size_cm / 2.0)
                    y1 = Float32(y_size_cm / 2.0)
                    xc = Float32(x_center_cm)
                    yc = Float32(y_center_cm)
                    # Match Java cm->m conversion path (float scaling by 0.01f).
                    p1x = Float32(x0 + xc) * 0.01f0
                    p2x = Float32(x1 + xc) * 0.01f0
                    p3x = Float32(x1 + xc) * 0.01f0
                    p4x = Float32(x0 + xc) * 0.01f0
                    p1y = Float32(y0 + yc) * 0.01f0
                    p2y = Float32(y0 + yc) * 0.01f0
                    p3y = Float32(y1 + yc) * 0.01f0
                    p4y = Float32(y1 + yc) * 0.01f0
                    z_m = z_cm * 0.01f0

                    p1 = StaticArrays.SVector{3,Float64}(Float64(p1x), Float64(p1y), Float64(z_m))
                    p2 = StaticArrays.SVector{3,Float64}(Float64(p2x), Float64(p2y), Float64(z_m))
                    p3 = StaticArrays.SVector{3,Float64}(Float64(p3x), Float64(p3y), Float64(z_m))
                    p4 = StaticArrays.SVector{3,Float64}(Float64(p4x), Float64(p4y), Float64(z_m))

                    base = length(vertices)
                    push!(vertices, p1, p2, p3, p4)
                    push!(faces, PlantGeom.Face3(base + 1, base + 2, base + 3))
                    push!(faces, PlantGeom.Face3(base + 1, base + 3, base + 4))
                    push!(face2node, node_id, node_id)
                    node_area[node_id] = (x_size_cm * y_size_cm) / 10000.0
                    node_id += 1
                end
                y_cm += cobble_y_cm
            end
        end
        x_cm += cobble_x_cm
    end

    return vertices, faces, face2node, node_area
end

function _scene_geometry_for_interception(
    scene::PlantGeom.SceneGeometry,
    models::LightModels,
    options::LightOptions,
)
    raw_vertices = GeometryBasics.decompose(GeometryBasics.Point3, scene.merged_mesh)
    vertices = [StaticArrays.SVector{3,Float64}(v[1], v[2], v[3]) for v in raw_vertices]
    all_faces = collect(GeometryBasics.decompose(PlantGeom.Face3, scene.merged_mesh))
    all_face2node = collect(scene.face2node)

    ignored = _ignored_group_types(models)
    all_node_ids = unique(all_face2node)
    all_node_group, all_node_type = _scene_group_type_maps(scene, all_node_ids)
    missing = Set{Tuple{String,String}}()
    ignored_nodes = _ignored_node_ids(all_node_ids, all_node_group, all_node_type, ignored)
    for nid in all_node_ids
        nid in ignored_nodes && continue
        group = strip(get(all_node_group, nid, ""))
        type_name = strip(get(all_node_type, nid, ""))
        _type_model(models, group, type_name) === nothing && push!(missing, (group, type_name))
    end
    if !isempty(missing)
        details = join(["($(repr(g)), $(repr(t)))" for (g, t) in sort!(collect(missing))], ", ")
        error("Missing models for simulated geometry nodes: $details")
    end
    faces, face2node =
        if isempty(ignored_nodes)
            all_faces, all_face2node
        else
            kept_faces = PlantGeom.Face3[]
            kept_face2node = Int[]
            sizehint!(kept_faces, length(all_faces))
            sizehint!(kept_face2node, length(all_face2node))
            for i in eachindex(all_faces)
                node_id = all_face2node[i]
                node_id in ignored_nodes && continue
                push!(kept_faces, all_faces[i])
                push!(kept_face2node, node_id)
            end
            kept_faces, kept_face2node
        end
    isempty(face2node) && error("No intercepting geometry left after applying ignore rules.")

    plotbox = _plotbox(scene, vertices, options.pixel_size)

    node_ids = isempty(ignored_nodes) ? all_node_ids : filter(!in(ignored_nodes), all_node_ids)
    node_index = Dict{Int,Int}(nid => i for (i, nid) in enumerate(node_ids))
    face2node_index = [node_index[nid] for nid in face2node]
    node_group = Dict{Int,String}(nid => get(all_node_group, nid, "") for nid in node_ids)
    node_group_by_index = [get(node_group, nid, "") for nid in node_ids]
    pavement_node_mask = [group == "pavement" for group in node_group_by_index]
    node_type = Dict{Int,String}(nid => get(all_node_type, nid, "") for nid in node_ids)
    node_type_by_index = [get(node_type, nid, "") for nid in node_ids]
    geometry = InterceptionSceneData(
        vertices,
        faces,
        face2node,
        face2node_index,
        node_ids,
        node_index,
        plotbox,
        options.toricity ? nothing : PerpendicularProjectionWorkspace(vertices, faces),
        node_group,
        node_group_by_index,
        pavement_node_mask,
        node_type,
        node_type_by_index,
    )
    _opaque_ground_context(geometry, models) # Validate even without scattering.
    return geometry
end

_light_render_geometry(geometry::InterceptionSceneData) =
    LightRenderGeometry(geometry.vertices, geometry.faces, geometry.face2node)

function _interception_area_per_node_from_geometry(geometry::InterceptionSceneData)
    area = zeros(Float64, length(geometry.node_ids))
    @inbounds for i in eachindex(geometry.faces)
        f = geometry.faces[i]
        a = _triangle_area3d(geometry.vertices[f[1]], geometry.vertices[f[2]], geometry.vertices[f[3]])
        area[geometry.face2node_index[i]] += a
    end
    return _all_dense_float_node_map(geometry.node_ids, area)
end

function _node_absorptance_maps_from_geometry(
    options::LightOptions,
    geometry::InterceptionSceneData,
    virtual_node_mask::Vector{Bool},
    node_interception_by_index::Vector{Union{Nothing,InterceptionModel}},
)
    sf_default_par = _default_scattering_factor_local(options, "PAR")
    sf_default_nir = _default_scattering_factor_local(options, "NIR")
    par = zeros(Float64, length(geometry.node_ids))
    nir = zeros(Float64, length(geometry.node_ids))
    @inbounds for i in eachindex(geometry.node_ids)
        if virtual_node_mask[i]
            par[i] = 0.0
            nir[i] = 0.0
            continue
        end
        interception = node_interception_by_index[i]
        props = interception === nothing ? nothing : interception.optical_properties
        if props === nothing
            par[i] = clamp(1.0 - sf_default_par, 0.0, 1.0)
            nir[i] = clamp(1.0 - sf_default_nir, 0.0, 1.0)
            continue
        end
        has_par = get(props.extras, "__has_par", true)
        has_nir = get(props.extras, "__has_nir", true)
        par_sf = has_par ? props.par : sf_default_par
        nir_sf = has_nir ? props.nir : sf_default_nir
        par[i] = clamp(1.0 - par_sf, 0.0, 1.0)
        nir[i] = clamp(1.0 - nir_sf, 0.0, 1.0)
    end
    return _all_dense_float_node_map(geometry.node_ids, par), _all_dense_float_node_map(geometry.node_ids, nir)
end

function _node_absorptance_per_band_from_geometry(
    scene::PlantGeom.SceneGeometry,
    models::LightModels,
    options::LightOptions,
    geometry::InterceptionSceneData,
    virtual_nodes::Set{Int},
    band::String,
)
    virtual_node_mask = [nid in virtual_nodes for nid in geometry.node_ids]
    node_interception_by_index = _resolved_node_interception_models(geometry, models)
    par, nir = _node_absorptance_maps_from_geometry(options, geometry, virtual_node_mask, node_interception_by_index)
    return uppercase(band) == "NIR" ? nir : par
end

function _prepare_interception_data(
    scene::PlantGeom.SceneGeometry,
    models::LightModels,
    options::LightOptions;
    include_budget_maps::Bool=false,
)
    geometry = _scene_geometry_for_interception(scene, models, options)
    node_interception_by_index = _resolved_node_interception_models(geometry, models)
    virtual_nodes = _virtual_sensor_node_ids(geometry, node_interception_by_index)
    virtual_node_mask = [nid in virtual_nodes for nid in geometry.node_ids]
    upper_hit = _use_upper_hit_pixel_table(models, options)
    cache_ctx = _projection_cache_context(geometry.vertices, geometry.faces, geometry.face2node, geometry.plotbox, options)
    emitter_power_per_band_per_node = _emitter_power_per_band_per_node(
        scene, models, geometry.node_group, geometry.node_type,
    )
    emit_par = get(emitter_power_per_band_per_node, "PAR", Dict{Int,Float64}())
    emit_nir = get(emitter_power_per_band_per_node, "NIR", Dict{Int,Float64}())
    emitter_power_per_band_by_index = Dict{String,Vector{Float64}}()
    for (band, power_per_node) in emitter_power_per_band_per_node
        values = zeros(Float64, length(geometry.node_ids))
        for (nid, power) in power_per_node
            haskey(geometry.node_index, nid) || continue
            values[geometry.node_index[nid]] = power
        end
        emitter_power_per_band_by_index[band] = values
    end
    emitter_par_power_by_index = get(
        emitter_power_per_band_by_index,
        "PAR",
        zeros(Float64, length(geometry.node_ids)),
    )
    emitter_nir_power_by_index = get(
        emitter_power_per_band_by_index,
        "NIR",
        zeros(Float64, length(geometry.node_ids)),
    )
    emitter_nodes = Set{Int}()
    for power_per_node in values(emitter_power_per_band_per_node)
        for nid in keys(power_per_node)
            haskey(geometry.node_index, nid) && push!(emitter_nodes, nid)
        end
    end
    emitter_node_mask = [nid in emitter_nodes for nid in geometry.node_ids]

    component_area_per_node =
        include_budget_maps ? _interception_area_per_node_from_geometry(geometry) : nothing
    absorption_par_per_node = nothing
    absorption_nir_per_node = nothing
    if include_budget_maps
        absorption_par_per_node, absorption_nir_per_node =
            _node_absorptance_maps_from_geometry(options, geometry, virtual_node_mask, node_interception_by_index)
    end

    return PreparedInterceptionData(
        geometry,
        Ref{Union{Nothing,Vector{Float64}}}(nothing),
        node_interception_by_index,
        _node_transparency_by_index(node_interception_by_index, virtual_node_mask),
        virtual_nodes,
        virtual_node_mask,
        upper_hit,
        cache_ctx,
        emit_par,
        emit_nir,
        emitter_par_power_by_index,
        emitter_nir_power_by_index,
        emitter_power_per_band_per_node,
        emitter_power_per_band_by_index,
        emitter_nodes,
        emitter_node_mask,
        component_area_per_node,
        absorption_par_per_node,
        absorption_nir_per_node,
    )
end

function _rastergpu_backend_max_buffer_length(backend)
    occursin("Metal", string(typeof(backend))) || return nothing
    for mod in Base.loaded_modules_array()
        if nameof(mod) == :Metal && isdefined(mod, :device)
            try
                device = Base.invokelatest(getproperty(mod, :device))
                hasproperty(device, :maxBufferLength) || return nothing
                limit = getproperty(device, :maxBufferLength)
                return Int128(limit)
            catch
                return nothing
            end
        end
    end
    return nothing
end

function _rastergpu_backend_maybe_collect(backend)
    occursin("Metal", string(typeof(backend))) || return nothing
    for mod in Base.loaded_modules_array()
        if nameof(mod) == :Metal && isdefined(mod, :maybe_collect)
            try
                Base.invokelatest(getproperty(mod, :maybe_collect); will_block=true)
            catch
            end
            return nothing
        end
    end
    return nothing
end

function _rastergpu_backend_memory_info(backend)
    occursin("Metal", string(typeof(backend))) || return nothing
    for mod in Base.loaded_modules_array()
        if nameof(mod) == :Metal && isdefined(mod, :device)
            try
                device = Base.invokelatest(getproperty(mod, :device))
                working_set =
                    hasproperty(device, :recommendedMaxWorkingSetSize) ?
                    Int128(getproperty(device, :recommendedMaxWorkingSetSize)) :
                    Int128(0)
                allocated =
                    hasproperty(device, :currentAllocatedSize) ?
                    Int128(getproperty(device, :currentAllocatedSize)) :
                    Int128(0)
                free = working_set > 0 ? max(working_set - allocated, Int128(0)) : Int128(0)
                return (working_set=working_set, allocated=allocated, free=free)
            catch
                return nothing
            end
        end
    end
    return nothing
end

_rastergpu_limit_label(limit) = limit === nothing ? "unknown" : string(limit)
_rastergpu_memory_label(x) = x === nothing ? "unknown" : string(x)

function _rastergpu_config_context(
    config::RasterGPUBackendConfig;
    n_pixels=nothing,
    n_tiles=nothing,
    tile_size=nothing,
    tile_face_capacity=nothing,
    max_hits=nothing,
    edge_key_capacity=nothing,
    dense_pairs=nothing,
    stackless_top_hit=nothing,
    fused_dense_edges=nothing,
)
    fields = String[
        "max_hits_per_pixel=$(config.max_hits_per_pixel)",
        "tile_size=$(config.tile_size)",
        "tile_face_capacity=$(config.tile_face_capacity)",
        "top_hit_tile_size=$(config.top_hit_tile_size)",
        "top_hit_tile_face_capacity=$(config.top_hit_tile_face_capacity)",
        "edge_accumulation=$(config.edge_accumulation)",
        "dense_edge_limit_bytes=$(config.dense_edge_limit_bytes)",
    ]
    n_pixels === nothing || push!(fields, "n_pixels=$n_pixels")
    n_tiles === nothing || push!(fields, "n_tiles=$n_tiles")
    tile_size === nothing || push!(fields, "effective_tile_size=$tile_size")
    tile_face_capacity === nothing || push!(fields, "effective_tile_face_capacity=$tile_face_capacity")
    max_hits === nothing || push!(fields, "effective_max_hits_per_pixel=$max_hits")
    edge_key_capacity === nothing || push!(fields, "edge_key_capacity=$edge_key_capacity")
    dense_pairs === nothing || push!(fields, "dense_edge_pairs=$dense_pairs")
    stackless_top_hit === nothing || push!(fields, "stackless_top_hit=$stackless_top_hit")
    fused_dense_edges === nothing || push!(fields, "fused_dense_edges=$fused_dense_edges")
    return join(fields, ", ")
end

function _rastergpu_throw_buffer_size_error(
    buffer_name::AbstractString,
    ::Type{T},
    count::Int128,
    bytes::Int128,
    limit,
    config::RasterGPUBackendConfig;
    reason::AbstractString,
    context::AbstractString,
) where {T}
    error(
        "RasterGPU buffer allocation preflight failed for $buffer_name: $reason. " *
        "requested_count=$count, eltype=$T, requested_bytes=$bytes, " *
        "backend_buffer_limit_bytes=$(_rastergpu_limit_label(limit)). " *
        "Config/context: $context. " *
        "Reduce the controlling RasterGPUBackendConfig fields, for example tile_size, " *
        "tile_face_capacity, top_hit_tile_face_capacity, max_hits_per_pixel, " *
        "edge_accumulation, or dense_edge_limit_bytes.",
    )
end

function _rastergpu_checked_buffer_count(
    buffer_name::AbstractString,
    ::Type{T},
    count,
    config::RasterGPUBackendConfig;
    backend_limit=nothing,
    context::AbstractString="",
) where {T}
    count128 = Int128(count)
    bytes = count128 * Int128(sizeof(T))
    if count128 < 0
        _rastergpu_throw_buffer_size_error(
            buffer_name,
            T,
            count128,
            bytes,
            backend_limit,
            config;
            reason="negative element count",
            context=context,
        )
    end
    if count128 > Int128(typemax(Int))
        _rastergpu_throw_buffer_size_error(
            buffer_name,
            T,
            count128,
            bytes,
            backend_limit,
            config;
            reason="element count exceeds typemax(Int)",
            context=context,
        )
    end
    if bytes > Int128(typemax(Int))
        _rastergpu_throw_buffer_size_error(
            buffer_name,
            T,
            count128,
            bytes,
            backend_limit,
            config;
            reason="requested byte size exceeds typemax(Int)",
            context=context,
        )
    end
    if backend_limit !== nothing && bytes > backend_limit
        _rastergpu_throw_buffer_size_error(
            buffer_name,
            T,
            count128,
            bytes,
            backend_limit,
            config;
            reason="requested byte size exceeds backend buffer limit",
            context=context,
        )
    end
    return Int(count128)
end

function _rastergpu_checked_product(
    name::AbstractString,
    ::Type{T},
    factors,
    config::RasterGPUBackendConfig;
    backend_limit=nothing,
    context::AbstractString="",
) where {T}
    count = Int128(1)
    for factor in factors
        count *= Int128(factor)
    end
    return _rastergpu_checked_buffer_count(
        name,
        T,
        count,
        config;
        backend_limit=backend_limit,
        context=context,
    )
end

_rastergpu_device_allocation_len(n::Int) = max(n, 1)
_rastergpu_device_allocation_len(n::Int128) = max(n, Int128(1))

function _rastergpu_device_buffer_bytes_i128(::Type{T}, count::Integer) where {T}
    return _rastergpu_device_allocation_len(Int128(count)) * Int128(sizeof(T))
end

_rastergpu_allocate(backend, ::Type{T}, n::Integer; unified=false) where {T} =
    KernelAbstractions.allocate(backend, T, _rastergpu_device_allocation_len(Int(n)); unified)

function _rastergpu_device_buffer_bytes(::Type{T}, count::Integer) where {T}
    return _rastergpu_device_buffer_bytes_i128(T, Int(count))
end

function _rastergpu_largest_buffers(buffers, n::Int=6)
    pairs = sort!(collect(buffers); by=last, rev=true)
    isempty(pairs) && return ""
    return join(("$(first(pair))=$(last(pair))" for pair in Iterators.take(pairs, n)), ", ")
end

function _rastergpu_check_total_allocation_bytes(
    buffers,
    config::RasterGPUBackendConfig;
    memory_info=nothing,
    context::AbstractString="",
)
    memory_info === nothing && return sum(last, buffers; init=Int128(0))

    requested = sum(last, buffers; init=Int128(0))
    budget = _rastergpu_total_allocation_budget(memory_info)
    budget === nothing && return requested

    if requested > budget
        error(
            "RasterGPU aggregate device allocation preflight failed: requested_device_bytes=$requested, " *
            "available_budget_bytes=$budget, metal_working_set_bytes=$(memory_info.working_set), " *
            "metal_current_allocated_bytes=$(memory_info.allocated), metal_free_bytes=$(memory_info.free). " *
            "Largest buffers: $(_rastergpu_largest_buffers(buffers)). " *
            "Config/context: $context. " *
            "Reduce RasterGPUBackendConfig(tile_face_capacity, tile_size, max_hits_per_pixel), " *
            "use edge_accumulation=:auto so dense topology can replace oversized sparse edge keys when smaller, " *
            "or use a coarser pixel_size.",
        )
    end
    return requested
end

function _rastergpu_total_allocation_budget(memory_info)
    memory_info === nothing && return nothing
    working_set = memory_info.working_set
    working_set <= 0 && return nothing
    allocated = memory_info.allocated
    free = memory_info.free
    working_budget = max(fld(working_set * Int128(3), Int128(4)) - allocated, Int128(0))
    free_budget = fld(free * Int128(17), Int128(20))
    return min(working_budget, free_budget)
end

function _rastergpu_choose_dense_edge_accumulation(
    config::RasterGPUBackendConfig;
    stackless_top_hit::Bool,
    dense_pairs::Int128,
    dense_bytes::Int128,
    sparse_total_bytes::Int128,
    dense_total_bytes::Int128,
    memory_info=nothing,
)
    stackless_top_hit && return false
    dense_pairs <= Int128(typemax(Int)) || return false

    dense_under_config_limit = dense_bytes <= Int128(config.dense_edge_limit_bytes)
    dense_smaller_than_sparse = dense_total_bytes <= sparse_total_bytes

    if config.edge_accumulation == :dense_atomic
        return dense_under_config_limit
    elseif config.edge_accumulation == :auto
        !dense_smaller_than_sparse && return false
        dense_under_config_limit && return true
        budget = _rastergpu_total_allocation_budget(memory_info)
        budget === nothing && return false
        return dense_total_bytes <= budget
    end

    return false
end

# Direction-dependent buffers may grow on finite scenes. Preflight the
# allocation before replacing any storage, keeping the scene on the device.
function _rastergpu_direction_buffers(
    prepared::PreparedInterceptionData,
    config::RasterGPUBackendConfig,
    plotbox,
    ground;
    needs_edges::Bool,
    pixel_capacity::Int=0,
    tile_capacity::Int=0,
)
    backend = config.backend
    geometry = prepared.geometry
    buffer_limit = _rastergpu_backend_max_buffer_length(backend)
    n_vertices = length(geometry.vertices)
    n_faces = length(geometry.faces)
    n_nodes = length(geometry.node_ids)
    max_hits = config.max_hits_per_pixel
    tile_size = prepared.upper_hit ? config.top_hit_tile_size : config.tile_size
    tile_face_capacity = prepared.upper_hit ? config.top_hit_tile_face_capacity : config.tile_face_capacity

    n_pixels = _rastergpu_checked_product(
        "n_pixels",
        UInt8,
        (plotbox.nx, plotbox.ny),
        config;
        context=_rastergpu_config_context(config; tile_size=tile_size, tile_face_capacity=tile_face_capacity),
    )
    n_pixels = max(n_pixels, pixel_capacity)
    n_tiles_x = cld(plotbox.nx, tile_size)
    n_tiles_y = cld(plotbox.ny, tile_size)
    n_tiles = _rastergpu_checked_product(
        "n_tiles",
        UInt8,
        (n_tiles_x, n_tiles_y),
        config;
        context=_rastergpu_config_context(config; n_pixels=n_pixels, tile_size=tile_size, tile_face_capacity=tile_face_capacity),
    )
    n_tiles = max(n_tiles, tile_capacity)
    n_tokens = ground === nothing ? n_nodes : n_nodes + length(ground.facets)
    stackless_top_hit = ground === nothing && prepared.upper_hit && tile_size == 1
    # Direct, first-order bins are depth-major: a smaller projection can use
    # more layers of the same storage. Start below the safety ceiling on large
    # grids and replay a direction if it needs more layers.
    elastic = geometry.projection_workspace !== nothing && !needs_edges &&
        ground === nothing && !prepared.upper_hit &&
        tile_size == 1 && isempty(prepared.emitter_nodes) &&
        _rastergpu_fused_dense_supported(config) && n_tiles >= 65536
    allocated_depth = elastic ? min(tile_face_capacity, 32) : tile_face_capacity
    tile_candidate_len = _rastergpu_checked_product(
        "RasterGPU tile_faces_dev/tile_unwrapped_i_dev/tile_unwrapped_j_dev",
        Int32,
        (n_tiles, allocated_depth),
        config;
        backend_limit=buffer_limit,
        context=_rastergpu_config_context(
            config;
            n_pixels=n_pixels,
            n_tiles=n_tiles,
            tile_size=tile_size,
            tile_face_capacity=tile_face_capacity,
            max_hits=max_hits,
            stackless_top_hit=stackless_top_hit,
        ),
    )
    base_context = _rastergpu_config_context(
        config;
        n_pixels=n_pixels,
        n_tiles=n_tiles,
        tile_size=tile_size,
        tile_face_capacity=tile_face_capacity,
        max_hits=max_hits,
        stackless_top_hit=stackless_top_hit,
    )
    _rastergpu_checked_buffer_count(
        "RasterGPU counts_dev",
        Int32,
        n_pixels,
        config;
        backend_limit=buffer_limit,
        context=base_context,
    )
    _rastergpu_checked_buffer_count(
        "RasterGPU overflow_dev/tile_overflow_dev",
        Int32,
        1,
        config;
        backend_limit=buffer_limit,
        context=base_context,
    )
    _rastergpu_checked_buffer_count(
        "RasterGPU tile_counts_dev",
        Int32,
        n_tiles,
        config;
        backend_limit=buffer_limit,
        context=base_context,
    )
    max_edges = max(2 * (max_hits - 1), 0)
    edge_key_capacity_i128 = stackless_top_hit ? Int128(0) : Int128(n_pixels) * Int128(max_edges)
    dense_pairs = Int128(n_nodes) * Int128(n_nodes)
    dense_bytes = dense_pairs * Int128(sizeof(Int32))
    sparse_edge_bytes =
        _rastergpu_device_buffer_bytes_i128(UInt64, edge_key_capacity_i128) +
        _rastergpu_device_buffer_bytes_i128(Int32, n_pixels)
    full_stack_len_i128 = stackless_top_hit ? Int128(0) : Int128(n_pixels) * Int128(max_hits)
    full_stack_bytes =
        _rastergpu_device_buffer_bytes_i128(UInt32, full_stack_len_i128) +
        _rastergpu_device_buffer_bytes_i128(Float32, full_stack_len_i128)
    stackless_stack_bytes =
        _rastergpu_device_buffer_bytes_i128(UInt32, 1) +
        _rastergpu_device_buffer_bytes_i128(Float32, 1)
    fused_dense_candidate =
        ground === nothing &&
        !stackless_top_hit &&
        isempty(prepared.emitter_nodes) &&
        dense_pairs <= Int128(typemax(Int)) &&
        tile_size == 1 &&
        _rastergpu_fused_dense_supported(config)

    growing = pixel_capacity > 0
    common_device_buffers = Pair{String,Int128}[
        "counts_dev" => _rastergpu_device_buffer_bytes(Int32, n_pixels),
        "tile_counts_dev" => _rastergpu_device_buffer_bytes(Int32, n_tiles),
        "tile_faces_dev" => _rastergpu_device_buffer_bytes(Int32, tile_candidate_len),
        "tile_unwrapped_i_dev" => _rastergpu_device_buffer_bytes(Int32, tile_candidate_len),
    ]
    # On growth the backend already accounts for the resident scene.
    if !growing
        append!(common_device_buffers, (
            "vertex_x_dev" => _rastergpu_device_buffer_bytes(Float32, n_vertices),
            "vertex_y_dev" => _rastergpu_device_buffer_bytes(Float32, n_vertices),
            "vertex_z_dev" => _rastergpu_device_buffer_bytes(Float32, n_vertices),
            "face_i_dev" => _rastergpu_device_buffer_bytes(Int32, n_faces),
            "face_j_dev" => _rastergpu_device_buffer_bytes(Int32, n_faces),
            "face_k_dev" => _rastergpu_device_buffer_bytes(Int32, n_faces),
            "face2node_index_dev" => _rastergpu_device_buffer_bytes(Int32, n_faces),
            "node_transparency_dev" => _rastergpu_device_buffer_bytes(Float32, n_nodes),
            "virtual_node_mask_dev" => _rastergpu_device_buffer_bytes(Bool, n_nodes),
            "pavement_node_mask_dev" => _rastergpu_device_buffer_bytes(Bool, n_nodes),
            "node_ids_dev" => _rastergpu_device_buffer_bytes(Int, n_nodes),
            "overflow_dev" => _rastergpu_device_buffer_bytes(Int32, 1),
            "node_counts_dev" => _rastergpu_device_buffer_bytes(Int32, n_nodes),
            "visible_counts_dev" => _rastergpu_device_buffer_bytes(Int32, n_tokens),
            "projected_mesh_area_dev" => _rastergpu_device_buffer_bytes(Float32, n_tokens),
            "projected_pixels_area_dev" => _rastergpu_device_buffer_bytes(Float32, n_tokens),
            "sector_area_dev" => _rastergpu_device_buffer_bytes(Float32, n_nodes),
            "tile_overflow_dev" => _rastergpu_device_buffer_bytes(Int32, 1),
        ))
        if ground !== nothing
            push!(common_device_buffers,
                "ground_facets_dev" => _rastergpu_device_buffer_bytes(_RasterGPUFacet, length(ground.facets)),
                "ground_duplicates_dev" => _rastergpu_device_buffer_bytes(Int32, length(ground.ground_nodes)))
        end
        if !isempty(prepared.emitter_nodes)
            push!(common_device_buffers, "emitter_slots_dev" => _rastergpu_device_buffer_bytes(Int32, n_nodes))
        end
    end
    common_device_bytes = sum(last, common_device_buffers; init=Int128(0))
    # Direct bins store only node and depth. Other paths retain both
    # unwrapped tile coordinates until their second rasterization pass.
    tile_j_bytes = _rastergpu_device_buffer_bytes(Int32, tile_candidate_len)
    placeholder_bytes = _rastergpu_device_buffer_bytes(Int32, 1)
    sparse_total_bytes = common_device_bytes + full_stack_bytes + sparse_edge_bytes +
        (stackless_top_hit ? placeholder_bytes : tile_j_bytes)
    dense_total_bytes =
        common_device_bytes + (stackless_top_hit || fused_dense_candidate ? placeholder_bytes : tile_j_bytes) +
        (fused_dense_candidate ? stackless_stack_bytes : full_stack_bytes) +
        _rastergpu_device_buffer_bytes_i128(Int32, dense_pairs)

    _rastergpu_backend_maybe_collect(backend)
    memory_info = _rastergpu_backend_memory_info(backend)
    dense_enabled = needs_edges && _rastergpu_choose_dense_edge_accumulation(
        config;
        stackless_top_hit=stackless_top_hit,
        dense_pairs=dense_pairs,
        dense_bytes=dense_bytes,
        sparse_total_bytes=sparse_total_bytes,
        dense_total_bytes=dense_total_bytes,
        memory_info=memory_info,
    )
    if needs_edges && !stackless_top_hit && config.edge_accumulation == :dense_atomic && !dense_enabled
        error(
            "RasterGPU edge_accumulation=:dense_atomic requires a dense $n_nodes x $n_nodes edge matrix " *
            "within dense_edge_limit_bytes=$(config.dense_edge_limit_bytes). " *
            "Requested dense_edge_pairs=$dense_pairs, dense_edge_bytes=$dense_bytes. " *
            "Increase RasterGPUBackendConfig(dense_edge_limit_bytes=...) or use edge_accumulation=:auto.",
        )
    end
    if dense_enabled
        _rastergpu_checked_buffer_count(
            "RasterGPU dense_edge_counts_dev/dense_edge_counts_host",
            Int32,
            dense_pairs,
            config;
            backend_limit=buffer_limit,
            context=_rastergpu_config_context(
                config;
                n_pixels=n_pixels,
                n_tiles=n_tiles,
                tile_size=tile_size,
                tile_face_capacity=tile_face_capacity,
                max_hits=max_hits,
                edge_key_capacity=edge_key_capacity_i128,
                dense_pairs=dense_pairs,
                stackless_top_hit=stackless_top_hit,
            ),
        )
    end
    sparse_enabled =
        needs_edges && !stackless_top_hit &&
        !dense_enabled &&
        config.edge_accumulation != :dense_atomic &&
        edge_key_capacity_i128 > 0
    edge_key_capacity =
        sparse_enabled ?
        _rastergpu_checked_product(
            "RasterGPU edge_keys_dev",
            UInt64,
            (n_pixels, max_edges),
            config;
            backend_limit=buffer_limit,
            context=base_context,
        ) :
        0
    # First-order runs can reuse the direct bins without an edge matrix.
    fused_dense_enabled =
        ground === nothing &&
        !prepared.upper_hit && (dense_enabled || !needs_edges) &&
        isempty(prepared.emitter_nodes) &&
        tile_size == 1 &&
        _rastergpu_fused_dense_supported(config)
    stackless_projection = stackless_top_hit || fused_dense_enabled
    stack_len = stackless_projection ? 0 : _rastergpu_checked_product(
        "RasterGPU nodes_dev/heights_dev",
        UInt32,
        (n_pixels, max_hits),
        config;
        backend_limit=buffer_limit,
        context=_rastergpu_config_context(
            config;
            n_pixels=n_pixels,
            n_tiles=n_tiles,
            tile_size=tile_size,
            tile_face_capacity=tile_face_capacity,
            max_hits=max_hits,
            edge_key_capacity=edge_key_capacity_i128,
            dense_pairs=dense_pairs,
            stackless_top_hit=stackless_top_hit,
            fused_dense_edges=fused_dense_enabled,
        ),
    )
    stack_alloc_len = stackless_projection ? 1 : stack_len

    device_buffers = Pair{String,Int128}[
        common_device_buffers...,
        "tile_unwrapped_j_dev" => (stackless_projection ? placeholder_bytes : tile_j_bytes),
        "nodes_dev" => _rastergpu_device_buffer_bytes(UInt32, stack_alloc_len),
        "heights_dev" => _rastergpu_device_buffer_bytes(Float32, stack_alloc_len),
    ]
    dense_enabled && !growing && push!(
        device_buffers,
        "dense_edge_counts_dev" => _rastergpu_device_buffer_bytes(Int32, Int(dense_pairs)),
    )
    sparse_enabled && begin
        push!(device_buffers, "edge_keys_dev" => _rastergpu_device_buffer_bytes(UInt64, edge_key_capacity))
        push!(device_buffers, "edge_key_counts_dev" => _rastergpu_device_buffer_bytes(Int32, n_pixels))
    end
    _rastergpu_check_total_allocation_bytes(
        device_buffers,
        config;
        memory_info=memory_info,
        context=_rastergpu_config_context(
            config;
            n_pixels=n_pixels,
            n_tiles=n_tiles,
            tile_size=tile_size,
            tile_face_capacity=tile_face_capacity,
            max_hits=max_hits,
            edge_key_capacity=edge_key_capacity_i128,
            dense_pairs=dense_pairs,
            stackless_top_hit=stackless_top_hit,
            fused_dense_edges=fused_dense_enabled,
        ),
    )

    shared = KernelAbstractions.supports_unified(backend)
    # Compacted transfer pairs reuse the tile list after rasterization.
    compact = shared && dense_enabled && _rastergpu_compact_dense_enabled(n_nodes, shared)
    buffers = (
        counts_dev=_rastergpu_allocate(backend, Int32, n_pixels),
        nodes_dev=_rastergpu_allocate(backend, UInt32, stack_alloc_len),
        heights_dev=_rastergpu_allocate(backend, Float32, stack_alloc_len),
        tile_counts_dev=_rastergpu_allocate(backend, Int32, n_tiles),
        tile_faces_dev=_rastergpu_allocate(backend, Int32, tile_candidate_len; unified=compact),
        tile_unwrapped_i_dev=_rastergpu_allocate(backend, Int32, tile_candidate_len),
        tile_unwrapped_j_dev=_rastergpu_allocate(backend, Int32, stackless_projection ? 1 : tile_candidate_len),
        edge_keys_dev=sparse_enabled ? _rastergpu_allocate(backend, UInt64, edge_key_capacity) : nothing,
        edge_key_counts_dev=sparse_enabled ? _rastergpu_allocate(backend, Int32, n_pixels) : nothing,
    )
    return buffers, dense_enabled
end

function _rastergpu_scene_data(
    prepared::PreparedInterceptionData,
    config::RasterGPUBackendConfig,
    ; needs_edges::Bool=true,
)
    backend = config.backend
    KernelAbstractions.supports_atomics(backend) ||
        error("RasterGPUBackend requires a KernelAbstractions backend with atomic support.")

    geometry = prepared.geometry
    plotbox = geometry.plotbox
    if geometry.projection_workspace !== nothing
        # Bootstrap from physical geometry, never from an arbitrarily enlarged
        # scene domain. The actual direction supplies the exact requested pitch.
        seed = _perpendicular_projection_frame!(geometry.projection_workspace,
            geometry.vertices, StaticArrays.SVector(0.0, 0.0, 1.0),
            min(plotbox.pix_x, plotbox.pix_y), nothing)
        plotbox = seed.plotbox
    end
    n_vertices = length(geometry.vertices)
    n_faces = length(geometry.faces)
    n_nodes = length(geometry.node_ids)
    max_hits = config.max_hits_per_pixel
    tile_size = prepared.upper_hit ? config.top_hit_tile_size : config.tile_size
    tile_face_capacity = prepared.upper_hit ? config.top_hit_tile_face_capacity : config.tile_face_capacity

    face2node_index = Int32.(geometry.face2node_index)
    ground = _rastergpu_ground_facets(prepared, face2node_index)
    n_tokens = ground === nothing ? n_nodes : n_nodes + length(ground.facets)
    buffers, dense_enabled = _rastergpu_direction_buffers(prepared, config, plotbox, ground; needs_edges)
    vertex_x = Vector{Float32}(undef, n_vertices)
    vertex_y = similar(vertex_x)
    vertex_z = similar(vertex_x)
    # The finite fast path only writes indices referenced by a face.
    workspace = geometry.projection_workspace
    if workspace !== nothing && length(workspace.used) < n_vertices
        fill!(vertex_x, 0f0)
        fill!(vertex_y, 0f0)
        fill!(vertex_z, 0f0)
    end
    face_i = Int32[f[1] for f in geometry.faces]
    face_j = Int32[f[2] for f in geometry.faces]
    face_k = Int32[f[3] for f in geometry.faces]

    # Prefer shared memory for the small buffers exchanged with the host
    # every sector. Static geometry, pixel stacks and tile bins stay private.
    shared = KernelAbstractions.supports_unified(backend)
    moving_vertices = shared && geometry.projection_workspace !== nothing
    vertex_x_dev = _rastergpu_allocate(backend, Float32, n_vertices; unified=moving_vertices)
    vertex_y_dev = _rastergpu_allocate(backend, Float32, n_vertices; unified=moving_vertices)
    vertex_z_dev = _rastergpu_allocate(backend, Float32, n_vertices; unified=moving_vertices)
    face_i_dev = _rastergpu_allocate(backend, Int32, n_faces)
    face_j_dev = _rastergpu_allocate(backend, Int32, n_faces)
    face_k_dev = _rastergpu_allocate(backend, Int32, n_faces)
    face2node_index_dev = _rastergpu_allocate(backend, Int32, n_faces)
    node_transparency_dev = _rastergpu_allocate(backend, Float32, n_nodes)
    virtual_node_mask_dev = _rastergpu_allocate(backend, Bool, n_nodes)
    pavement_node_mask_dev = _rastergpu_allocate(backend, Bool, n_nodes)
    node_ids_dev = _rastergpu_allocate(backend, Int, n_nodes)

    # Finite grids fill every coordinate from the directional frame before
    # the first kernel. Only periodic grids reuse the world coordinates.
    if n_vertices > 0 && geometry.projection_workspace === nothing
        _rastergpu_pack_vertices!(vertex_x, vertex_y, vertex_z, geometry.vertices)
        KernelAbstractions.copyto!(backend, vertex_x_dev, vertex_x)
        KernelAbstractions.copyto!(backend, vertex_y_dev, vertex_y)
        KernelAbstractions.copyto!(backend, vertex_z_dev, vertex_z)
    end
    n_faces > 0 && begin
        KernelAbstractions.copyto!(backend, face_i_dev, face_i)
        KernelAbstractions.copyto!(backend, face_j_dev, face_j)
        KernelAbstractions.copyto!(backend, face_k_dev, face_k)
        KernelAbstractions.copyto!(backend, face2node_index_dev, face2node_index)
    end
    n_nodes > 0 && begin
        KernelAbstractions.copyto!(backend, node_transparency_dev, Float32.(prepared.node_transparency_by_index))
        KernelAbstractions.copyto!(backend, virtual_node_mask_dev, prepared.virtual_node_mask)
        KernelAbstractions.copyto!(backend, pavement_node_mask_dev, geometry.pavement_node_mask)
        KernelAbstractions.copyto!(backend, node_ids_dev, geometry.node_ids)
    end

    overflow_dev = _rastergpu_allocate(backend, Int32, 1; unified=shared)
    node_counts_dev = _rastergpu_allocate(backend, Int32, n_nodes; unified=shared)
    visible_counts_dev = _rastergpu_allocate(backend, Int32, n_tokens)
    projected_mesh_area_dev = _rastergpu_allocate(backend, Float32, n_tokens)
    projected_pixels_area_dev = _rastergpu_allocate(backend, Float32, n_tokens)
    sector_area_dev = _rastergpu_allocate(backend, Float32, n_nodes; unified=shared)
    tile_overflow_dev = _rastergpu_allocate(backend, Int32, 1; unified=shared)

    dense_pairs = dense_enabled ? n_nodes * n_nodes : 0
    dense_edge_counts_dev = dense_enabled ? _rastergpu_allocate(backend, Int32, dense_pairs) : nothing
    dense_edge_counts_host = dense_enabled ? zeros(Int32, dense_pairs) : nothing
    emitter_info = isempty(prepared.emitter_nodes) ? nothing : _rastergpu_emitter_info(prepared, backend)
    return RasterGPUSceneData(
        prepared,
        emitter_info,
        _rastergpu_ground_data(backend, ground, shared),
        backend,
        vertex_x_dev,
        vertex_y_dev,
        vertex_z_dev,
        face_i_dev,
        face_j_dev,
        face_k_dev,
        face2node_index_dev,
        # The CPU raster visits faces in source order and uses a stable depth
        # sort. Node indices give the same order only for grouped faces.
        ground !== nothing || !issorted(face2node_index),
        node_transparency_dev,
        virtual_node_mask_dev,
        pavement_node_mask_dev,
        node_ids_dev,
        buffers.counts_dev,
        buffers.nodes_dev,
        buffers.heights_dev,
        overflow_dev,
        node_counts_dev,
        visible_counts_dev,
        projected_mesh_area_dev,
        projected_pixels_area_dev,
        sector_area_dev,
        nothing,
        nothing,
        dense_edge_counts_dev,
        buffers.edge_keys_dev,
        buffers.edge_key_counts_dev,
        buffers.tile_counts_dev,
        buffers.tile_faces_dev,
        buffers.tile_unwrapped_i_dev,
        buffers.tile_unwrapped_j_dev,
        tile_overflow_dev,
        # Only emitter fallback and overflow diagnostics need host stacks.
        Int32[],
        UInt32[],
        Float32[],
        zeros(Int32, 1),
        zeros(Int32, n_nodes),
        zeros(Float32, n_nodes),
        dense_edge_counts_host,
        UInt64[],
        Int32[],
        UInt64[],
        Int32[],
        zeros(Int32, 1),
        config.workgroupsize,
        max_hits,
        tile_size,
        tile_face_capacity,
        config.edge_accumulation,
        config.dense_edge_limit_bytes,
        config.validate,
        config,
        plotbox,
        1.0,
        geometry.projection_workspace === nothing ? Float32[] : vertex_x,
        geometry.projection_workspace === nothing ? Float32[] : vertex_y,
        geometry.projection_workspace === nothing ? Float32[] : vertex_z,
    )
end

function _rastergpu_clear_direction!(data::RasterGPUSceneData, sky_counts=nothing)
    geometry = data.prepared.geometry
    # Clear capacity, including padding left by a larger preceding direction.
    n_pixels = length(data.counts_dev)
    n_nodes = length(geometry.node_ids)
    ndrange = max(n_pixels, length(data.projected_mesh_area_dev))
    ndrange == 0 && return data
    kernel = _rastergpu_clear_direction_kernel!(data.backend, data.workgroupsize)
    kernel(
        data.counts_dev,
        data.overflow_dev,
        data.node_counts_dev,
        data.visible_counts_dev,
        data.projected_mesh_area_dev,
        data.projected_pixels_area_dev,
        data.sector_area_dev,
        sky_counts,
        n_pixels,
        n_nodes;
        ndrange=ndrange,
    )
    return data
end

function _rastergpu_direction_size(data, plotbox)
    n_pixels = _rastergpu_checked_product("n_pixels", UInt8, (plotbox.nx, plotbox.ny), data.config)
    n_tiles = _rastergpu_checked_product("n_tiles", UInt8,
        (cld(plotbox.nx, data.tile_size), cld(plotbox.ny, data.tile_size)), data.config)
    return n_pixels, n_tiles
end

function _rastergpu_grow_direction_buffers!(data::RasterGPUSceneData, plotbox, pixel_size=nothing, remaining_sectors=())
    n_pixels, n_tiles = _rastergpu_direction_size(data, plotbox)
    n_pixels <= length(data.counts_dev) && n_tiles <= length(data.tile_counts_dev) && return data
    pixel_capacity = max(n_pixels, length(data.counts_dev))
    tile_capacity = max(n_tiles, length(data.tile_counts_dev))
    # Only scan ahead when a finite projection actually outgrows its buffers.
    # A bounds-only frame leaves the current sector's rotated vertices intact.
    geometry = data.prepared.geometry
    workspace = geometry.projection_workspace
    if workspace !== nothing
        for sector in remaining_sectors
            frame = _perpendicular_projection_frame!(workspace, geometry.vertices, sector.direction, pixel_size, nothing)
            box = frame === nothing ? geometry.plotbox : frame.plotbox
            pixels, tiles = _rastergpu_direction_size(data, box)
            pixel_capacity = max(pixel_capacity, pixels)
            tile_capacity = max(tile_capacity, tiles)
        end
    end
    config = data.config
    # Retain the chosen representation when :auto selected dense or sparse
    # storage: those device array types are part of the prepared cache type.
    policy = data.dense_edge_counts_dev === nothing ? :sparse_host_reduce : :dense_atomic
    # :auto may already have admitted a larger dense matrix after checking the
    # backend memory budget. Reusing it must not reapply the explicit-policy cap.
    dense_limit = data.dense_edge_counts_dev === nothing ? config.dense_edge_limit_bytes :
        max(config.dense_edge_limit_bytes, sizeof(Int32) * length(data.dense_edge_counts_dev))
    allocation_config = _rastergpu_config_with(config; edge_accumulation=policy,
        dense_edge_limit_bytes=dense_limit)
    buffers, _ = _rastergpu_direction_buffers(data.prepared, allocation_config, plotbox, data.opaque;
        pixel_capacity, tile_capacity,
        needs_edges=data.dense_edge_counts_dev !== nothing || data.edge_keys_dev !== nothing)
    for name in keys(buffers)
        setfield!(data, name, getfield(buffers, name))
    end
    return data
end

# The projection frame comes from untyped scene fields. Specialize the whole
# conversion on its vertex array so dispatch happens once per direction.
function _rastergpu_pack_vertices!(x, y, z, vertices)
    for host in (x, y, z)
        length(host) == length(vertices) || resize!(host, length(vertices))
    end
    @inbounds for i in eachindex(vertices)
        v = vertices[i]
        x[i] = Float32(v[1])
        y[i] = Float32(v[2])
        z[i] = Float32(v[3])
    end
    return nothing
end

function _rastergpu_direction_inputs!(data::RasterGPUSceneData, direction, options::LightOptions, remaining_sectors=())
    geometry = data.prepared.geometry
    workspace = geometry.projection_workspace
    packed = !options.toricity && workspace !== nothing && !(data.backend isa KernelAbstractions.CPU)
    inputs = if packed
        target = _RasterXYZ(data.vertex_x_host, data.vertex_y_host, data.vertex_z_host)
        _perpendicular_projection_frame!(workspace, geometry.vertices, direction, options.pixel_size, target)
    else
        _projection_raster_inputs(geometry.vertices, geometry.faces, direction,
            options, geometry.plotbox, workspace)
    end
    if inputs === nothing  # horizontal ray
        inputs = (; vertices=geometry.vertices, direction, plotbox=geometry.plotbox)
        packed = false
    end
    _rastergpu_grow_direction_buffers!(data, inputs.plotbox, options.pixel_size, remaining_sectors)
    if !options.toricity || geometry.projection_workspace !== nothing
        packed || _rastergpu_pack_vertices!(data.vertex_x_host, data.vertex_y_host, data.vertex_z_host, inputs.vertices)
        KernelAbstractions.copyto!(data.backend, data.vertex_x_dev, data.vertex_x_host)
        KernelAbstractions.copyto!(data.backend, data.vertex_y_dev, data.vertex_y_host)
        KernelAbstractions.copyto!(data.backend, data.vertex_z_dev, data.vertex_z_host)
        KernelAbstractions.synchronize(data.backend)
    end
    data.active_plotbox = inputs.plotbox
    data.projection_area_scale = hasproperty(inputs, :area_scale) ? inputs.area_scale : 1.0
    return inputs.direction
end

function _rastergpu_clear_tile_bins!(data::RasterGPUSceneData)
    n_tiles = length(data.tile_counts_dev)
    n_tiles == 0 && return data
    kernel = _rastergpu_clear_tile_bins_kernel!(data.backend, data.workgroupsize)
    kernel(
        data.tile_counts_dev,
        data.tile_overflow_dev,
        n_tiles;
        ndrange=n_tiles,
    )
    return data
end

function _rastergpu_throw_on_overflow!(data::RasterGPUSceneData)
    copyto!(data.overflow_host, data.overflow_dev)
    iszero(only(data.overflow_host)) && return nothing
    resize!(data.counts_host, length(data.counts_dev))
    copyto!(data.counts_host, data.counts_dev)
    _rastergpu_hit_limit_error(data, data.counts_host)
end

function _rastergpu_hit_limit_error(data, counts)
    pixel = findfirst(>(data.max_hits_per_pixel), counts)
    observed_count = Int(counts[pixel])
    max_count, max_pixel = findmax(counts)
    error(
        "RasterGPU max_hits_per_pixel=$(data.max_hits_per_pixel) exceeded for pixel $pixel. " *
        "Observed $observed_count hits at that pixel; observed_max_hits_per_pixel=$(Int(max_count)) " *
        "at pixel $max_pixel. Increase RasterGPUBackendConfig(max_hits_per_pixel=...).",
    )
end

function _rastergpu_throw_on_tile_overflow!(data::RasterGPUSceneData)
    copyto!(data.tile_overflow_host, data.tile_overflow_dev)
    iszero(only(data.tile_overflow_host)) && return nothing
    resize!(data.tile_counts_host, length(data.tile_counts_dev))
    copyto!(data.tile_counts_host, data.tile_counts_dev)
    _rastergpu_tile_limit_error(data)
end

function _rastergpu_tile_limit_error(data)
    tile = findfirst(>(data.tile_face_capacity), data.tile_counts_host)
    observed_count = Int(data.tile_counts_host[tile])
    max_count, max_tile = findmax(data.tile_counts_host)
    capacity_field = data.prepared.upper_hit ? "top_hit_tile_face_capacity" : "tile_face_capacity"
    tile_size_field = data.prepared.upper_hit ? "top_hit_tile_size" : "tile_size"
    error(
        "RasterGPU $capacity_field=$(data.tile_face_capacity) exceeded for tile $tile. " *
        "Observed $observed_count candidate faces at that tile; observed_max_tile_face_capacity=$(Int(max_count)) " *
        "at tile $max_tile. " *
        "Increase RasterGPUBackendConfig($capacity_field=...) or use a smaller $tile_size_field.",
    )
end

# Reduce integer coverage before scaling. Summing a small Float32 pixel
# area once per hit loses significant power on large, well-lit surfaces.
KernelAbstractions.@kernel function _rastergpu_scale_coverage_kernel!(
    area, visible, sky_counts, sky, mesh, pixels, virtual, transparency, facets, pixel_area, area_ratio,
)
    token = @index(Global, Linear)
    @inbounds begin
        count = visible[token]
        n_nodes = length(area)
        if count > 0 || (sky !== nothing && token <= n_nodes)
            ratio = area_ratio ? _rastergpu_area_ratio(mesh, pixels, token) : 1.0f0
            if sky !== nothing && token <= n_nodes
                sky[token] = Float32(sky_counts[token]) * ratio
            end
            if count > 0
                projected = Float32(count) * pixel_area * ratio
                if facets !== nothing && token > n_nodes
                    parent = Int(facets[token - n_nodes].parent)
                    @atomic :monotonic area[parent] += projected
                else
                    # An opaque parent has only facet tokens. Its own count
                    # stays zero, so this store cannot race the atomic adds.
                    area[token] = virtual[token] ? projected : projected * (1.0f0 - transparency[token])
                end
            end
        end
    end
end

function _rastergpu_sky_buffer(data::RasterGPUSceneData)
    if data.sky_area_dev === nothing
        # Incrementing a Float32 by one stalls at 2^24 hits. Keep the integer
        # reduction device-local and transfer only its scaled per-node output.
        data.sky_counts_dev = _rastergpu_allocate(data.backend, Int32, length(data.sector_area_host))
        data.sky_area_dev = _rastergpu_allocate(data.backend, Float32, length(data.sector_area_host);
            unified=KernelAbstractions.supports_unified(data.backend))
    end
    return data.sky_area_dev
end

function _rastergpu_accumulate_sky!(visible_sum, data, buffer, sector)
    counts = _rastergpu_host_values!(data.sector_area_host, buffer)
    scale = _sky_sector_weight(sector) * data.active_plotbox.pixel_area * data.projection_area_scale
    _accumulate_scaled!(visible_sum, counts, scale)
end

# Retry before the caller can consume a partial set of pixels. Counts still
# include *every* covered face, even when the candidate buffer was too small.
function _rastergpu_expand_bins!(data, n_tiles, depth)
    depth >= data.tile_face_capacity && return false
    copyto!(data.tile_overflow_host, data.tile_overflow_dev)
    iszero(only(data.tile_overflow_host)) && return false
    resize!(data.tile_counts_host, length(data.tile_counts_dev))
    copyto!(data.tile_counts_host, data.tile_counts_dev)
    observed = Int(maximum(data.tile_counts_host))
    observed > data.tile_face_capacity && _rastergpu_tile_limit_error(data)
    # In direct bins each candidate is one hit. Report the configured hit
    # ceiling before attempting a larger allocation that would be unusable.
    observed > data.max_hits_per_pixel && _rastergpu_hit_limit_error(data, data.tile_counts_host)
    observed > depth || error("Inconsistent RasterGPU candidate overflow")
    backend = data.backend
    len = _rastergpu_checked_product("RasterGPU expanded bins", Int32,
        (n_tiles, observed), data.config; backend_limit=_rastergpu_backend_max_buffer_length(backend))
    bytes = _rastergpu_device_buffer_bytes(Int32, len)
    _rastergpu_backend_maybe_collect(backend)
    _rastergpu_check_total_allocation_bytes(
        ["tile_faces_dev" => bytes, "tile_unwrapped_i_dev" => bytes], data.config;
        memory_info=_rastergpu_backend_memory_info(backend),
        context=_rastergpu_config_context(data.config; n_tiles, tile_face_capacity=observed))
    tokens = _rastergpu_allocate(backend, Int32, len)
    heights = _rastergpu_allocate(backend, Int32, len)
    data.tile_faces_dev = tokens
    data.tile_unwrapped_i_dev = heights
    return true
end

function _rastergpu_project_direction!(
    data::RasterGPUSceneData,
    direction,
    options::LightOptions;
    accumulate_dense_edges::Bool=false,
    sky_area=nothing,
    remaining_sectors=(),
)
    geometry = data.prepared.geometry
    # Finite projections rotate the raster, but facet normals stay in world coordinates.
    world_direction = data.opaque === nothing ? nothing :
        (Float32(direction[1]), Float32(direction[2]), Float32(direction[3]))
    source_direction = direction
    direction = _rastergpu_direction_inputs!(data, direction, options, remaining_sectors)
    plotbox = data.active_plotbox
    n_faces = length(geometry.faces)
    n_pixels = plotbox.nx * plotbox.ny
    n_nodes = length(geometry.node_ids)
    # KA queues kernels in order on this task. Wait at host reads, not
    # between clearing scratch space and the kernel that consumes it.
    save_zenith = _needs_zenith(data.prepared, source_direction)
    sky_counts = sky_area === nothing ? nothing : data.sky_counts_dev
    # Use integer hit counts before optical corrections. Reuse an existing
    # reduction whenever possible. A transmitting or one-sided mesh without
    # a sky-view request needs a temporary counter only on the first pass.
    if save_zenith && sky_counts === nothing &&
            (data.opaque !== nothing || _sky_has_transmitting_geometry(data.prepared))
        sky_counts = _rastergpu_allocate(data.backend, Int32, n_nodes)
    end
    _rastergpu_clear_direction!(data, sky_counts)

    if n_faces > 0 && n_pixels > 0 && n_nodes > 0
        _rastergpu_clear_tile_bins!(data)
        n_tiles_x = cld(plotbox.nx, data.tile_size)
        n_tiles_y = cld(plotbox.ny, data.tile_size)
        n_tiles = n_tiles_x * n_tiles_y
        use_top_hit_kernel =
            data.opaque === nothing && data.prepared.upper_hit &&
            (!options.toricity ||
             (plotbox.nx % data.tile_size == 0 && plotbox.ny % data.tile_size == 0))
        direct = _rastergpu_direct_bins(data) || (use_top_hit_kernel && data.tile_size == 1)

        capacity = direct ? min(data.tile_face_capacity, length(data.tile_faces_dev) ÷ n_tiles) :
            data.tile_face_capacity
        params = RasterGPUProjectionParams(
            Float32(direction[1]), Float32(direction[2]), Float32(direction[3]),
            Float32(plotbox.origin_x), Float32(plotbox.origin_y),
            Float32(plotbox.pix_x), Float32(plotbox.pix_y), Float32(plotbox.pixel_area),
            plotbox.nx, plotbox.ny, n_tiles_x, n_tiles_y, data.tile_size,
            capacity, options.toricity, options.area_ratio,
            data.max_hits_per_pixel, n_nodes, accumulate_dense_edges, data.sort_by_face,
        )
        face_tokens = data.sort_by_face ? data.face2node_index_dev : nothing
        bin_kernel = data.tile_size == 1 ?
            _rastergpu_bin_faces_to_covered_pixel_tiles_kernel!(data.backend, data.workgroupsize) :
            _rastergpu_bin_faces_to_tiles_kernel!(data.backend, data.workgroupsize)
        bin_kernel(
            data.tile_counts_dev,
            data.tile_faces_dev,
            data.tile_unwrapped_i_dev,
            data.tile_unwrapped_j_dev,
            data.tile_overflow_dev,
            data.projected_mesh_area_dev,
            data.projected_pixels_area_dev,
            data.vertex_x_dev,
            data.vertex_y_dev,
            data.vertex_z_dev,
            data.face_i_dev,
            data.face_j_dev,
            data.face_k_dev,
            data.face2node_index_dev,
            params, direct ? data.node_counts_dev : nothing;
            ndrange=n_faces,
        )
        # All consumers clamp the tile counts. Check for overflows only at
        # the next required host read, keeping projection on the same queue.
        if direct
            if accumulate_dense_edges && _rastergpu_use_fused_dense_edges(data)
                dense_pairs = length(data.dense_edge_counts_dev)
                if dense_pairs > 0
                    clear_dense_kernel = _rastergpu_clear_dense_counts_kernel!(data.backend, data.workgroupsize)
                    clear_dense_kernel(data.dense_edge_counts_dev; ndrange=dense_pairs)
                end
            end
            reduce_bins! = _rastergpu_reduce_bins_kernel!(data.backend, data.workgroupsize)
            reduce_bins!(
                data.counts_dev, data.overflow_dev, data.visible_counts_dev, data.dense_edge_counts_dev,
                data.tile_counts_dev, data.tile_faces_dev, data.tile_unwrapped_i_dev,
                face_tokens, data.virtual_node_mask_dev, data.pavement_node_mask_dev,
                data.node_transparency_dev, sky_counts, params, Val(use_top_hit_kernel);
                ndrange=n_pixels,
            )
        elseif use_top_hit_kernel
            project_kernel = _rastergpu_project_tile_bins_top_hit_kernel!(data.backend, data.workgroupsize)
            project_kernel(
                data.node_counts_dev,
                data.visible_counts_dev,
                data.tile_counts_dev,
                data.tile_faces_dev,
                data.tile_unwrapped_i_dev,
                data.tile_unwrapped_j_dev,
                data.vertex_x_dev,
                data.vertex_y_dev,
                data.vertex_z_dev,
                data.face_i_dev,
                data.face_j_dev,
                data.face_k_dev,
                data.face2node_index_dev,
                sky_counts,
                params;
                ndrange=n_tiles * data.tile_size * data.tile_size,
            )
        else
            facets = data.opaque === nothing ? nothing : data.opaque.facets
            # Raw tokens are only needed after visibility for scattering and lamps.
            keep_sides = accumulate_dense_edges || !isempty(data.prepared.emitter_nodes)
            duplicates = data.opaque !== nothing && keep_sides ? data.opaque.duplicates : nothing
            duplicates === nothing || fill!(duplicates, Int32(0))
            if facets !== nothing && sky_area !== nothing && options.area_ratio
                sky_ratios = _rastergpu_ground_sky_ratios!(data.backend, data.workgroupsize)
                sky_ratios(data.projected_mesh_area_dev, data.projected_pixels_area_dev,
                    facets, n_nodes; ndrange=length(facets))
            end
            project_kernel = _rastergpu_project_tile_bins_kernel!(data.backend, data.workgroupsize)
            project_kernel(
                data.counts_dev,
                data.nodes_dev,
                data.heights_dev,
                data.overflow_dev,
                data.node_counts_dev,
                data.tile_counts_dev,
                data.tile_faces_dev,
                data.tile_unwrapped_i_dev,
                data.tile_unwrapped_j_dev,
                data.vertex_x_dev,
                data.vertex_y_dev,
                data.vertex_z_dev,
                data.face_i_dev,
                data.face_j_dev,
                data.face_k_dev,
                data.face2node_index_dev,
                params,
                facets;
                ndrange=n_tiles * data.tile_size * data.tile_size,
            )
            KernelAbstractions.synchronize(data.backend)
            _rastergpu_throw_on_tile_overflow!(data)
            # Sorting only reads hit counts and requires a complete stack.
            _rastergpu_throw_on_overflow!(data)

            reduce_kernel = _rastergpu_sort_and_reduce_kernel!(data.backend, data.workgroupsize)
            reduce_kernel(
                data.counts_dev,
                data.nodes_dev,
                data.heights_dev,
                data.visible_counts_dev,
                data.virtual_node_mask_dev,
                data.node_transparency_dev,
                data.max_hits_per_pixel,
                n_nodes,
                data.prepared.upper_hit,
                facets,
                duplicates,
                world_direction,
                sky_counts,
                face_tokens;
                ndrange=n_pixels,
            )
        end
        scale! = _rastergpu_scale_coverage_kernel!(data.backend, data.workgroupsize)
        scale!(data.sector_area_dev, data.visible_counts_dev, sky_counts, sky_area,
            data.projected_mesh_area_dev, data.projected_pixels_area_dev, data.virtual_node_mask_dev,
            data.node_transparency_dev, data.opaque === nothing ? nothing : data.opaque.facets,
            Float32(plotbox.pixel_area), options.area_ratio; ndrange=length(data.visible_counts_dev))
        KernelAbstractions.synchronize(data.backend)
        if direct || use_top_hit_kernel
            if capacity < data.tile_face_capacity
                # One replay suffices. The exact maximum for this direction is
                # known, and no energy or scattering edges have been accumulated.
                if _rastergpu_expand_bins!(data, n_tiles, capacity)
                    return _rastergpu_project_direction!(data, source_direction, options;
                        accumulate_dense_edges, sky_area, remaining_sectors)
                end
            else
                _rastergpu_throw_on_tile_overflow!(data)
            end
            use_top_hit_kernel || _rastergpu_throw_on_overflow!(data)
        end
    else
        sky_area === nothing || fill!(sky_area, 0.0f0)
        KernelAbstractions.synchronize(data.backend)
    end
    if save_zenith
        device = sky_counts === nothing ? data.visible_counts_dev : sky_counts
        hits = _rastergpu_host_values!(data.node_counts_host, device)
        data.prepared.zenith[] = hits .* Float64(plotbox.pixel_area)
    end
    return data
end

# Projection already reduced the pixels to one value per node. Only these
# totals are needed for the Float64 budget. KA.CPU can read them in place.
@inline _rastergpu_host_values!(host, device) = copyto!(host, device)
@inline _rastergpu_host_values!(host, device::Vector) = device

# Both rasters integrate the same per-node projected areas. In the finite
# GPU projection the canvas has its own area scale. Apply it exactly once,
# before weighting by PAR, and keep the original world-space sky direction.
@inline function _accumulate_sky_sector!(
    projected, par, nir, directional, sector, par_flux, nir_flux, area, scale=1.0,
)
    iszero(par_flux) && iszero(nir_flux) && return nothing
    _accumulate_direction!(directional, sector, par_flux, area, scale)
    @inbounds for idx in eachindex(projected)
        pa = Float64(area[idx]) * scale
        pa <= 0.0 && continue
        projected[idx] += pa
        iszero(par_flux) || (par[idx] += par_flux * pa)
        iszero(nir_flux) || (nir[idx] += nir_flux * pa)
    end
    return nothing
end

function _compute_first_order_rastergpu(
    data::RasterGPUSceneData,
    turtle::TurtleGrid,
    fluxes::DirectionalFluxes,
    options::LightOptions;
    directional=nothing,
    scattering_counts=nothing,
    sky_sum=nothing,
    emitter_band_par::Union{Nothing,AbstractString}="PAR",
    emitter_band_nir::Union{Nothing,AbstractString}="NIR",
)
    prepared = data.prepared
    geometry = prepared.geometry
    has_emitters = !isempty(prepared.emitter_nodes)
    emitter_info = data.emitter_info

    projected_area_per_node = zeros(Float64, length(geometry.node_ids))
    incident_power_par = zeros(Float64, length(geometry.node_ids))
    incident_power_nir = zeros(Float64, length(geometry.node_ids))
    emitter_escaped_power_par = zeros(Float64, length(geometry.node_ids))
    emitter_escaped_power_nir = zeros(Float64, length(geometry.node_ids))
    hits_per_node = zeros(Int, length(geometry.node_ids))
    sector_fraction = has_emitters ? _lambertian_sector_fractions(turtle) : Float64[]
    received_fraction = Dict{Tuple{Int,Int},Float64}()
    observed_fraction = Dict{Tuple{Int,Int},Float64}()
    escaped_fraction_per_node = Dict{Int,Float64}()

    sky_buffer = sky_sum === nothing ? nothing : _rastergpu_sky_buffer(data)
    for (k, sector) in enumerate(turtle.sectors)
        weight = scattering_counts === nothing ? 0.0 : _scattering_direction_weight(sector)
        _rastergpu_project_direction!(data, sector.direction, options;
            remaining_sectors=Iterators.drop(turtle.sectors, k),
            accumulate_dense_edges=weight > 0.0,
            sky_area=sector.source === :sky ? sky_buffer : nothing)
        counts = _rastergpu_host_values!(data.node_counts_host, data.node_counts_dev)
        @inbounds for idx in eachindex(hits_per_node)
            hits_per_node[idx] += counts[idx]
        end
        if weight > 0.0
            _accumulate_rastergpu_scattering!(scattering_counts, data, counts, weight)
        end
        if has_emitters && sector_fraction[k] > 0.0
            _rastergpu_emitter_sector!(data, received_fraction, observed_fraction,
                escaped_fraction_per_node, sector_fraction[k], emitter_info)
        end
        par_flux = fluxes.par[k]
        nir_flux = options.nir_interception ? fluxes.nir[k] : 0.0
        if !iszero(par_flux) || !iszero(nir_flux)
            area = _rastergpu_host_values!(data.sector_area_host, data.sector_area_dev)
            _accumulate_sky_sector!(projected_area_per_node, incident_power_par, incident_power_nir,
                directional, sector, par_flux, nir_flux, area, data.projection_area_scale)
        end
        if sky_sum !== nothing && sector.source === :sky
            _rastergpu_accumulate_sky!(sky_sum, data, sky_buffer, sector)
        end
    end

    if has_emitters
        transfer = _finish_emitter_transfer(
            received_fraction,
            observed_fraction,
            escaped_fraction_per_node,
            prepared.emitter_nodes,
            sector_fraction,
        )
        _accumulate_emitter_band_power!(
            incident_power_par,
            emitter_escaped_power_par,
            transfer,
            _emitter_band_power_by_index(prepared, emitter_band_par),
            geometry,
        )
        _accumulate_emitter_band_power!(
            incident_power_nir,
            emitter_escaped_power_nir,
            transfer,
            _emitter_band_power_by_index(
                prepared,
                options.nir_interception ? emitter_band_nir : nothing,
            ),
            geometry,
        )
    end

    return _first_order_result_from_dense(
        geometry.node_ids,
        projected_area_per_node,
        incident_power_par,
        incident_power_nir,
        hits_per_node,
        emitter_escaped_power=SpectralNodeValues(
            _emitter_source_node_map(prepared, emitter_escaped_power_par),
            _emitter_source_node_map(prepared, emitter_escaped_power_nir),
        ),
    )
end

function compute_first_order(
    data::RasterGPUSceneData,
    turtle::TurtleGrid,
    fluxes::DirectionalFluxes,
    options::LightOptions;
    emitter_band_par::Union{Nothing,AbstractString}="PAR",
    emitter_band_nir::Union{Nothing,AbstractString}="NIR",
)
    return _compute_first_order_rastergpu(
        data,
        turtle,
        fluxes,
        options;
        emitter_band_par=emitter_band_par,
        emitter_band_nir=emitter_band_nir,
    )
end

function _interception_output_keys_for_node_ids(scene::PlantGeom.SceneGeometry, node_ids)
    keys_by_node = Dict{Int,Tuple{Int,Int}}()

    pavement_ids = sort(Int[nid for nid in node_ids if _scene_group(scene, nid, "") == "pavement"])
    for (i, nid) in enumerate(pavement_ids)
        keys_by_node[nid] = (-1, i + 1)
    end

    for nid in node_ids
        haskey(keys_by_node, nid) && continue
        object_id = _scene_object_id(scene, nid, 1)
        source_topology_id = _scene_source_topology_id(scene, nid, nid + 1)
        keys_by_node[nid] = (object_id, source_topology_id)
    end
    keys_by_node
end

function _interception_output_keys(scene::PlantGeom.SceneGeometry, models::LightModels, options::LightOptions)
    geometry = _scene_geometry_for_interception(scene, models, options)
    _interception_output_keys_for_node_ids(scene, geometry.node_ids)
end

"""
    compute_first_order(scene, models, turtle, fluxes, options; backend=:raster_cpu)::FirstOrderResult

Compute first-order interception by rasterizing each direction, then integrating projected area,
incident power, and hit counts per geometry node.

`backend` accepts :raster_cpu, :raster_gpu, :auto, :ka_cpu, or an
`InterceptionBackend` instance.
"""
function compute_first_order(
    scene::PlantGeom.SceneGeometry,
    models::LightModels,
    turtle::TurtleGrid,
    fluxes::DirectionalFluxes,
    options::LightOptions;
    backend=:raster_cpu,
    emitter_band_par::Union{Nothing,AbstractString}="PAR",
    emitter_band_nir::Union{Nothing,AbstractString}="NIR",
)
    resolved = _resolve_interception_backend(backend, scene, options)
    if emitter_band_par == "PAR" && emitter_band_nir == "NIR"
        # Preserve the positional extension contract for external interception
        # backends which predate band-remapping support.
        return compute_first_order(scene, models, turtle, fluxes, options, resolved)
    end
    return compute_first_order(
        scene,
        models,
        turtle,
        fluxes,
        options,
        resolved;
        emitter_band_par=emitter_band_par,
        emitter_band_nir=emitter_band_nir,
    )
end

const _AUTO_GPU_MAX_HITS = 64
const _AUTO_GPU_TILE_CAPACITY = 128

# Include scene preparation in the crossover. In the finite Rubi sweep,
# 41k faces still favored the CPU and 60k favored Metal on an M3 Max.
function _auto_gpu_candidate(nfaces, options)
    options.scattering && return false
    options.cache_pixel_table && return false
    options.debug_drop_leading_hit === nothing || return false
    return nfaces >= (options.toricity ? 100_000 : 60_000)
end

# Finite grids need an independently measured crossover on each device family.
_auto_finite_device(::Any) = false

function _auto_finite_fits(points, nfaces, pitch, budget)
    (isempty(points) || !(isfinite(pitch) && pitch > 0) || budget === nothing) && return false
    # Estimate a nominal grid before directions are known. The diagonal bounds
    # physical spans only. Low suns reduce the vertical pitch by abs(dz), so
    # each direction still needs its own capacity checks.
    lo = hi = StaticArrays.SVector{3,Float64}(first(points))
    for point in points
        p = StaticArrays.SVector{3,Float64}(point)
        lo = min.(lo, p)
        hi = max.(hi, p)
    end
    span = norm(hi - lo) / pitch
    isfinite(span) && span + 3 <= 1024 || return false
    pixels = (ceil(Int, span) + 3)^2
    # Avoid sparse canvases, and very coarse grids likely to overflow a bin.
    pixels <= 5 * nfaces && nfaces <= 16 * pixels || return false
    # Allow two sets of full stacks and tile bins during canvas growth.
    # The regular allocation checks still enforce the actual buffer limits.
    # Each one-pixel tile can store three Int32 arrays of face candidates
    # and two 32-bit values per hit. Reserve room for counts and metadata.
    per_pixel = 12 * _AUTO_GPU_TILE_CAPACITY + 8 * _AUTO_GPU_MAX_HITS + 64
    estimate = 2 * (per_pixel * pixels + 64 * length(points) + 128 * nfaces)
    return estimate <= budget
end

function _resolve_interception_backend(backend, scene, options)
    backend === :auto || return _resolve_interception_backend(backend)
    nfaces = length(scene.face2node)
    _auto_gpu_candidate(nfaces, options) || return RasterCPUBackend()
    device = _available_raster_device()
    device === nothing && return RasterCPUBackend()
    if !options.toricity
        _auto_finite_device(device) || return RasterCPUBackend()
        budget = _rastergpu_total_allocation_budget(_rastergpu_backend_memory_info(device))
        points = GeometryBasics.coordinates(scene.merged_mesh)
        _auto_finite_fits(points, nfaces, options.pixel_size, budget) || return RasterCPUBackend()
    end
    return RasterGPUBackend(; backend=device, max_hits_per_pixel=_AUTO_GPU_MAX_HITS,
        tile_face_capacity=_AUTO_GPU_TILE_CAPACITY)
end

function _resolve_interception_backend(backend::InterceptionBackend)
    return backend
end

function _resolve_interception_backend(backend::Symbol)
    backend == :raster_cpu && return RasterCPUBackend()
    backend == :raster_gpu && return RasterGPUBackend()
    backend == :ka_cpu && return RasterGPUBackend(backend=KernelAbstractions.CPU())
    error("Unsupported interception backend symbol: $backend (supported: :raster_cpu, :raster_gpu, :ka_cpu, :auto)")
end

function _resolve_interception_backend(backend)
    error(
        "Unsupported interception backend selector type: $(typeof(backend)). " *
        "Use :raster_cpu, :raster_gpu, :ka_cpu, :auto, RasterCPUBackend(), or RasterGPUBackend().",
    )
end

function compute_first_order(
    scene::PlantGeom.SceneGeometry,
    models::LightModels,
    turtle::TurtleGrid,
    fluxes::DirectionalFluxes,
    options::LightOptions,
    ::RasterCPUBackend,
    ;
    emitter_band_par::Union{Nothing,AbstractString}="PAR",
    emitter_band_nir::Union{Nothing,AbstractString}="NIR",
)
    prepared = _prepare_interception_data(scene, models, options)
    return _compute_first_order(
        prepared,
        turtle,
        fluxes,
        options;
        emitter_band_par=emitter_band_par,
        emitter_band_nir=emitter_band_nir,
    )
end

function compute_first_order(
    scene::PlantGeom.SceneGeometry,
    models::LightModels,
    turtle::TurtleGrid,
    fluxes::DirectionalFluxes,
    options::LightOptions,
    backend::RasterGPUBackend,
    ;
    emitter_band_par::Union{Nothing,AbstractString}="PAR",
    emitter_band_nir::Union{Nothing,AbstractString}="NIR",
)
    prepared = _prepare_interception_data(scene, models, options)
    data = _rastergpu_scene_data(prepared, backend.config; needs_edges=false)
    return _compute_first_order_rastergpu(
        data,
        turtle,
        fluxes,
        options;
        emitter_band_par=emitter_band_par,
        emitter_band_nir=emitter_band_nir,
    )
end

function _compute_first_order(
    prepared::PreparedInterceptionData,
    turtle::TurtleGrid,
    fluxes::DirectionalFluxes,
    options::LightOptions,
    ;
    directional=nothing,
    sky_sum=nothing,
    emitter_band_par::Union{Nothing,AbstractString}="PAR",
    emitter_band_nir::Union{Nothing,AbstractString}="NIR",
)
    geometry = prepared.geometry
    opaque_ground = _prepared_opaque_ground_context(prepared)
    sky_scratch = sky_sum === nothing ? nothing : _sky_area_scratch(prepared, opaque_ground)

    projected_area_per_node = zeros(Float64, length(geometry.node_ids))
    incident_power_par = zeros(Float64, length(geometry.node_ids))
    incident_power_nir = zeros(Float64, length(geometry.node_ids))
    emitter_escaped_power_par = zeros(Float64, length(geometry.node_ids))
    emitter_escaped_power_nir = zeros(Float64, length(geometry.node_ids))
    hits_per_node = zeros(Int, length(geometry.node_ids))

    # Project independent directions in parallel only on substantial meshes.
    workers = min(12, cld(length(geometry.faces), 100_000))
    fronts = _cpu_fast_sectors(prepared, turtle, options, workers)
    hit_workspace = fronts === nothing ? _raster_hit_workspace(prepared, options, opaque_ground) : nothing
    for (k, sector) in enumerate(turtle.sectors)
        if fronts === nothing
            projection = _prepared_direction_projection(prepared, sector.direction, options, hit_workspace)
            visible_area = _first_order_visible_area(prepared, projection,
                sector.direction, options, opaque_ground)
            if sky_sum !== nothing
                _accumulate_projected_sky!(sky_sum, sector, visible_area, projection,
                    prepared, options, sky_scratch)
            end
            _accumulate_projection_hits!(hits_per_node, projection, geometry)
        else
            visible_area = fronts[k].visible
            if _needs_zenith(prepared, sector.direction)
                prepared.zenith[] = something(fronts[k].uncorrected, visible_area)
            end
            hits_per_node .+= fronts[k].hits
            sky_sum === nothing || _accumulate_projected_sky!(sky_sum, sector, visible_area,
                nothing, prepared, options, nothing)
        end

        par_flux = fluxes.par[k]
        nir_flux = options.nir_interception ? fluxes.nir[k] : 0.0
        _accumulate_sky_sector!(projected_area_per_node, incident_power_par, incident_power_nir,
            directional, sector, par_flux, nir_flux, visible_area)
    end

    if !isempty(prepared.emitter_nodes)
        transfer = _emitter_transfer_weights(
            geometry.vertices,
            geometry.faces,
            geometry.face2node,
            turtle,
            options,
            geometry.plotbox,
            prepared.emitter_nodes,
            prepared.emitter_node_mask,
            prepared.virtual_nodes,
            prepared.virtual_node_mask,
            geometry.node_ids,
            prepared.cache_ctx,
            projection_workspace=geometry.projection_workspace,
            prepared=prepared, opaque_ground=opaque_ground,
        )
        _accumulate_emitter_band_power!(
            incident_power_par,
            emitter_escaped_power_par,
            transfer,
            _emitter_band_power_by_index(prepared, emitter_band_par),
            geometry,
        )
        _accumulate_emitter_band_power!(
            incident_power_nir,
            emitter_escaped_power_nir,
            transfer,
            _emitter_band_power_by_index(
                prepared,
                options.nir_interception ? emitter_band_nir : nothing,
            ),
            geometry,
        )
    end

    return _first_order_result_from_dense(
        geometry.node_ids,
        projected_area_per_node,
        incident_power_par,
        incident_power_nir,
        hits_per_node,
        emitter_escaped_power=SpectralNodeValues(
            _emitter_source_node_map(prepared, emitter_escaped_power_par),
            _emitter_source_node_map(prepared, emitter_escaped_power_nir),
        ),
    )
end

function compute_first_order(
    scene::PlantGeom.SceneGeometry,
    models::LightModels,
    turtle::TurtleGrid,
    fluxes::DirectionalFluxes,
    options::LightOptions,
    backend::InterceptionBackend,
    ;
    emitter_band_par::Union{Nothing,AbstractString}="PAR",
    emitter_band_nir::Union{Nothing,AbstractString}="NIR",
)
    error("Unsupported interception backend type: $(typeof(backend))")
end
