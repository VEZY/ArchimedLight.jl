# Independent of the ArchimedLight projection and hit tables. Coordinates are
# in metres relative to the lower left corner of one horizontal plot tile.
using StaticArrays: SVector
using LinearAlgebra: cross, dot, norm

const Vec = SVector{3,Float64}
const RAY_EPS = 1e-9 # exclude the emitting surface at the origin

struct Triangle
    p::Vec
    e::Vec
    f::Vec
    organ::Int
end

struct Organ
    soil::Bool
    triangles::Vector{Triangle}
    area_cdf::Vector{Float64}
end

struct BVHNode
    lo::Vec
    hi::Vec
    left::Int
    right::Int
    faces::UnitRange{Int}
end

struct Geometry
    width::Float64
    depth::Float64
    opaque::Bool
    organs::Vector{Organ}
    area_cdf::Vector{Float64}
    tile::Vector{Triangle}
    tree::Vector{BVHNode}
end

# Emission samples original faces only. Intersections also need every copy
# whose bounding box touches this tile, including faces across a seam.
function _shifts(a, b, c, period)
    lo = ceil(-max(a, b, c) / period)
    hi = floor(1 - min(a, b, c) / period)
    typemin(Int32) <= lo <= hi <= typemax(Int32) ||
        throw(ArgumentError("invalid periodic extent"))
    return Int(lo):Int(hi)
end

function _copies!(tile, t, width, depth)
    p, q, r = t.p, t.p + t.e, t.p + t.f
    xs = _shifts(p[1], q[1], r[1], width)
    ys = _shifts(p[2], q[2], r[2], depth)
    length(xs) * Float64(length(ys)) <= 1_000_000 ||
        throw(ArgumentError("one triangle spans more than a million tile copies"))
    for i in xs, j in ys
        push!(tile, Triangle(p + Vec(i * width, j * depth, 0), t.e, t.f, t.organ))
    end
end

# Split at the median triangle centroid along the longest box axis. Leaves
# refer directly to consecutive entries in the reordered intersection mesh.
function _build!(tree, tile, faces)::Int
    lo, hi = Vec(Inf, Inf, Inf), Vec(-Inf, -Inf, -Inf)
    @inbounds for i in faces
        t = tile[i]
        p, q, r = t.p, t.p + t.e, t.p + t.f
        lo = min.(lo, p, q, r)
        hi = max.(hi, p, q, r)
    end
    push!(tree, BVHNode(lo, hi, 0, 0, faces))
    id = length(tree)
    if length(faces) > 6
        axis = argmax(hi - lo)
        mid = length(faces) ÷ 2
        # Both halves must be spatially partitioned. partialsort! only
        # guarantees the value at the requested index.
        sort!(view(tile, faces); alg=QuickSort,
            by=t -> 3 * t.p[axis] + t.e[axis] + t.f[axis])
        split = first(faces) + mid
        left = _build!(tree, tile, first(faces):split-1)
        right = _build!(tree, tile, split:last(faces))
        tree[id] = BVHNode(lo, hi, left, right, faces)
    end
    return id
end

_same_area(a, b) = abs(a - b) <= 1e-10 + 1e-5 * max(a, b)

function Geometry(vertices, faces, face2node, width::Real, depth::Real, areas, soil; opaque=false)
    width, depth = Float64(width), Float64(depth)
    width > 0 && depth > 0 && isfinite(width * depth) ||
        throw(ArgumentError("invalid tile dimensions"))
    !isempty(faces) && length(faces) == length(face2node) &&
        !isempty(areas) && length(areas) == length(soil) ||
        throw(ArgumentError("invalid face or organ counts"))
    all(a -> isfinite(a) && a >= 0, areas) || throw(ArgumentError("invalid organ area"))
    all(s -> s in (0, 1), soil) || throw(ArgumentError("invalid soil flag"))
    organs = [Organ(Bool(s), Triangle[], Float64[]) for s in soil]
    tile = Triangle[]
    sizehint!(tile, length(faces))
    ground_z, top_soil, bottom_plant = Inf, -Inf, Inf
    for (face, index) in zip(faces, face2node)
        id = Int(index)
        1 <= id <= length(organs) || throw(ArgumentError("invalid face index"))
        length(face) == 3 && all(i -> 1 <= Int(i) <= length(vertices), face) ||
            throw(ArgumentError("invalid triangle indices"))
        p, q, r = ntuple(i -> Vec(vertices[Int(face[i])]), 3)
        o = organs[id]
        if o.soil
            top_soil = max(top_soil, p[3], q[3], r[3])
        else
            bottom_plant = min(bottom_plant, p[3], q[3], r[3])
        end
        t = Triangle(p, q - p, r - p, id)
        a = norm(cross(t.e, t.f)) / 2
        isfinite(a) || throw(ArgumentError("invalid triangle"))
        iszero(a) && continue
        if o.soil
            isinf(ground_z) && (ground_z = p[3])
            for z in (p[3], q[3], r[3])
                abs(z - ground_z) <= 1e-7 ||
                    throw(ArgumentError("expected flat horizontal pavement"))
            end
        end
        push!(o.area_cdf, a + (isempty(o.area_cdf) ? 0.0 : last(o.area_cdf)))
        push!(o.triangles, t)
        _copies!(tile, t, width, depth)
    end
    !opaque || bottom_plant > top_soil ||
        throw(ArgumentError("opaque pavement must be strictly below every plant vertex"))

    ground = emitting = 0.0
    area_cdf = Float64[]
    for (o, expected) in zip(organs, areas)
        a = isempty(o.area_cdf) ? 0.0 : last(o.area_cdf)
        isfinite(a) && _same_area(a, expected) ||
            throw(ArgumentError("organ area differs from mesh"))
        o.soil && (ground += a)
        # One emitting face for opaque soil, two for leaves and translucent soil.
        emitting += opaque && o.soil ? 0.5 * a : a
        push!(area_cdf, emitting)
    end
    isfinite(emitting) && ground > 0 && _same_area(ground, width * depth) ||
        throw(ArgumentError("requires a fully paved horizontal plot"))
    tree = BVHNode[]
    _build!(tree, tile, 1:length(tile))
    return Geometry(width, depth, opaque, organs, area_cdf, tile, tree)
end

# Slab test clipped to this tile and the nearest known intersection.
@inline function _entry(box::BVHNode, p::Vec, invd::Vec, limit)
    start = 0.0
    @inbounds for i in 1:3
        if isinf(invd[i])
            box.lo[i] <= p[i] <= box.hi[i] || return Inf
        else
            a = (box.lo[i] - p[i]) * invd[i]
            b = (box.hi[i] - p[i]) * invd[i]
            start = max(start, min(a, b))
            limit = min(limit, max(a, b))
            start <= limit || return Inf
        end
    end
    return start
end

function _nearest(g::Geometry, id::Int, p::Vec, d::Vec, invd::Vec, limit::Float64,
                  hit::Int)::Tuple{Float64,Int}
    @inbounds node = g.tree[id]
    if node.left != 0
        # The nearer child can reduce the distance limit for the farther one.
        a, b = node.left, node.right
        @inbounds ta = _entry(g.tree[a], p, invd, limit)
        @inbounds tb = _entry(g.tree[b], p, invd, limit)
        if tb < ta
            a, b, ta, tb = b, a, tb, ta
        end
        if ta < limit
            limit, hit = _nearest(g, a, p, d, invd, limit, hit)
        end
        if tb < limit
            limit, hit = _nearest(g, b, p, d, invd, limit, hit)
        end
        return limit, hit
    end
    # Two-sided Möller–Trumbore test. Both windings can intercept light.
    @inbounds for i in node.faces
        t = g.tile[i]
        h = cross(d, t.f)
        det = dot(t.e, h)
        iszero(det) && continue
        delta = p - t.p
        u = dot(delta, h) / det
        0 <= u <= 1 || continue
        k = cross(delta, t.e)
        v = dot(d, k) / det
        v >= 0 && u + v <= 1 || continue
        distance = dot(t.f, k) / det
        if RAY_EPS < distance < limit
            limit, hit = distance, t.organ
        end
    end
    return limit, hit
end

@inline _boundary(x, step, invstep, side) =
    isinf(invstep) ? Inf : ((step < 0 ? 0.0 : side) - x) * invstep

"""Return the first organ index in the periodic canopy, or zero for escape."""
function ray(g::Geometry, p::Vec, d::Vec)
    p = Vec(p[1] - floor(p[1] / g.width) * g.width,
            p[2] - floor(p[2] / g.depth) * g.depth, p[3])
    invd = inv.(d)
    root = g.tree[1]
    for _ in 1:10_000_000
        d[3] < 0 && p[3] < root.lo[3] - RAY_EPS && return 0
        d[3] > 0 && p[3] > root.hi[3] + RAY_EPS && return 0
        tx = _boundary(p[1], d[1], invd[1], g.width)
        ty = _boundary(p[2], d[2], invd[2], g.depth)
        step = min(tx, ty)
        _, hit = _nearest(g, 1, p, d, invd, step + RAY_EPS, 0)
        (hit != 0 || isinf(step)) && return hit
        # Cross both seams on a corner hit.
        q = p + step * d
        p = Vec(tx <= ty ? (d[1] < 0 ? g.width : 0.0) : q[1],
                ty <= tx ? (d[2] < 0 ? g.depth : 0.0) : q[2], q[3])
    end
    error("grazing ray exceeded the periodic traversal bound")
end
