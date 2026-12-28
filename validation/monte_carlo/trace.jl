module PeriodicTracer

using LinearAlgebra: cross, dot, norm, normalize
using Random: Xoshiro
using StaticArrays: SVector

include("geometry.jl")

struct Scene
    geom::Geometry
    initial::Vector{Float64}
    sky::Vector{Vec}
    flux::Vector{Float64}
end

function cumulative(weights)
    all(x -> isfinite(x) && x >= 0, weights) || throw(ArgumentError("invalid weight"))
    cdf = cumsum(Float64.(weights))
    !isempty(cdf) && 0 < last(cdf) < Inf || throw(ArgumentError("invalid sum of weights"))
    return cdf
end

function scene(geom, energy, directions, flux)
    length(energy) == length(geom.organs) || throw(ArgumentError("energy size"))
    length(directions) == length(flux) || throw(ArgumentError("sky size"))
    for (q, organ) in zip(energy, geom.organs)
        q > 0 && isempty(organ.triangles) && throw(ArgumentError("energy on zero-area organ"))
    end
    sky = Vec[]
    for d in directions
        v = Vec(d)
        v[3] > 0 && abs(norm(v) - 1) < 1e-5 || throw(ArgumentError("invalid sky direction"))
        push!(sky, normalize(v))
    end
    return Scene(geom, cumulative(energy), sky, cumulative(flux))
end

# Open interval, including for points on the two sides of a periodic seam.
@inline uniform(rng) = (Float64(rand(rng, UInt64) >> 12) + 0.5) * 0x1p-52
@inline function draw(rng, cdf)
    x = min(uniform(rng) * last(cdf), prevfloat(last(cdf)))
    return searchsortedlast(cdf, x) + 1
end

# A uniform sphere direction plus a unit normal, normalized, has a cosine
# density on the normal's hemisphere. Translucent organs use either face.
@inline function lambert(rng, normal, one_sided=false)
    z = 2 * uniform(rng) - 1
    s, c = sincos(2π * uniform(rng))
    r = sqrt(1 - z*z)
    n = (one_sided || rand(rng, Bool)) ? normal : -normal
    return normalize(Vec(r*c, r*s, z) + n)
end
const UP = Vec(0, 0, 1)

function scatter(g, rng, j)
    organ = g.organs[j]
    t = organ.triangles[draw(rng, organ.area_cdf)]
    a, b = sqrt(uniform(rng)), uniform(rng)
    p = t.p + t.e * (a * (1-b)) + t.f * (a*b)
    ground = g.opaque && organ.soil
    normal = ground ? UP : normalize(cross(t.e, t.f))
    return ray(g, p, lambert(rng, normal, ground))
end

function first_hit(scene, rng)
    g = scene.geom
    p = Vec(uniform(rng)*g.width, uniform(rng)*g.depth, g.tree[1].hi[3] + 1)
    j = ray(g, p, -scene.sky[draw(rng, scene.flux)])
    j > 0 || error("primary ray missed the pavement")
    return j
end

# Track both bands on the same path. The omitted NIR tail per unit primary
# energy is bounded by 0.9^220 / (1 - 0.9).
function follow(g, rng, j)
    nir = par = 1.0
    totals = zero(SVector{5,Float64})
    for order in 0:219
        soil = g.organs[j].soil
        totals += SVector(nir, soil * nir, par, soil * par, (order == 1) * nir)
        nir *= g.opaque && soil ? 0.30 : 0.90
        par *= g.opaque && soil ? 0.10 : 0.15
        j = scatter(g, rng, j)
        j == 0 && break
    end
    return totals
end

function batch(scene, index, n, seed)
    # Changing the raster weights must leave the entire sky experiment unchanged.
    shared = Xoshiro(seed)
    sky = Xoshiro(seed ⊻ (UInt64(1) << 63))
    control = Xoshiro(seed ⊻ (UInt64(1) << 62))
    g = scene.geom
    a = b = zero(SVector{5,Float64})
    escape = vegetation = square = 0
    for _ in 1:n
        a += follow(g, shared, draw(shared, scene.initial))
        hit = first_hit(scene, sky)
        vegetation += !g.organs[hit].soil
        b += follow(g, sky, hit)
        # Uniform radiance and two parallel unit squares one metre apart.
        escape += scatter(g, control, draw(control, g.area_cdf)) == 0
        d = lambert(control, UP)
        square += d[3] < 0 && abs(uniform(control)-0.5-d[1]/d[3]) < 0.5 &&
                              abs(uniform(control)-0.5-d[2]/d[3]) < 0.5
    end
    return (; batch=index, n, nir_total=a[1]/n, nir_soil=a[2]/n,
        par_total=a[3]/n, par_soil=a[4]/n, nir_first_bounce=a[5]/n,
        escape_uniform=escape/n, first_veg=vegetation/n, square_W=60 * square/n,
        sky_nir_total=b[1]/n, sky_nir_soil=b[2]/n, sky_par_total=b[3]/n, sky_par_soil=b[4]/n)
end

function trace(scene; seed=143021, batches=200, paths=25_000, threaded=true)
    batches > 0 && paths > 0 || throw(ArgumentError("expected positive sample counts"))
    # One seed and one result slot per batch, independent of thread scheduling.
    sample(i) = batch(scene, i-1, paths, UInt64(seed) + UInt64(73479)*(i-1))
    threaded || return map(sample, 1:batches)
    rows = Vector{NamedTuple}(undef, batches)
    Threads.@threads :dynamic for i in eachindex(rows)
        rows[i] = sample(i)
    end
    return rows
end

end
