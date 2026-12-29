module MonteCarloValidation

using CSV
using SHA
using TOML
import PlantGeom
include("analytic.jl")
include("experiment.jl")
include("trace.jl")
include("report.jl")
const E = ScatteringExperiment
const T = PeriodicTracer
include("resolution.jl")

const ALL_SCENES = (E.SCENES..., map(n -> n * "-opaque", E.SCENES[1:3])...)

function metadata(out, scenes, repeats)
    repo = realpath(pkgdir(E.AL))
    files = [joinpath(@__DIR__, name) for name in readdir(@__DIR__) if
        endswith(name, ".jl") || name == "meteo.csv"]
    push!(files, joinpath(repo, "Project.toml"), joinpath(repo, "test", "synthetic_scene_support.jl"))
    append!(files, [joinpath(path, name) for (path, _, names) in walkdir(joinpath(repo, "src"))
        for name in names if endswith(name, ".jl")])
    hashes = Dict(relpath(realpath(f), repo) => bytes2hex(sha256(read(f))) for f in files)
    open(joinpath(out, "settings.toml"), "w") do io
        TOML.print(io, Dict(
            "archimedlight" => string(pkgversion(E.AL)), "julia" => string(VERSION),
            "plantgeom" => string(pkgversion(PlantGeom)),
            "area_ratio" => E.AL.LightOptions().area_ratio, "pixel_m" => E.PIXEL,
            "julia_threads" => Threads.nthreads(), "tracer_threads" => Threads.nthreads(),
            "cpu" => Sys.CPU_NAME,
            "cache_bytes" => E.CACHE_BYTES, "repeats" => repeats,
            "scenes" => collect(scenes), "rng" => "Xoshiro",
            "artifact" => string(E.artifact_hash("archimedlight-benchmark-scenes", joinpath(repo, "Artifacts.toml"))),
            "sha256" => hashes); sorted=true)
    end
end

function tracer_scene(case, source)
    g = source.geom
    b = g.plotbox
    allunique(g.node_ids) || throw(ArgumentError("duplicate node IDs"))
    vertices = [T.Vec(v[1] - b.origin_x, v[2] - b.origin_y, v[3]) for v in g.vertices]
    areas = [E.AL._scene_area(case.scene, id) for id in g.node_ids]
    geom = T.Geometry(vertices, g.faces, g.face2node_index, b.xdim, b.ydim, areas,
        g.pavement_node_mask; opaque=case.opaque)
    return T.scene(geom, source.q, [s.direction for s in source.sectors], source.power)
end

function reference(out, scenes)
    rows = NamedTuple[]
    for name in scenes
        case = E.load_case(name)
        source = E.primary(case)
        push!(rows, source.stats)
        i = findfirst(==(chopsuffix(name, "-opaque")), E.SCENES)
        seed = 143021 + 10000 * (i - 1) + (case.opaque ? 100000 : 0)
        @info "Tracing independent paths" name seed
        batches = T.trace(tracer_scene(case, source); seed)
        CSV.write(joinpath(out, "mc-$name.csv"), batches)
        for pixel in (0.02, 0.01), area_ratio in (false, true)
            pixel == source.stats.pixel && area_ratio == source.stats.area_ratio && continue
            push!(rows, E.primary(case; area_ratio, pixel).stats)
        end
        CSV.write(joinpath(out, "primary.csv"), rows)
    end
end

"""
    evaluate(out; full=false)

Run the analytic checks, trace independently seeded paths, and measure
ArchimedLight in a new output directory. The default runs the small plant.
Use full=true for the complete multi-scene validation on a workstation.
"""
function evaluate(out; full=false)
    ispath(out) && throw(ArgumentError("choose a new output directory"))
    mkpath(out)
    scenes = full ? ALL_SCENES : ("simple_plant",)
    repeats = 3
    metadata(out, scenes, repeats)
    CSV.write(joinpath(out, "analytic.csv"), AnalyticChecks.run())
    reference(out, scenes)
    E.benchmark(out; scenes, repeats)
    report(out, repeats, scenes)
    full && refine(out)
    return abspath(out)
end

end
