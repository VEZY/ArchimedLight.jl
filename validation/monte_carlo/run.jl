module MonteCarloValidation

using CSV
using SHA
using TOML
include("analytic.jl")
include("experiment.jl")
const E = ScatteringExperiment
include("resolution.jl")

function metadata(out, compiler, scenes, repeats)
    repo = realpath(pkgdir(E.AL))
    files = [joinpath(@__DIR__, name) for name in readdir(@__DIR__) if
        endswith(name, ".jl") || endswith(name, ".py") || name in ("meteo.csv", "trace.cpp")]
    append!(files, [joinpath(path, name) for (path, _, names) in walkdir(joinpath(repo, "src"))
        for name in names if endswith(name, ".jl")])
    hashes = Dict(relpath(realpath(f), repo) => bytes2hex(sha256(read(f))) for f in files)
    open(joinpath(out, "settings.toml"), "w") do io
        TOML.print(io, Dict(
            "archimedlight" => string(pkgversion(E.AL)), "julia" => string(VERSION),
            "julia_threads" => Threads.nthreads(), "cpu" => Sys.CPU_NAME,
            "compiler" => first(split(read(`$compiler --version`, String), '\n')),
            "cache_bytes" => E.CACHE_BYTES, "repeats" => repeats,
            "scenes" => collect(scenes),
            "artifact" => string(E.artifact_hash("archimedlight-benchmark-scenes", joinpath(repo, "Artifacts.toml"))),
            "sha256" => hashes); sorted=true)
    end
end

function reference(out, scratch, scenes, compiler, python)
    tracer = joinpath(scratch, Sys.iswindows() ? "trace.exe" : "trace")
    src = joinpath(@__DIR__, "trace.cpp")
    tests = joinpath(@__DIR__, "test_trace.py")
    run(`$compiler -std=c++17 -O3 -pthread $src -o $tracer`)
    run(`$python $tests $tracer`)
    E.prepare(scratch; scenes)
    cp(joinpath(scratch, "primary.csv"), joinpath(out, "primary.csv"))
    for name in scenes
        i = findfirst(==(chopsuffix(name, "-opaque")), E.SCENES)
        opaque = endswith(name, "-opaque")
        seed = 143021 + 10000 * (i - 1) + (opaque ? 100000 : 0)
        mesh = joinpath(scratch, "$name.bin")
        flag = opaque ? ["opaque"] : String[]
        command = `$tracer $mesh 200 25000 4 $seed $flag`
        open(joinpath(out, "mc-$name.csv"), "w") do io
            run(pipeline(command; stdout=io))
        end
    end
end

"""
    evaluate(out; full=false)

Run the analytic checks, trace independently seeded paths, and measure
ArchimedLight in a new output directory. The default runs the small plant.
Use full=true for the complete multi-scene validation on a workstation.
"""
function evaluate(out; full=false, compiler=get(ENV, "CXX", "c++"), python="python3")
    ispath(out) && throw(ArgumentError("choose a new output directory"))
    mkpath(out)
    small = E.SCENES[1:3]
    opaque = map(n -> n * "-opaque", small)
    scenes = full ? (E.SCENES..., opaque...) : ("simple_plant",)
    repeats = 3
    metadata(out, compiler, scenes, repeats)
    CSV.write(joinpath(out, "analytic.csv"), AnalyticChecks.run())
    mktempdir() do scratch
        reference(out, scratch, scenes, compiler, python)
    end
    E.benchmark(out; scenes, repeats)
    report = joinpath(@__DIR__, "report.py")
    run(`$python $report $out $repeats $scenes`)
    full && refine(out)
    return abspath(out)
end

end
