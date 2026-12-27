using ArchimedLight
using Artifacts: artifact_hash, artifact_path
using Pkg.Artifacts: ensure_artifact_installed
using StaticArrays: SVector
using GeometryBasics: decompose, Point3
using CSV
const AL = ArchimedLight
const SCENES = ("simple_plant", "wheat", "coffee", "elaeis_two_plants")
const DT = 1800.0
const CACHE_BYTES = 4 * 1024^3

function load_case(name)
    opaque = endswith(name, "-opaque")
    species = chopsuffix(name, "-opaque")
    species in SCENES || throw(ArgumentError("unknown scene $name"))
    binding = "archimedlight-benchmark-scenes"
    manifest = pkgdir(AL, "Artifacts.toml")
    ensure_artifact_installed(binding, manifest)
    root = artifact_path(artifact_hash(binding, manifest))
    scene = AL.read_scene(joinpath(root, "benchmark_scenes", species * ".ops"))
    plant = AL.translucent(par=0.15, nir=0.90)
    if opaque
        # The opaque reference has no geometry below the soil. Keep even
        # basal stem triangles above the plane, independently of OPS origin.
        z = minimum(p -> p[3], decompose(Point3, scene.merged_mesh)) - 0.002
        AL.add_ground!(scene; nx=8, ny=8, z, group="pavement", type="Cobblestone")
        models = AL.models_for(
            "*" => ("*" => plant,),
            "pavement" => ("Cobblestone" => AL.opaque(par=0.10, nir=0.30),))
    else
        AL._materialize_paving!(scene, 80)
        models = AL.models_for("*" => ("*" => plant,))
    end
    options = AL.LightOptions(; all_in_turtle=true, turtle_sectors=16, pixel_size=0.02,
        cache_radiation=true, toricity=true, scattering=true)
    return (; name, scene, models, options, opaque)
end

function simulation(case, options)
    AL.LightSimulation(case.scene, case.models; options, interception_backend=:raster_cpu,
        memory_limit_bytes=CACHE_BYTES)
end

function primary(case; area_ratio=true, pixel=0.02)
    options = AL.LightOptions(case.options; scattering=false, area_ratio, pixel_size=pixel)
    sim = simulation(case, options)
    results = AL.run_light(sim, AL.read_meteo(joinpath(@__DIR__, "meteo.csv")))
    @assert length(results) == 16
    geom = only(values(sim.cache.entries)).responses_cache.prepared.geometry
    sectors = first(results).turtle.sectors
    @assert length(sectors) == 16
    @assert all(r -> r.turtle.sectors == sectors, results)
    fluxes = [r.fluxes for r in results]
    power = sum(f.nir for f in fluxes)
    par = sum(f.par for f in fluxes)
    @assert par / sum(par) ≈ power / sum(power)
    ids = geom.node_ids
    q = zeros(length(ids))
    qpar = zeros(length(ids))
    for r in results
        initial = r.budget.incident_energy.initial
        for (i, id) in pairs(ids)
            q[i] += get(initial.nir, id, 0.0)
            qpar[i] += get(initial.par, id, 0.0)
        end
    end
    @assert q / sum(q) ≈ qpar / sum(qpar)
    box = geom.plotbox
    plot = box.xdim * box.ydim
    input = plot * sum(power) * DT
    area = sum(id -> AL._scene_area(case.scene, id), ids)
    stats = (; scene=case.name, area_ratio, pixel, nodes=length(ids), faces=length(geom.faces),
        input_J=input, first_J=sum(q), first_veg=sum(q[.!geom.pavement_node_mask])/input,
        closure=sum(q)/input - 1, escape_uniform=case.opaque ? plot/(2area - plot) : plot/area)
    return (; geom, sectors, fluxes, q, qpar, power, stats)
end

# ALMC0001 is a little-endian interchange file. Coordinates start at the
# tile origin, including when input OPS bounds do not start at (0, 0).
function write_mesh(path, case, source)
    Base.ENDIAN_BOM == 0x04030201 || error("little-endian host required")
    g = source.geom
    box = g.plotbox
    open(path, "w") do io
        write(io, "ALMC0001", Int32(length(g.node_ids)), Int32(length(g.faces)),
            Int32(length(source.sectors)), Float64(box.xdim), Float64(box.ydim))
        for (i, id) in pairs(g.node_ids)
            write(io, Int32(id), Int32(g.pavement_node_mask[i]), source.q[i],
                Float64(AL._scene_area(case.scene, id)))
        end
        for (j, f) in pairs(g.faces)
            write(io, Int32(g.face2node_index[j]-1))
            for ix in f
                v = g.vertices[Int(ix)]
                write(io, Float64(v[1] - box.origin_x), Float64(v[2] - box.origin_y), Float64(v[3]))
            end
        end
        for (s, w) in zip(source.sectors, source.power)
            write(io, Float64(s.direction[1]), Float64(s.direction[2]), Float64(s.direction[3]), w)
        end
    end
end

function prepare(out; scenes=SCENES)
    mkpath(out)
    rows = NamedTuple[]
    for name in scenes
        case = load_case(name)
        source = primary(case)
        @show source.stats
        flush(stdout)
        write_mesh(joinpath(out, "$name.bin"), case, source)
        push!(rows, source.stats)
        for pixel in (0.02, 0.01), area_ratio in (false, true)
            pixel == 0.02 && area_ratio && continue
            push!(rows, primary(case; area_ratio, pixel).stats)
        end
        CSV.write(joinpath(out, "primary.csv"), rows)
    end
end
