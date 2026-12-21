"""Warm, fixed-scene benchmark. Call LightVectorBench.run_cases() on each revision."""
module LightVectorBench

using ArchimedLight
import KernelAbstractions
import LinearAlgebra: norm
import GeometryBasics as GB
import PlantGeom as PG

function fixture(cache_radiation)
    plate = GB.Mesh(GB.Point{3,Float64}[(0,0,0), (0.03,0,0), (0.03,0.03,0), (0,0.03,0)],
                    GB.TriangleFace{Int}[(1,2,3), (1,3,4)])
    scene = PG.make_scene(domain=(0., 0., 1., 1.)) do builder
        for i in 0:399
            PG.add_object!(builder, plate; group="tree", id=i+1, type="Leaf",
                at=(0.05 * (i % 20), 0.05 * (i ÷ 20), 0.02 * (i % 7)))
        end
        for i in 0:15
            PG.add_object!(builder, plate; group="tree", id=i+401, type="Bud",
                at=(0.25 * (i % 4), 0.25 * (i ÷ 4), 0.08))
        end
    end
    models = models_for("tree" => ("Leaf" => translucent(par=0.15, nir=0.5), "Bud" => virtual_sensor()))
    options = LightOptions(; pixel_size=0.005, turtle_sectors=16, all_in_turtle=false,
        toricity=false, scattering=false, cache_radiation, cache_pixel_table=false,
        include_sky_fraction=false)
    return LightSimulation(scene, models; options), SkyState(185., 65., 230., 160., 0.8, 0.2)
end

function timed_batch(f, batch)
    start = time_ns()
    for _ in 1:batch
        f()
    end
    return (time_ns()-start) / (batch * 1e3)
end

bytes_per_step(f) = @allocated f()

function measure(cases, samples, batch)
    times = map(_ -> zeros(samples), cases)
    foreach(f -> timed_batch(f, batch), cases)
    GC.gc()
    for i in 1:samples
        # Rotate the starting case to spread out GC and changes in CPU speed.
        for j in 1:length(cases)
            k = mod1(i + j - 1, length(cases))
            times[k][i] = timed_batch(cases[k], batch)
        end
    end
    for name in keys(cases)
        median = sort!(times[name])[cld(samples, 2)]
        println(name, " ", (median_us=round(median; digits=2), bytes=bytes_per_step(cases[name])))
    end
end

function run_cases(; samples=31, selected=hasfield(ArchimedLight.LightStepResult, :light_vector))
    for cached in (true, false)
        sim, sky = fixture(cached)
        solve() = run_light(sim, sky; step_duration_seconds=600.)
        step = solve()
        println((; cached, incident_W=sum(values(step.first_order.incident_power.par))))
        batch = cached ? 20 : 1
        if !selected
            measure((default=solve,), samples, batch)
            continue
        end
        by(nodes) = run_light(sim, sky; step_duration_seconds=600., light_vector_nodes=nodes)
        buds = by((:Bud,))
        ids = sort!(collect(keys(buds.light_vector)))
        @assert length(ids) == 16
        @assert length(by(:all).light_vector) == 416
        @assert buds.first_order.incident_power.par == step.first_order.incident_power.par
        measure((default=solve, ids=() -> by(ids), buds=() -> by((:Bud,)),
                 all_nodes=() -> by(:all)), samples, batch)
        if cached
            outputs = (Leaf=(:aPPFD,), Bud=(:Ri_PAR_0_f, :light_vector))
            measure((tables=() -> component_values(buds; outputs),), samples, batch)
        end
    end
end

"""Compare complete, synchronized warm steps on the same uncached scene."""
function run_raster_cases(device; samples=31, selected=true)
    backend = RasterGPUBackend(; backend=device, max_hits_per_pixel=16, tile_face_capacity=32)
    for (toricity, scattering) in ((false, false), (true, false), (false, true))
        template, sky = fixture(false)
        options = LightOptions(template.options; toricity, scattering, scattering_max_iter=3)
        cpu = LightSimulation(template.scene, template.models; options)
        gpu = LightSimulation(template.scene, template.models; options, interception_backend=backend)
        function solve(sim, nodes=nothing)
            step = run_light(sim, sky; step_duration_seconds=600., light_vector_nodes=nodes)
            sim === gpu && KernelAbstractions.synchronize(device)
            return step
        end
        a, b = solve(cpu), solve(gpu)
        @assert gpu.cache.resolved_interception_backend isa RasterGPUBackend
        @assert gpu.cache.rastergpu_data.backend === device
        @assert a.first_order.hits_per_node == b.first_order.hits_per_node
        par(x) = x.first_order.incident_power.par
        delta(x, y) = maximum(norm(x[i] - y[i]) for i in keys(x))
        for band in (:par, :nir), order in (:initial, :total)
            x, y = (getproperty(getproperty(s.budget.absorbed_flux, order), band) for s in (a, b))
            @assert keys(x) == keys(y)
            @assert all(isapprox(x[i], y[i]; atol=1e-3, rtol=1e-4) for i in keys(x))
        end
        println((; toricity, scattering, device, max_par_W=delta(par(a), par(b))))
        if selected
            c, d = solve(cpu, :all), solve(gpu, :all)
            @assert length(c.light_vector) == length(d.light_vector) == 416
            @assert length(solve(gpu, (:Bud,)).light_vector) == 16
            vector_error = delta(c.light_vector, d.light_vector)
            power_error = delta(c.directional_par_power, d.directional_par_power)
            @assert vector_error <= 1e-5 && power_error <= 1e-5
            @assert delta(par(a), par(c)) == 0 && delta(par(b), par(d)) <= 1e-5
            println((; vector_error, power_error))
        end
        for sim in (cpu, gpu)
            println(typeof(sim.cache.resolved_interception_backend))
            cases = (default=() -> solve(sim),)
            if selected
                cases = merge(cases, (buds=() -> solve(sim, (:Bud,)), all_nodes=() -> solve(sim, :all)))
            end
            measure(cases, samples, 1)
        end
    end
end

"""Compare the bundled coffee scene by component type, including dim metamers."""
function run_coffee(device; samples=11)
    config = joinpath(dirname(dirname(pathof(ArchimedLight))), "example_2", "config.yml")
    opts, scene, meteo, models = ArchimedLight.read_config(config; plot_paving_override=25)
    options = LightOptions(opts; scattering=false, pixel_size=0.005, turtle_sectors=16,
        all_in_turtle=false, toricity=true, cache_radiation=false,
        cache_pixel_table=false, include_sky_fraction=false)
    backend = RasterGPUBackend(; backend=device, max_hits_per_pixel=64, tile_face_capacity=128)
    cpu = LightSimulation(scene, models; options)
    gpu = LightSimulation(scene, models; options, interception_backend=backend)
    row = first(meteo)
    function solve(sim, nodes)
        step = run_light(sim, row; light_vector_nodes=nodes)
        sim === gpu && KernelAbstractions.synchronize(device)
        return step
    end
    ref, actual = solve(cpu, :all), solve(gpu, :all)
    @assert gpu.cache.rastergpu_data.backend === device
    @assert keys(ref.light_vector) == keys(actual.light_vector)
    metadata = ref.node_metadata
    println((; device, nodes=length(ref.light_vector), faces=length(cpu.cache.prepared.geometry.faces)))
    for type in unique(metadata.type)
        ids = [id for (id, t) in zip(metadata.node_id, metadata.type) if t == type]
        differences = [norm(actual.light_vector[i] - ref.light_vector[i]) for i in ids]
        powers = [abs(actual.directional_par_power[i] - ref.directional_par_power[i]) for i in ids]
        hits = count(i -> ref.first_order.hits_per_node[i] != actual.first_order.hits_per_node[i], ids)
        println((; type, n=length(ids), hits_mismatch=hits, vector_error=maximum(differences),
            above_1e_5=count(>(1e-5), differences), power_error_W=maximum(powers)))
    end
    for sim in (cpu, gpu)
        println(typeof(sim.cache.resolved_interception_backend))
        measure((default=() -> solve(sim, nothing), metamers=() -> solve(sim, (:Metamer,))), samples, 1)
    end
end

end
