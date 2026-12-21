"""Warm, fixed-scene benchmark. Call LightVectorBench.run_cases() on each revision."""
module LightVectorBench

using ArchimedLight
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

end
