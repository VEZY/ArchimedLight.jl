@testitem "Zenith areas retain geometric first contact" tags=[:fast, :zenith_areas] begin
    using ArchimedLight
    import GeometryBasics as GB
    import PlantGeom as PG

    function canopy(; left=0.0, right=0.5)
        plate(x0, x1, z) = GB.Mesh(
            GB.Point3f[(x0, 0, z), (x1, 0, z), (x1, 1, z), (x0, 1, z)],
            GB.TriangleFace{Int}[(1, 2, 3), (1, 3, 4)],
        )
        PG.make_scene(domain=(0., 0., 1., 1.)) do b
            PG.add_object!(b, plate(left, right, 0.5); id=1, group="tree", type="Leaf")
            PG.add_object!(b, plate(0., 1., 0.25); id=2, group="tree", type="Leaf")
            PG.add_object!(b, plate(0., 1., 0.0); id=3, group="tree", type="Leaf")
            PG.add_object!(b, plate(0., 1., 0.75); id=4, group="tree", type="Sensor")
        end
    end
    leaf = translucent(par=0.15, nir=0.5, transparency=0.35)
    models = models_for("tree" => ("Leaf" => leaf, "Sensor" => virtual_sensor()))
    sky = SkyState(180., 35., 200., 100., 0.7, 0.3)
    options = LightOptions(turtle_sectors=6, pixel_size=0.125, scattering=false)
    # The dictionary uses geometry node IDs, independent of insertion order.
    function by_object(sim; kwargs...)
        areas = zenith_areas(sim; kwargs...)
        @test areas isa Dict{Int,Float64}
        Dict(PG.source_owner(sim.scene, id).source_instance_id => a for (id, a) in areas)
    end

    # Exercise both streaming and cached paths on each raster implementation.
    # An optical sensor above all plates must neither receive nor block rain.
    for backend in (:raster_cpu, :ka_cpu), cache in (false, true), scatter in (false, true)
        @testset "backend=$backend cache=$cache scattering=$scatter" begin
            opts = LightOptions(options; cache_radiation=cache, scattering=scatter,
                include_sky_fraction=scatter)
            sim = LightSimulation(canopy(), models; options=opts, interception_backend=backend)
            @test !cache_summary(sim).zenith_cached
            @test cache_summary(sim).zenith_bytes == 0
            run_light(sim, sky; step_duration_seconds=600.)
            info = cache_summary(sim)
            @test info.zenith_cached
            @test info.zenith_bytes == 4 * sizeof(Float64)
            @test (info.cached_turtle_count > 0) == cache
            @test by_object(sim) == Dict(1 => 0.5, 2 => 0.5, 3 => 0.0)
            empty!(zenith_areas(sim))
            @test length(zenith_areas(sim)) == 3
        end
    end

    @testset "Uncorrected coverage, even when light uses area_ratio" begin
        # A 0.36 m edge falls between pixel boundaries. Count the pixels
        # exactly once even if the light solver weights them by mesh area.
        for backend in (:raster_cpu, :ka_cpu)
            opts = LightOptions(options; area_ratio=true)
            sim = LightSimulation(canopy(right=0.36), models; options=opts, interception_backend=backend)
            run_light(sim, sky; step_duration_seconds=60.)
            @test cache_summary(sim).zenith_cached
            area = by_object(sim)
            @test area[1] ≈ 0.375
            @test sum(values(area)) ≈ 1.0
        end
    end

    @testset "Finite first contact matches a stand-alone vertical projection" begin
        # The CPU fast path only applies to non-transmitting materials.
        solid = translucent(par=0.15, nir=0.5, transparency=0.0)
        physical = models_for("tree" => ("Leaf" => solid, "Sensor" => virtual_sensor()))
        for backend in (:raster_cpu, :ka_cpu), area_ratio in (false, true)
            opts = LightOptions(options; toricity=false, area_ratio, scattering=false,
                cache_radiation=false, include_sky_fraction=false)
            make_sim() = LightSimulation(canopy(right=0.36), physical; options=opts,
                interception_backend=backend)
            sim = make_sim()
            run_light(sim, sky; step_duration_seconds=60.)
            @test cache_summary(sim).zenith_cached
            cached = by_object(sim)
            @test cached == by_object(make_sim())
            @test cached[1] ≈ 0.375
            @test sum(values(cached)) ≈ 1.0
        end
    end

    @testset "On-demand requests and invalidation" begin
        # A Fibonacci sky grid omits the vertical. Never substitute a tilted ray.
        oblique = LightOptions(options; turtle_sectors=7)
        sim = LightSimulation(canopy(), models; options=oblique)
        step = run_light(sim, sky; step_duration_seconds=60.)
        @test all(s -> s.direction[3] < 1, step.turtle.sectors)
        @test !cache_summary(sim).zenith_cached
        @test by_object(sim)[1] == 0.5
        @test cache_summary(sim).zenith_cached

        # A 5-by-5 periodic grid cannot give the same half-plot cover as 8-by-8.
        coarse = LightOptions(oblique; pixel_size=0.19)
        other = by_object(sim; pixel_size=coarse.pixel_size)
        @test other == by_object(LightSimulation(sim.scene, models; options=coarse))
        @test other[1] != 0.5
        @test by_object(sim)[1] == 0.5
        @test sim.options == oblique

        update_scene!(sim, canopy(left=0.75, right=1.375))
        @test !cache_summary(sim).zenith_cached
        @test by_object(sim; toricity=false)[2] ≈ 0.75
        @test by_object(sim)[2] ≈ 0.375
        update_options!(sim, LightOptions(options; toricity=false))
        @test !cache_summary(sim).zenith_cached
        @test by_object(sim)[2] ≈ 0.75

        # Turning the top sensor into a physical surface changes first contact.
        update_models!(sim, models_for("tree" => ("Leaf" => leaf, "Sensor" => leaf)))
        @test !cache_summary(sim).zenith_cached
        @test by_object(sim)[4] ≈ 1.0
    end
end
