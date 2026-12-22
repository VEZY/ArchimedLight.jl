# Shared by the KernelAbstractions CPU, Metal and CUDA suites.
function test_raster_light_vectors(device)
    PG, GB = ArchimedLight.PlantGeom, ArchimedLight.GeometryBasics
    plate = GB.Mesh(
        GB.Point{3,Float64}[(0, 0, 0), (0.12, 0, 0), (0.12, 0.12, 0), (0, 0.12, 0)],
        GB.TriangleFace{Int}[(1, 2, 3), (1, 3, 4)],
    )
    scene = PG.make_scene(domain=(0., 0., 1., 1.)) do builder
        # A leaf shades one sensor. The other sensor always sees the sun.
        PG.add_object!(builder, plate; group="tree", id=1, type="Bud", at=(0.2, 0.2, 0.02))
        PG.add_object!(builder, plate; group="tree", id=2, type="Leaf", at=(0.2, 0.2, 0.06))
        PG.add_object!(builder, plate; group="tree", id=3, type="Bud", at=(0.7, 0.7, 0.10))
    end
    models = models_for("tree" => ("Leaf" => translucent(par=0.15, nir=0.5), "Bud" => virtual_sensor()))
    skies = [
        SkyState(100., 50., 180., 120., 1., 0.),
        SkyState(180., 45., 110., 130., 0., 1.),
        SkyState(270., -5., 0., 0., 0., 1.),
        SkyState(250., 35., 230., 160., 0.7, 0.3),
    ]
    outputs = (Leaf=(:aPPFD,), Bud=(:Ri_PAR_0_f, :light_vector))
    # Projected areas use Float32 atomics. Compare each receiver separately,
    # with a small absolute tolerance for near-zero vector components.
    for (toricity, scattering, policy) in ((false, false, :auto), (true, true, :dense_atomic),
                                            (false, true, :sparse_host_reduce))
        @testset "Directional PAR, toricity=$toricity, scattering=$scattering, $policy" begin
            options = LightOptions(; pixel_size=0.02, turtle_sectors=6, all_in_turtle=false,
                toricity, scattering, scattering_max_iter=3, cache_radiation=false,
                cache_pixel_table=false)
            backend = RasterGPUBackend(; backend=device, max_hits_per_pixel=8,
                tile_face_capacity=16, edge_accumulation=policy)
            cpu = LightSimulation(scene, models; options)
            gpu = LightSimulation(scene, models; options, interception_backend=backend)
            solve(sim, input, nodes) = run_light(sim, input; step_duration_seconds=600., light_vector_nodes=nodes)
            expected = solve(cpu, skies, :all)
            steps = solve(gpu, skies, (:Bud,))
            @test gpu.cache.resolved_interception_backend isa RasterGPUBackend
            data = gpu.cache.rastergpu_data
            @test data.backend === device
            @test length(steps) == length(expected) == length(skies)
            for (step, reference) in zip(steps, expected)
                tables = component_values(step; outputs)
                cpu_tables = component_values(reference; outputs)
                @test length(tables.Bud.node_id) == 2
                @test tables.Bud.node_id == cpu_tables.Bud.node_id
                @test !hasproperty(tables.Leaf, :light_vector)
                @test tables.Leaf.aPPFD ≈ cpu_tables.Leaf.aPPFD atol=1e-4 rtol=1e-4
                @test tables.Bud.Ri_PAR_0_f ≈ cpu_tables.Bud.Ri_PAR_0_f atol=1e-4 rtol=1e-5
                @test keys(step.light_vector) == keys(step.directional_par_power) == Set(tables.Bud.node_id)
                for (i, id) in pairs(tables.Bud.node_id)
                    @test tables.Bud.light_vector[i] == step.light_vector[id]
                    @test step.light_vector[id] ≈ reference.light_vector[id] atol=1e-5
                    @test step.directional_par_power[id] ≈ reference.directional_par_power[id] atol=1e-6 rtol=1e-5
                    @test step.directional_par_power[id] ≈ step.first_order.incident_power.par[id] atol=1e-6 rtol=1e-5
                end
            end
            if scattering
                # A standalone graph must see the same stacks and sector weights.
                separate = ArchimedLight.compute_scattering(scene, models, data, last(steps).turtle,
                    last(steps).first_order, options, RasterGPUScatteringBackend(backend))
                for band in (:par, :nir)
                    actual = getproperty(last(steps).scattering.added_power, band)
                    reference = getproperty(separate.added_power, band)
                    @test keys(actual) == keys(reference)
                    @test all(isapprox(actual[id], reference[id]; atol=1e-6, rtol=1e-5) for id in keys(actual))
                end
            end
            @test all(iszero, values(steps[3].light_vector))
            @test all(iszero, values(steps[3].directional_par_power))
            @test maximum(values(steps[4].directional_par_power)) > 0
            lower, upper = extrema(values(steps[1].directional_par_power))
            @test lower < 0.9 * upper
            sun = only(s.direction for s in steps[1].turtle.sectors if s.source == :sun)
            @test steps[1].light_vector[argmax(steps[1].directional_par_power)] ≈ sun atol=1e-6
            ids = sort!(collect(keys(steps[1].light_vector)))
            subset = solve(gpu, last(skies), reverse(ids))
            full = solve(gpu, last(skies), :all)
            @test length(full.light_vector) == 3
            for id in ids
                @test subset.light_vector[id] ≈ full.light_vector[id] atol=1e-5
            end
            off = run_light(gpu, last(skies); step_duration_seconds=600.)
            @test isnothing(off.light_vector) && isnothing(off.directional_par_power)
            @test gpu.cache.rastergpu_data === data
            for id in keys(full.light_vector)
                @test full.light_vector[id] ≈ last(expected).light_vector[id] atol=1e-5
                @test off.first_order.incident_power.par[id] ≈ full.first_order.incident_power.par[id] atol=1e-6 rtol=1e-5
            end
        end
    end

    @testset "CPU scattering needs no GPU edge storage" begin
        # A dense graph cannot fit in one byte. Only the CPU builds it here.
        backend = RasterGPUBackend(; backend=device, max_hits_per_pixel=8,
            tile_face_capacity=16, edge_accumulation=:dense_atomic, dense_edge_limit_bytes=1)
        for cache_radiation in (false, true)
            opts = LightOptions(; pixel_size=0.02, turtle_sectors=6, all_in_turtle=false,
                toricity=false, scattering=true, scattering_max_iter=3, cache_radiation,
                cache_pixel_table=false)
            cpu = LightSimulation(scene, models; options=opts)
            mixed = LightSimulation(scene, models; options=opts, interception_backend=backend,
                scattering_backend=ArchimedLight.RaycastScatteringBackend())
            for sky in (first(skies), last(skies))
                ref = run_light(cpu, sky; step_duration_seconds=600., light_vector_nodes=:all)
                step = run_light(mixed, sky; step_duration_seconds=600., light_vector_nodes=:all)
                data = mixed.cache.rastergpu_data
                @test data.backend === device
                @test data.dense_edge_counts_dev === nothing
                @test data.edge_keys_dev === nothing
                for id in keys(ref.light_vector)
                    @test step.light_vector[id] ≈ ref.light_vector[id] atol=1e-5
                end
                for band in (:par, :nir)
                    actual = getproperty(step.scattering.added_power, band)
                    reference = getproperty(ref.scattering.added_power, band)
                    @test keys(actual) == keys(reference)
                    @test all(isapprox(actual[id], reference[id]; atol=1e-6, rtol=1e-5) for id in keys(actual))
                end
            end
        end
    end

    @testset "Top hit and overflow diagnostics" begin
        # Removing the sensor model selects the stackless top-hit projection.
        ordinary = models_for("tree" => ("*" => translucent(par=0.15, nir=0.5),))
        opts = LightOptions(; pixel_size=0.02, turtle_sectors=6, all_in_turtle=false,
            toricity=false, scattering=false, cache_radiation=true, cache_pixel_table=false)
        backend = RasterGPUBackend(; backend=device, tile_face_capacity=16)
        sim = LightSimulation(scene, ordinary; options=opts, interception_backend=backend)
        cpu = LightSimulation(scene, ordinary; options=opts)
        solve(model, nodes) = run_light(model, last(skies); step_duration_seconds=600., light_vector_nodes=nodes)
        reference, actual = solve(cpu, :all), solve(sim, :all)
        @test sim.cache.rastergpu_data.prepared.upper_hit
        @test sim.cache.rastergpu_data.backend === device
        @test isempty(solve(sim, (:Missing,)).light_vector)
        @test_throws ArgumentError solve(sim, [1, 1])
        @test_throws ArgumentError solve(sim, [typemax(Int)])
        for id in keys(reference.light_vector)
            @test actual.light_vector[id] ≈ reference.light_vector[id] atol=1e-5
            @test actual.directional_par_power[id] ≈ reference.directional_par_power[id] atol=1e-6 rtol=1e-5
        end

        # The two overlapping plates exceed either a tile or a stack of one.
        # Check both dense projection and explicit stacks on the same device.
        for tile_size in (1, 2)
            function overflow(capacity, hits)
                limited = RasterGPUBackend(; backend=device, tile_size,
                    tile_face_capacity=capacity, max_hits_per_pixel=hits)
                simulation = LightSimulation(scene, models; options=opts, interception_backend=limited)
                solve(simulation, :all)
            end
            @test_throws "observed_max_tile_face_capacity" overflow(1, 8)
            @test_throws "observed_max_hits_per_pixel" overflow(16, 1)
        end
    end

    @testset "Prescribed sky and receiver selection survive scene changes" begin
        opts = LightOptions(; pixel_size=0.02, turtle_sectors=6, all_in_turtle=false,
            toricity=false, scattering=false, include_sky_fraction=true,
            cache_radiation=false, cache_pixel_table=false)
        backend = RasterGPUBackend(; backend=device, tile_face_capacity=64, max_hits_per_pixel=16)
        sim = LightSimulation(scene, models; options=opts, interception_backend=backend)
        fluxes = ArchimedLight.DirectionalFluxes([1, 2, 3], [20., 30., 50.], [100., 7., 0.])
        function compare_receivers(y)
            grid = ArchimedLight.TurtleGrid([
                ArchimedLight.TurtleSector(1, (0., 0., 1.), 0.75, :sky),
                ArchimedLight.TurtleSector(2, (0.8, 0., 0.6), 0.25, :sky),
                ArchimedLight.TurtleSector(3, (0., y, 0.8), 0., :sun),
            ])
            solve(model) = ArchimedLight._run_light_prescribed(model, grid, fluxes; step_duration_seconds=600.,
                light_vector_nodes=(:Bud,))
            actual = solve(sim)
            reference = solve(LightSimulation(scene, models; options=sim.options))
            @test sim.cache.rastergpu_data.backend === device
            @test keys(actual.light_vector) == keys(reference.light_vector)
            @test length(actual.light_vector) == 2
            @test actual.first_order.hits_per_node == reference.first_order.hits_per_node
            for id in keys(reference.light_vector)
                @test actual.light_vector[id] ≈ reference.light_vector[id] atol=1e-5
                @test actual.directional_par_power[id] ≈ reference.directional_par_power[id] atol=1e-5
                @test actual.sky_fraction[id] ≈ reference.sky_fraction[id] atol=1e-5
            end
        end
        compare_receivers(0.6)
        original = sim.cache.rastergpu_data
        PG.add_ground!(scene; nx=2, ny=2, group="tree", type="Leaf", id=4)
        compare_receivers(-0.6)
        @test original !== sim.cache.rastergpu_data
        update_options!(sim, LightOptions(opts; pixel_size=0.01))
        @test sim.cache === nothing
        compare_receivers(0.6)
    end
end
