@testitem "RasterGPU preserves projected areas of small translated facets" tags=[:fast, :raster_gpu] begin
    # Use the represented Float32 coordinates in the independent reference.
    # This separates loss in the determinant from input rounding.
    x, y = 1.6f0, 1.4f0
    u, v = 1.60001f0, 1.4001f0
    expected = (Float64(u) - x) * (Float64(v) - y) / 2
    area = ArchimedLight._rastergpu_triangle_area_xy
    @test area(x, y, u, y, x, v) ≈ expected rtol=2eps(Float32)
    @test area(x, y, x, v, u, y) ≈ expected rtol=2eps(Float32)
end

@testitem "Finite raster vertex staging reuses storage as the mesh grows" tags=[:fast, :raster_gpu, :finite_projection] setup=[HelperModule] begin
    import KernelAbstractions
    using StaticArrays: SVector
    AL = ArchimedLight
    function staging_bytes(n)
        scene = HelperModule._synthetic_horizontal_scene(
            fill((x0=0.0, x1=1.0, y0=0.0, y1=1.0, z=0.0), n))
        options = AL.LightOptions(toricity=false, pixel_size=0.05, cache_pixel_table=false)
        prepared = AL._prepare_interception_data(scene, HelperModule._default_synthetic_models(), options)
        config = AL.RasterGPUBackendConfig(backend=KernelAbstractions.CPU(),
            max_hits_per_pixel=8, tile_face_capacity=16)
        data = AL._rastergpu_scene_data(prepared, config)
        direction = SVector(0.0, 0.6, 0.8)
        AL._rastergpu_direction_inputs!(data, direction, options)
        vertices = prepared.geometry.projection_workspace.vertices
        @test data.vertex_x_dev == Float32[v[1] for v in vertices]
        @test data.vertex_y_dev == Float32[v[2] for v in vertices]
        @test data.vertex_z_dev == Float32[v[3] for v in vertices]
        return minimum(1:3) do _
            @allocated AL._rastergpu_direction_inputs!(data, direction, options)
        end
    end
    # Allow fixed runtime overhead, but no heap objects per vertex.
    small = staging_bytes(1)
    @test staging_bytes(1024) <= small + 16 * 1024
end

@testitem "Area reduction allocations scale with component count" tags=[:fast, :core] setup=[HelperModule] begin
    AL = ArchimedLight
    function area_bytes(n)
        scene = HelperModule._synthetic_horizontal_scene(
            fill((x0=0.0, x1=1.0, y0=0.0, y1=1.0, z=0.0), n))
        fill!(scene.face2node, 1)
        geometry = AL._scene_geometry_for_interception(
            scene, HelperModule._default_synthetic_models(), AL.LightOptions())
        @test geometry.node_ids == [1]
        @test AL._interception_area_per_node_from_geometry(geometry)[1] == n
        minimum(1:3) do _
            @allocated AL._interception_area_per_node_from_geometry(geometry)
        end
    end
    small = area_bytes(1)
    @test area_bytes(1024) <= small + 16 * 1024
end

@testitem "Finite native raster reuses direction canvases without stale pixels" tags=[:fast, :synthetic, :raster_gpu, :finite_projection] setup=[HelperModule] begin
    import KernelAbstractions
    using StaticArrays: SVector
    AL = ArchimedLight
    scene = HelperModule._synthetic_horizontal_scene([
        (x0=0.0, x1=1.0, y0=0.0, y1=1.0, z=0.0),
        (x0=0.0, x1=1.0, y0=0.0, y1=1.0, z=4.0),
    ])
    scene.scene_xy_bounds = (0.25, 0.25, 0.75, 0.75)
    models = HelperModule._default_synthetic_models()
    directions = [SVector(cosd(el) * sind(az), cosd(el) * cosd(az), sind(el))
        for (el, az) in ((90.0, 0.0), (2.0, 37.0), (45.0, 90.0), (90.0, 0.0))]
    fluxes = AL.DirectionalFluxes([1], [100.0], [70.0])
    for scattering in (false, true)
        options = AL.LightOptions(toricity=false, scattering=scattering, pixel_size=0.05,
            area_ratio=true, cache_pixel_table=false)
        prepared = AL._prepare_interception_data(scene, models, options)
        original_vertices = copy(prepared.geometry.vertices)
        config = AL.RasterGPUBackendConfig(backend=KernelAbstractions.CPU(),
            max_hits_per_pixel=8, tile_size=4, tile_face_capacity=16,
            top_hit_tile_face_capacity=16, edge_accumulation=:sparse_host_reduce)
        data = AL._rastergpu_scene_data(prepared, config)
        @test length(data.counts_dev) == data.active_plotbox.nx * data.active_plotbox.ny
        capacities = (length(data.counts_dev), length(data.tile_counts_dev))
        original_counts = data.counts_dev
        original_tiles = data.tile_counts_dev
        @test_throws "tile_faces_dev" AL._rastergpu_grow_direction_buffers!(data, (nx=typemax(Int) ÷ 4, ny=1))
        @test data.counts_dev === original_counts
        @test data.tile_counts_dev === original_tiles
        overflow_flag = data.overflow_dev
        tile_overflow_flag = data.tile_overflow_dev
        # A moderate tilt triggers growth. Reserve for the more oblique
        # sector too, while preserving the vertices for the moderate tilt.
        later = [AL.TurtleSector(2, directions[2], 1.0, :sky)]
        expected = AL._perpendicular_projection_frame!(prepared.geometry.projection_workspace,
            original_vertices, directions[3], options.pixel_size)
        expected_vertices = copy(expected.vertices)
        AL._rastergpu_direction_inputs!(data, directions[3], options, later)
        @test data.active_plotbox == expected.plotbox
        @test data.vertex_z_dev == Float32[v[3] for v in expected_vertices]
        reserved_counts, reserved_tiles = data.counts_dev, data.tile_counts_dev
        @test reserved_counts !== original_counts
        for direction in directions
            turtle = AL.TurtleGrid([AL.TurtleSector(1, direction, 1.0, :sun)])
            cpu = AL._compute_first_order(prepared, turtle, fluxes, options)
            native = AL._compute_first_order_rastergpu(data, turtle, fluxes, options)
            @test native.dense.hits_per_node == cpu.dense.hits_per_node
            @test native.dense.projected_area_per_node ≈ cpu.dense.projected_area_per_node atol=2e-5 rtol=2e-5
            @test native.dense.incident_power.par ≈ cpu.dense.incident_power.par atol=2e-3 rtol=2e-5
            @test native.dense.incident_power.nir ≈ cpu.dense.incident_power.nir atol=2e-3 rtol=2e-5
            @test data.prepared === prepared
            @test prepared.geometry.vertices == original_vertices
            @test length(data.counts_dev) >= capacities[1]
            @test length(data.tile_counts_dev) >= capacities[2]
            capacities = (length(data.counts_dev), length(data.tile_counts_dev))
            active = data.active_plotbox.nx * data.active_plotbox.ny
            @test all(iszero, @view data.counts_dev[(active + 1):end])
            @test iszero(only(data.overflow_dev))
            @test iszero(only(data.tile_overflow_dev))
            @test isapprox(data.active_plotbox.pixel_area * data.projection_area_scale,
                options.pixel_size^2; atol=1e-15)
        end
        @test data.counts_dev === reserved_counts
        @test data.tile_counts_dev === reserved_tiles
        @test data.overflow_dev === overflow_flag
        @test data.tile_overflow_dev === tile_overflow_flag
        @test isempty(data.counts_host) && isempty(data.tile_counts_host)
        @test isempty(data.nodes_host) && isempty(data.heights_host)
        # The elevated plate receives its complete analytic horizontal power,
        # even though the supplied world domain is smaller than the plate.
        @test isapprox(AL._compute_first_order_rastergpu(data,
            AL.TurtleGrid([AL.TurtleSector(1, directions[2], 1.0, :sun)]),
            fluxes, options).incident_power.par[2], 100.0; atol=2e-3)

        # Simulate both overflow flags at the end of the enlarged buffers.
        data.tile_overflow_dev[1] = 1
        data.tile_counts_dev[end] = data.tile_face_capacity + 1
        @test_throws "observed_max_tile_face_capacity" AL._rastergpu_throw_on_tile_overflow!(data)
        data.overflow_dev[1] = 1
        data.counts_dev[end] = data.max_hits_per_pixel + 1
        @test_throws "observed_max_hits_per_pixel" AL._rastergpu_throw_on_overflow!(data)
        @test length(data.counts_host) == length(data.counts_dev)
        @test length(data.tile_counts_host) == length(data.tile_counts_dev)
    end
    scene.scene_xy_bounds = (-1000.0, -1000.0, 1000.0, 1000.0)
    options = AL.LightOptions(toricity=false, pixel_size=0.05, cache_pixel_table=false)
    prepared = AL._prepare_interception_data(scene, models, options)
    data = AL._rastergpu_scene_data(prepared, AL.RasterGPUBackendConfig(
        backend=KernelAbstractions.CPU(), max_hits_per_pixel=8, tile_face_capacity=16))
    @test length(data.counts_dev) < 2000 # allocation follows geometry, not the domain
end

@testitem "Finite native dense and sparse scattering share CPU geometry" tags=[:fast, :synthetic, :raster_gpu, :finite_projection] setup=[HelperModule] begin
    import KernelAbstractions
    using StaticArrays: SVector
    AL = ArchimedLight
    scene = HelperModule._synthetic_horizontal_scene([
        (x0=0.0, x1=1.0, y0=0.0, y1=1.0, z=0.0),
        (x0=0.0, x1=1.0, y0=0.0, y1=1.0, z=0.4),
    ])
    options = AL.LightOptions(toricity=false, scattering=true, pixel_size=0.05,
        cache_pixel_table=false)
    prepared = AL._prepare_interception_data(scene, HelperModule._default_synthetic_models(), options)
    geometry = prepared.geometry
    turtle = AL.TurtleGrid([AL.TurtleSector(i, SVector(cosd(el), 0.0, sind(el)), 1 / 3, :sky)
        for (i, el) in enumerate((90.0, 2.0, 45.0))])
    projections = [AL._direction_projection_cached(geometry, sector.direction, options,
        nothing; upper_hit=false) for sector in turtle.sectors]
    cpu_pairs, cpu_hits = AL._pair_counts_from_projections(turtle, projections,
        prepared.virtual_nodes, geometry.node_group, geometry.node_ids,
        geometry.pavement_node_mask, prepared.virtual_node_mask, true)
    for policy in (:dense_atomic, :sparse_host_reduce)
        config = AL.RasterGPUBackendConfig(backend=KernelAbstractions.CPU(),
            max_hits_per_pixel=8, tile_size=4, tile_face_capacity=16, edge_accumulation=policy)
        data = AL._rastergpu_scene_data(prepared, config)
        # Repeated topology builds also cover a smaller canvas following a large one.
        for _ in 1:2
            pairs, hits = AL._pair_counts_from_rastergpu_projections(data, turtle, options)
            @test pairs.to_nodes == cpu_pairs.to_nodes
            @test pairs.from_nodes == cpu_pairs.from_nodes
            @test pairs.counts ≈ cpu_pairs.counts atol=1e-12 rtol=1e-12
            @test hits ≈ [get(cpu_hits, id, 0.0) for id in geometry.node_ids] atol=1e-12 rtol=1e-12
            @test data.prepared === prepared
        end
    end
end

@testitem "RasterGPU triangle steps share the geometric longwave sky view" tags=[:fast, :raster_gpu, :sky_fraction] setup=[HelperModule] begin
    import KernelAbstractions
    AL = ArchimedLight
    scene = HelperModule._synthetic_quad_scene([
        (p1=(0.0, 0.0, 0.0), p2=(0.5, 0.0, sqrt(3) / 2),
         p3=(0.5, 1.0, sqrt(3) / 2), p4=(0.0, 1.0, 0.0)),
    ])
    models = HelperModule._default_synthetic_models()
    sky = AL.SkyState(180.0, 60.0, 100.0, 50.0, 0.5, 0.5)
    gpu = AL.RasterGPUBackend(backend=KernelAbstractions.CPU())
    for toricity in (false, true)
        scene.scene_xy_bounds = (-3.0, -3.0, 4.0, 4.0)
        options = AL.LightOptions(; toricity, pixel_size=0.05, scattering=false,
            turtle_sectors=17, include_sky_fraction=true)
        cpu_sim = AL.LightSimulation(scene, models; options)
        gpu_sim = AL.LightSimulation(scene, models; options, interception_backend=gpu)
        cpu_step = AL.run_light(cpu_sim, sky; step_duration_seconds=1.0)
        gpu_step = AL.run_light(gpu_sim, sky; step_duration_seconds=1.0)
        @test gpu_sim.cache.resolved_interception_backend === gpu
        # Metal and the portable KA backend use a Float32 mesh-area correction.
        @test keys(gpu_step.sky_fraction) == keys(cpu_step.sky_fraction)
        for (id, value) in cpu_step.sky_fraction
            @test gpu_step.sky_fraction[id] ≈ value atol=2e-6 rtol=2e-6
        end
        @test gpu_sim.cache.rastergpu_data.sky_area_dev !== nothing
    end
end

@testitem "Raster device selection is explicit and observable" tags=[:fast, :raster_gpu] begin
    import KernelAbstractions
    AL = ArchimedLight
    cfg = joinpath(@__DIR__, "fast_fixtures", "simpleplant_16_notoric", "input", "config.yml")
    options, scene, meteo, models = AL.read_config(cfg)
    options = AL.LightOptions(options; scattering=false, include_sky_fraction=false,
        toricity=false, cache_radiation=false, cache_pixel_table=false)
    @test !AL._auto_gpu_candidate(59_999, options)
    @test AL._auto_gpu_candidate(60_000, options)
    @test !AL._auto_finite_device(KernelAbstractions.CPU())
    points = [(0., 0., 0.), (0.6, 0.8, 0.)]
    fits(pitch, budget) = AL._auto_finite_fits(points, 60_000, pitch, budget)
    @test fits(0.002, 2^31)
    @test !fits(0.002, nothing)
    @test !fits(0.002, 1024)
    @test !fits(0.0015, 2^33)
    @test !fits(0.0001, 2^33)
    @test !fits(1.0, 2^33)
    @test !fits(NaN, 2^33)
    toric = AL.LightOptions(options; toricity=true)
    @test !AL._auto_gpu_candidate(99_999, toric)
    @test AL._auto_gpu_candidate(100_000, toric)
    for o in (toric, options)
        @test !AL._auto_gpu_candidate(120_000, AL.LightOptions(o; scattering=true))
        @test !AL._auto_gpu_candidate(120_000, AL.LightOptions(o; cache_pixel_table=true))
        debug = (node_id=1, x=1, y=1)
        @test !AL._auto_gpu_candidate(120_000, AL.LightOptions(o; debug_drop_leading_hit=debug))
    end
    @test AL._auto_gpu_candidate(118_848, toric)
    @test !AL._auto_gpu_candidate(118_848, AL.LightOptions(toric; scattering=true))
    for backend in (:raster_cpu, :auto, :ka_cpu)
        sim = AL.LightSimulation(scene, models; options, interception_backend=backend)
        @test AL.cache_summary(sim).resolved_backend === nothing
        result = AL.run_light(sim, first(meteo))
        summary = AL.cache_summary(sim)
        @test summary.requested_backend === backend
        @test result.sky_fraction === nothing
        if backend === :ka_cpu
            @test summary.resolved_backend isa AL.RasterGPUBackend
            @test summary.device isa KernelAbstractions.CPU
            @test sim.cache.rastergpu_data.sky_area_dev === nothing
        else
            @test summary.resolved_backend isa AL.RasterCPUBackend
            @test summary.device === nothing
        end
    end
    if AL._available_raster_device() === nothing
        @test_throws ArgumentError AL.RasterGPUBackend()
        @test_throws ArgumentError AL._resolve_interception_backend(:raster_gpu)
    end
end
