# Shared by the CPU, Metal and CUDA KernelAbstractions suites.
function test_opaque_gpu(device)
    AL, PG, GB = ArchimedLight, ArchimedLight.PlantGeom, ArchimedLight.GeometryBasics
    function quad(points, reverse=false)
        faces = reverse ? [(3, 2, 1), (4, 3, 1)] : [(1, 2, 3), (1, 3, 4)]
        GB.Mesh(GB.Point{3,Float64}.(points), GB.TriangleFace{Int}.(faces))
    end
    corners(r) = ((-r, -r), (r, -r), (r, r), (-r, r))
    function hillside(; reverse=false, collectors=false, lamp=false)
        mesh = quad([(0.6 * x, y, -0.8 * x) for (x, y) in corners(0.2)], reverse)
        PG.make_scene(domain=(-3., -3., 3., 3.)) do builder
            PG.add_object!(builder, mesh; group="soil", type="Ground", id=1)
            if collectors
                for (id, z) in ((2, 1.), (3, -1.))
                    cover = quad([(x, y, z) for (x, y) in corners(z > 0 ? 2. : 2.25)])
                    PG.add_object!(builder, cover; group="screen", type="Receiver", id)
                end
            elseif lamp
                panel = quad([(-4/3 + x, y, 1.) for (x, y) in corners(0.03)])
                PG.add_object!(builder, panel; group="lamp", type="Panel", id=2)
            end
        end
    end
    soil = AL.opaque(par=0.6, nir=0.8)
    models = AL.models_for("soil" => ("Ground" => soil,),
        "screen" => ("Receiver" => AL.translucent(par=0., nir=0.),))
    opts = AL.LightOptions(; toricity=false, pixel_size=0.023, turtle_sectors=6,
        scattering=true, scattering_max_iter=1, cache_radiation=false,
        cache_pixel_table=false, include_sky_fraction=true, area_ratio=true)
    grid(x) = AL.TurtleGrid([AL.TurtleSector(1, (x, 0., 0.6), 1., :sky)])
    flux = AL.DirectionalFluxes([1], [100.], [50.])
    dark = AL.DirectionalFluxes([1], [0.], [0.])
    backend(policy) = AL.RasterGPUBackend(; backend=device, max_hits_per_pixel=8,
        tile_face_capacity=16, edge_accumulation=policy)

    @testset "Opaque terrain retains facet sides on the selected device" begin
        for (reverse, cached, scattering) in ((false, false, false), (true, true, true))
            scene = hillside(; reverse)
            options = AL.LightOptions(opts; scattering, cache_radiation=cached)
            cpu = AL.LightSimulation(scene, models; options)
            gpu = AL.LightSimulation(scene, models; options, interception_backend=backend(:auto))
            for x in (-0.8, 0.8, -0.8)
                expected = AL._run_light_prescribed(cpu, grid(x), flux; step_duration_seconds=60., light_vector_nodes=:all)
                actual = AL._run_light_prescribed(gpu, grid(x), flux; step_duration_seconds=60., light_vector_nodes=:all)
                @test gpu.cache.resolved_interception_backend isa AL.RasterGPUBackend
                @test gpu.cache.rastergpu_data.backend === device
                @test gpu.cache.rastergpu_data.opaque !== nothing
                node = only(keys(expected.light_vector))
                @test actual.light_vector[node] ≈ expected.light_vector[node] atol=1e-5
                @test actual.sky_fraction[node] ≈ expected.sky_fraction[node] rtol=1e-4
                @test actual.sky_fraction[node] > 0
                for band in (:par, :nir)
                    a = getproperty(actual.first_order.incident_power, band)[node]
                    b = getproperty(expected.first_order.incident_power, band)[node]
                    @test a ≈ b rtol=1e-4
                    @test x > 0 ? a > 0 : iszero(a)
                end
            end
        end
    end

    @testset "One-sided links include downward reflection and reject buried receivers" begin
        for (policy, x) in ((:dense_atomic, -0.8), (:sparse_host_reduce, 0.8))
            scene = hillside(collectors=true)
            ib = backend(policy)
            sb = AL.RasterGPUScatteringBackend(ib)
            first_order = AL.compute_first_order(scene, models, grid(x), dark, opts; backend=ib)
            graph = AL.build_scattering_transfer_graph(scene, models, grid(x), first_order, opts; backend=sb)
            areas = PG.node_areas(scene)
            id(area) = only(i for (i, a) in areas if isapprox(a, area))
            result = AL.compute_scattering_band(graph, first_order, opts; backend=sb,
                initial_power_per_node=Dict(id(0.16) => 1.))
            upper, lower = id(16.), id(20.25)
            lit, shaded = x > 0 ? (upper, lower) : (lower, upper)
            @test result.added_power_per_node[lit] ≈ 0.6 atol=1e-6
            @test result.added_power_per_node[shaded] == 0.
            @test result.added_power_per_node[id(0.16)] == 0.
        end
    end

    @testset "Two facets of the same concave ground exchange light" begin
        # The two slopes belong to one pavement component. Duplicating the
        # coplanar faces allows us to check normalisation independently.
        points = GB.Point{3,Float64}[(-1., -1., 1.), (0., -1., 0.), (0., 1., 0.),
            (-1., 1., 1.), (1., -1., 1.), (1., 1., 1.)]
        faces = GB.TriangleFace{Int}[(1, 2, 3), (1, 3, 4), (2, 5, 6), (2, 6, 3)]
        patch = AL.models_for("pavement" => ("Ground" => soil,))
        function graph_for(f)
            scene = PG.make_scene(domain=(-1., -1., 1., 1.)) do b
                PG.add_object!(b, GB.Mesh(points, f); group="pavement", type="Ground", id=1)
            end
            ib = backend(:dense_atomic)
            first_order = AL.compute_first_order(scene, patch, grid(0.8), dark, opts; backend=ib)
            return AL.build_scattering_transfer_graph(scene, patch, grid(0.8), first_order, opts;
                backend=AL.RasterGPUScatteringBackend(ib))
        end
        single, doubled = graph_for(faces), graph_for(vcat(faces, faces))
        links = single.pair_counts
        @test only(links.to_nodes) == only(links.from_nodes)
        @test 0 < only(links.counts) <= 2 * only(values(single.all_hits))
        @test doubled.pair_counts.counts == links.counts
        @test doubled.all_hits == single.all_hits
    end

    @testset "Large illuminated surfaces retain unit area" begin
        square = quad([(0., 0., 0.), (1., 0., 0.), (1., 1., 0.), (0., 1., 0.)])
        scene = PG.make_scene(domain=(0., 0., 1., 1.)) do b
            PG.add_object!(b, square; group="soil", type="Ground", id=1)
        end
        zenith = AL.TurtleGrid([AL.TurtleSector(1, (0., 0., 1.), 1., :sky)])
        for material in (AL.translucent(par=0., nir=0.), soil), ratio in (true, false)
            options = AL.LightOptions(opts; scattering=false, pixel_size=0.005, toricity=true, area_ratio=ratio)
            surface = AL.models_for("soil" => ("Ground" => material,))
            cpu = AL.LightSimulation(scene, surface; options)
            gpu = AL.LightSimulation(scene, surface; options, interception_backend=backend(:auto))
            expected = AL._run_light_prescribed(cpu, zenith, flux; step_duration_seconds=60.)
            actual = AL._run_light_prescribed(gpu, zenith, flux; step_duration_seconds=60.)
            @test actual.first_order.hits_per_node == expected.first_order.hits_per_node
            @test gpu.cache.rastergpu_data.dense_edge_counts_dev === nothing
            @test gpu.cache.rastergpu_data.edge_keys_dev === nothing
            @test only(values(actual.first_order.hits_per_node)) == 40_000
            @test only(values(expected.first_order.incident_power.par)) ≈ 100. rtol=2e-6
            @test only(values(actual.first_order.incident_power.par)) ≈ 100. rtol=2e-6
        end
    end

    @testset "Coplanar ground and receiver retain source face order" begin
        square = quad([(x, y, 0.) for (x, y) in corners(0.25)])
        zenith = AL.TurtleGrid([AL.TurtleSector(1, (0., 0., 1.), 1., :sky)])
        options = AL.LightOptions(opts; scattering=false, pixel_size=0.025)
        for first_ground in (true, false)
            scene = PG.make_scene(domain=(-1., -1., 1., 1.)) do b
                for (id, ground) in enumerate((first_ground, !first_ground))
                    group, type = ground ? ("soil", "Ground") : ("screen", "Receiver")
                    PG.add_object!(b, square; group, type, id)
                end
            end
            cpu = AL.LightSimulation(scene, models; options)
            gpu = AL.LightSimulation(scene, models; options, interception_backend=backend(:auto))
            expected = AL._run_light_prescribed(cpu, zenith, flux; step_duration_seconds=60.)
            actual = AL._run_light_prescribed(gpu, zenith, flux; step_duration_seconds=60.)
            @test count(>(0), values(expected.first_order.incident_power.par)) == 1
            for (id, power) in expected.first_order.incident_power.par
                @test actual.first_order.incident_power.par[id] ≈ power rtol=2e-5 atol=1e-6
                @test actual.sky_fraction[id] ≈ expected.sky_fraction[id] atol=2e-6
            end
        end
    end

    @testset "Coplanar hits retain source order across interleaved components" begin
        square(x) = quad([(x, 0.25, 0.), (x + 0.25, 0.25, 0.),
                          (x + 0.25, 0.5, 0.), (x, 0.5, 0.)])
        scene = PG.make_scene(domain=(0., 0., 1., 1.)) do b
            PG.add_object!(b, merge([square(0.125), square(0.625)]); group="screen", type="Receiver", id=1)
            PG.add_object!(b, square(0.625); group="screen", type="Receiver", id=2)
        end
        setup = AL.models_for("screen" => ("Receiver" => AL.translucent(par=0., nir=0.),))
        zenith = AL.TurtleGrid([AL.TurtleSector(1, (0., 0., 1.), 1., :sky)])
        base = AL.LightOptions(opts; scattering=false, toricity=true, pixel_size=0.03125)
        grouped = AL.LightSimulation(scene, setup; options=AL.LightOptions(base; include_sky_fraction=false),
            interception_backend=backend(:auto))
        AL._run_light_prescribed(grouped, zenith, flux; step_duration_seconds=60.)
        data = grouped.cache.rastergpu_data
        @test !data.sort_by_face
        @test data.sky_counts_dev === data.sky_area_dev === nothing

        # The second component precedes the first on the right square only.
        order = [1, 2, 5, 6, 3, 4]
        faces = GB.faces(scene.merged_mesh)
        faces[:] = faces[order]
        scene.face2node[:] = scene.face2node[order]
        for scattering in (false, true)
            options = AL.LightOptions(base; scattering)
            cpu = AL.LightSimulation(scene, setup; options)
            expected = AL._run_light_prescribed(cpu, zenith, flux; step_duration_seconds=60.)
            @test all(==(6.25), values(expected.first_order.incident_power.par))
            for tile in (1, 2)
                ib = AL.RasterGPUBackend(; backend=device, tile_size=tile, top_hit_tile_size=tile,
                    max_hits_per_pixel=8, tile_face_capacity=16, top_hit_tile_face_capacity=16)
                gpu = AL.LightSimulation(scene, setup; options, interception_backend=ib)
                actual = AL._run_light_prescribed(gpu, zenith, flux; step_duration_seconds=60.)
                @test actual.first_order.hits_per_node == expected.first_order.hits_per_node
                @test eltype(gpu.cache.rastergpu_data.sky_counts_dev) === Int32
                @test actual.first_order.incident_power.par == expected.first_order.incident_power.par
                @test actual.sky_fraction == expected.sky_fraction
            end
        end
    end

    @testset "Fused bins restore hidden tokens and count sky beyond 2^24 hits" begin
        # Exercise the fused GPU path even on KA.CPU. In both pixels faces 3
        # and 2 tie, followed by face 4. The visible node is 2. Scattering
        # must still see both hidden nodes in the correct order (1, 3).
        KA = KernelAbstractions
        upload(v) = copyto!(KA.allocate(device, eltype(v), length(v)), v)
        params = AL.RasterGPUProjectionParams(0f0, 0f0, 1f0, 0f0, 0f0, 1f0, 1f0, 1f0,
            2, 1, 2, 1, 1, 3, true, false, 3, 3, true, true)
        tokens = upload(Int32[3, 3, 2, 2, 4, 4])
        heights = upload(reinterpret.(Int32, Float32[1, 1, 1, 1, 0, 0]))
        visible = upload(zeros(Int32, 3))
        edges = upload(zeros(Int32, 9))
        # Seed the counter instead of allocating millions of pixels.
        sky = upload(Int32[0, 2^24, 0])
        reduce_bins! = AL._rastergpu_reduce_bins_kernel!(device, 64)
        reduce_bins!(upload(zeros(Int32, 2)), upload(Int32[0]), visible, edges,
            upload(Int32[3, 3]), tokens, heights, upload(Int32[1, 2, 1, 3]),
            upload(fill(false, 3)), upload(fill(false, 3)), upload(zeros(Float32, 3)),
            sky, params, Val(false); ndrange=2)
        KA.synchronize(device)
        @test Array(tokens) == [2, 2, 1, 1, 3, 3]
        @test Array(visible) == [0, 2, 0]
        @test Array(edges) == [0, 2, 2, 2, 0, 0, 2, 0, 0]
        @test Array(sky) == [0, 2^24 + 2, 0]
    end

    @testset "Periodic raster keeps a negative upper edge across tiles" begin
        # The unwrapped triangle spans (0,-4), (2,-2), (0,-2) in pixels.
        # The CPU scanline rule includes j=-2, the first row of a new tile.
        points = GB.Point{3,Float64}[(0., -1., 0.), (0.5, -0.5, 0.), (0., -0.5, 0.)]
        triangle = GB.Mesh(points, GB.TriangleFace{Int}[(1, 2, 3)])
        scene = PG.make_scene(domain=(0., 0., 2., 2.)) do b
            PG.add_object!(b, triangle; group="soil", type="Ground", id=1)
        end
        zenith = AL.TurtleGrid([AL.TurtleSector(1, (0., 0., 1.), 1., :sky)])
        options = AL.LightOptions(opts; scattering=false, toricity=true, pixel_size=0.25)
        # Ordinary surfaces use the upper hit, opaque ground uses sorted stacks.
        for material in (AL.translucent(par=0., nir=0.), soil)
            surface = AL.models_for("soil" => ("Ground" => material,))
            cpu = AL.LightSimulation(scene, surface; options)
            expected = AL._run_light_prescribed(cpu, zenith, flux; step_duration_seconds=60.)
            @test only(values(expected.first_order.hits_per_node)) == 3
            for tile in (1, 2)
                ib = AL.RasterGPUBackend(; backend=device, tile_size=tile, top_hit_tile_size=tile,
                    max_hits_per_pixel=8, tile_face_capacity=16, top_hit_tile_face_capacity=16)
                gpu = AL.LightSimulation(scene, surface; options, interception_backend=ib)
                actual = AL._run_light_prescribed(gpu, zenith, flux; step_duration_seconds=60.)
                @test actual.first_order.hits_per_node == expected.first_order.hits_per_node
                @test only(values(actual.first_order.incident_power.par)) ≈
                      only(values(expected.first_order.incident_power.par)) rtol=1e-5
                @test only(values(actual.sky_fraction)) ≈ only(values(expected.sky_fraction)) rtol=1e-5
            end
        end
    end

    @testset "Periodic raster rounds products before adding pixel offsets" begin
        # The edge reaches row 1 in column 6. Contracting (-1/3)*6 + 3 loses a row.
        # The second triangle projects onto row 4. Contracting 0.6*(-5) + 4 loses a row.
        cases = (
            ([(0., 0., 0.), (2.25, 0., 0.), (0., 0.75, 0.)], (0., 0., 1.), 12),
            ([(0., 3., 4.), (0.5, 4., 4.), (0., 4., 4.)], (0., 0.6, 0.8), 6),
        )
        options = AL.LightOptions(opts; scattering=false, toricity=true, pixel_size=0.25)
        for (points, direction, hits) in cases
            triangle = GB.Mesh(GB.Point{3,Float64}.(points), GB.TriangleFace{Int}[(1, 2, 3)])
            scene = PG.make_scene(domain=(0., 0., 4., 4.)) do b
                PG.add_object!(b, triangle; group="soil", type="Ground", id=1)
            end
            sky = AL.TurtleGrid([AL.TurtleSector(1, direction, 1., :sky)])
            for material in (AL.translucent(par=0., nir=0.), soil)
                surface = AL.models_for("soil" => ("Ground" => material,))
                cpu = AL.LightSimulation(scene, surface; options)
                expected = AL._run_light_prescribed(cpu, sky, flux; step_duration_seconds=60.)
                @test only(values(expected.first_order.hits_per_node)) == hits
                for tile in (1, 2)
                    ib = AL.RasterGPUBackend(; backend=device, tile_size=tile, top_hit_tile_size=tile,
                        max_hits_per_pixel=8, tile_face_capacity=16, top_hit_tile_face_capacity=16)
                    gpu = AL.LightSimulation(scene, surface; options, interception_backend=ib)
                    actual = AL._run_light_prescribed(gpu, sky, flux; step_duration_seconds=60.)
                    @test actual.first_order.hits_per_node == expected.first_order.hits_per_node
                    @test only(values(actual.first_order.incident_power.par)) ≈
                          only(values(expected.first_order.incident_power.par)) rtol=1e-5
                end
            end
        end
    end

    @testset "An unnamed group can contain a light source" begin
        square(z) = quad([(x, y, z) for (x, y) in corners(0.25)])
        zenith = AL.TurtleGrid([AL.TurtleSector(1, (0., 0., 1.), 1., :sky)])
        options = AL.LightOptions(opts; scattering=false, pixel_size=0.025)
        for group in ("lamp", "")
            scene = PG.make_scene(domain=(-1., -1., 1., 1.)) do b
                PG.add_object!(b, square(0.1); group, type="Panel", id=1)
                PG.add_object!(b, square(0.); group="screen", type="Receiver", id=2)
            end
            setup = AL.models_for(group => ("Panel" => AL.emitter(radiance=100.),),
                "screen" => ("Receiver" => AL.translucent(par=0., nir=0.),))
            ref = AL.compute_first_order(scene, setup, zenith, dark, options)
            val = AL.compute_first_order(scene, setup, zenith, dark, options; backend=backend(:auto))
            @test sum(values(ref.incident_power.par)) > 0
            for (id, received) in ref.incident_power.par
                @test val.incident_power.par[id] ≈ received atol=1e-5 rtol=2e-5
            end
        end
    end

    @testset "A back-facing slope blocks a lamp without intercepting its power" begin
        scene = hillside(lamp=true)
        with_lamp = AL.models_for("soil" => ("Ground" => soil,),
            "lamp" => ("Panel" => AL.emitter(radiance=100.),))
        first_order = AL.compute_first_order(scene, with_lamp, grid(-0.8), dark,
            AL.LightOptions(opts; scattering=false); backend=backend(:auto))
        @test all(iszero, values(first_order.incident_power.par))
        @test sum(values(first_order.emitter_escaped_power.par)) > 0
    end
end
