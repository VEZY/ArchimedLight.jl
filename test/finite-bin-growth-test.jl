@testitem "Finite GPU bins replay deep projections without losing sensor hits" tags=[:fast, :synthetic, :raster_gpu, :finite_projection] setup=[HelperModule] begin
    using StaticArrays: SVector
    AL = ArchimedLight
    device = AL._available_raster_device()
    if device === nothing
        @test_skip "Load Metal or CUDA with atomic support to exercise direct bins."
    else
        # Each step follows the oblique ray. All 41 small plates overlap along
        # that ray, but at most three overlap at zenith. The far corner plate
        # sets a 256-pixel span without filling the whole grid with deep stacks.
        pitch = 1 / 256
        plates = [(x0=0.0, x1=8pitch, y0=3i * pitch, y1=(3i + 8) * pitch,
            z=4i * pitch, group=i == 40 ? "sensor" : "plant") for i in 0:40]
        push!(plates, (x0=1 - 8pitch, x1=1.0, y0=1 - 8pitch, y1=1.0, z=0.0, group="plant"))
        scene = HelperModule._synthetic_horizontal_scene(plates)
        options = AL.LightOptions(; toricity=false, scattering=false, pixel_size=pitch,
            cache_pixel_table=false, include_sky_fraction=true, area_ratio=false)
        prepared = AL._prepare_interception_data(scene, HelperModule._virtual_sensor_models(), options)
        function bins(capacity, hits=64)
            config = AL.RasterGPUBackendConfig(; backend=device, tile_size=1,
                tile_face_capacity=capacity, max_hits_per_pixel=hits)
            return AL._rastergpu_scene_data(prepared, config; needs_edges=false)
        end
        data = bins(64)
        @test AL._rastergpu_direct_bins(data)
        @test length(data.tile_counts_dev) >= 65536
        initial = length(data.tile_faces_dev)
        @test initial <= 32 * length(data.tile_counts_dev)

        oblique = SVector(0.0, 0.6, 0.8)
        zenith = SVector(0.0, 0.0, 1.0)
        flux = AL.DirectionalFluxes([1], [100.0], [70.0])
        function check_projection(buffers, direction)
            turtle = AL.TurtleGrid([AL.TurtleSector(1, direction, 1.0, :sky)])
            cpu_sky = zeros(length(plates))
            gpu_sky = zero(cpu_sky)
            cpu = AL._compute_first_order(prepared, turtle, flux, options; sky_sum=cpu_sky).dense
            gpu = AL._compute_first_order_rastergpu(buffers, turtle, flux, options; sky_sum=gpu_sky).dense
            @test gpu.hits_per_node == cpu.hits_per_node
            @test gpu.projected_area_per_node ≈ cpu.projected_area_per_node rtol=2e-5
            @test gpu.incident_power.par ≈ cpu.incident_power.par rtol=2e-5
            @test gpu_sky ≈ cpu_sky rtol=2e-5
            @test gpu_sky[41] > 0 && gpu_sky[40] > 0
        end
        check_projection(data, oblique)
        enlarged = data.tile_faces_dev
        @test length(enlarged) > initial
        @test length(data.tile_unwrapped_i_dev) == length(enlarged)
        check_projection(data, zenith)
        check_projection(data, oblique)
        @test data.tile_faces_dev === enlarged

        # A failed direction must leave no stale hits or overflow flags.
        for (limited, reason) in ((bins(36), "tile_face_capacity=36"),
                                  (bins(64, 36), "max_hits_per_pixel=36"))
            @test_throws reason AL._rastergpu_project_direction!(limited, oblique, options)
            check_projection(limited, zenith)
        end
    end
end
