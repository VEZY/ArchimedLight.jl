# Shared by the CPU, Metal and CUDA KernelAbstractions suites.
function test_raster_boundaries(device)
    AL, PG, GB = ArchimedLight, ArchimedLight.PlantGeom, ArchimedLight.GeometryBasics
    # The 8 × 8 scene in raster-boundaries-test.jl, scaled to one square metre.
    # The entire leaf (z=y) lies above the plane at z=2.25 pixels.
    quad(corners) = GB.Mesh(GB.Point{3,Float64}[p ./ 8 for p in corners],
        GB.TriangleFace{Int}[(1, 2, 3), (1, 3, 4)])
    leaf = quad(((1.75, 2.375, 2.375), (2.875, 2.375, 2.375),
        (2.875, 3.25, 3.25), (1.75, 3.25, 3.25)))
    ground = quad(((0, 0, 2.25), (8, 0, 2.25), (8, 8, 2.25), (0, 8, 2.25)))
    scene = PG.make_scene(domain=(0., 0., 1., 1.)) do b
        PG.add_object!(b, leaf; group="plot", type="Leaf", id=1)
        PG.add_object!(b, ground; group="plot", type="Ground", id=2)
    end
    areas = PG.node_areas(scene)
    upper = only(i for (i, a) in areas if a < 0.5)
    lower = only(i for (i, a) in areas if a > 0.5)
    black = AL.translucent(par=0., nir=0.)
    models = AL.models_for("plot" => ("Leaf" => black, "Ground" => black))
    grid = AL.TurtleGrid([AL.TurtleSector(1, (0., 0., 1.), 1., :sky)])
    flux = AL.DirectionalFluxes([1], [64.], [0.]) # 1 W per pixel
    backend = AL.RasterGPUBackend(; backend=device, tile_size=2, max_hits_per_pixel=8)

    @testset "Sloping leaf with first-hit and full-stack projection" begin
        for toricity in (false, true), area_ratio in (false, true), scattering in (false, true)
            opts = AL.LightOptions(; pixel_size=0.125, turtle_sectors=1, toricity, area_ratio, scattering)
            cpu = AL.compute_first_order(scene, models, grid, flux, opts; backend=:raster_cpu)
            gpu = AL.compute_first_order(scene, models, grid, flux, opts; backend)
            # One pixel belongs to the leaf. Its projected footprint is 9/8 × 7/8 pixels.
            @test cpu.incident_power.par[upper] ≈ (area_ratio ? 63/64 : 1.)
            @test cpu.incident_power.par[lower] ≈ 63.
            @test gpu.hits_per_node == cpu.hits_per_node
            for id in (upper, lower)
                @test gpu.incident_power.par[id] ≈ cpu.incident_power.par[id] atol=1e-5
            end
        end
    end

    @testset "No light leaks at a periodic seam" begin
        # Both plates span a whole period. The upper one straddles the y origin.
        # Rounding its first row towards zero used to expose a strip of ground.
        top = quad(((0, -4, 4), (8, -4, 4), (8, 4, 4), (0, 4, 4)))
        plates = PG.make_scene(domain=(0., 0., 1., 1.)) do b
            PG.add_object!(b, top; group="plot", type="Leaf", id=1)
            PG.add_object!(b, ground; group="plot", type="Ground", id=2)
        end
        _, types = AL._scene_group_type_maps(plates, keys(PG.node_areas(plates)))
        top_id = only(id for (id, type) in types if type == "Leaf")
        ground_id = only(id for (id, type) in types if type == "Ground")
        for scattering in (false, true), tile_size in (1, 2)
            opts = AL.LightOptions(; pixel_size=0.125, turtle_sectors=1, toricity=true, scattering)
            gpu_backend = AL.RasterGPUBackend(; backend=device, tile_size, max_hits_per_pixel=8)
            cpu = AL.compute_first_order(plates, models, grid, flux, opts; backend=:raster_cpu)
            gpu = AL.compute_first_order(plates, models, grid, flux, opts; backend=gpu_backend)
            @test cpu.incident_power.par[top_id] == 64.
            @test cpu.incident_power.par[ground_id] == 0.
            @test gpu.incident_power.par == cpu.incident_power.par
            @test gpu.hits_per_node == cpu.hits_per_node
        end
    end
end
