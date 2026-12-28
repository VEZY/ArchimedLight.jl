@testitem "Finite projection preserves square ground footprints" tags = [:synthetic, :fast, :finite_projection] setup = [HelperModule] begin
    using LinearAlgebra: dot, norm, cross
    using StaticArrays: SVector
    AL = ArchimedLight
    scene = HelperModule._synthetic_horizontal_scene([
        (x0=0.0, x1=1.0, y0=0.0, y1=1.0, z=0.0),
        (x0=0.0, x1=1.0, y0=0.0, y1=1.0, z=1.0),
    ])
    options = HelperModule._synthetic_options(toricity=false, pixel_size=0.025)
    geometry = AL._prepare_interception_data(scene, HelperModule._default_synthetic_models(), options).geometry
    @test geometry.projection_workspace !== nothing
    for elevation in (2.0, 10.0, 45.0, 90.0), azimuth in (0.0, 37.0, 163.0)
        d = SVector(cosd(elevation) * sind(azimuth), cosd(elevation) * cosd(azimuth), sind(elevation))
        frame = AL._perpendicular_projection_frame!(geometry.projection_workspace,
            geometry.vertices, d, options.pixel_size)
        q = frame.vertices
        # Recover the actual frame from transformed world unit steps. Then
        # intersect its pixel corners with z=0 along the original ray direction.
        ex, ey, ez = q[2] - q[1], q[4] - q[1], q[5] - q[1]
        u = SVector(ex[1], ey[1], ez[1])
        v = SVector(ex[2], ey[2], ez[2])
        ground_point = (x, y) -> let a = x * u + y * v
            a - (a[3] / d[3]) * d
        end
        px, py = frame.plotbox.pix_x, frame.plotbox.pix_y
        corners = (ground_point(0.0, 0.0), ground_point(px, 0.0),
            ground_point(px, py), ground_point(0.0, py))
        sides = ntuple(i -> corners[mod1(i + 1, 4)] - corners[i], 4)
        @test all(side -> isapprox(norm(side), options.pixel_size; atol=2e-13), sides)
        @test abs(dot(sides[1], sides[2])) < 1e-14
        @test isapprox(norm(cross(sides[1], sides[2])), options.pixel_size^2; atol=1e-14)
        @test isapprox(frame.plotbox.pixel_area * frame.area_scale, options.pixel_size^2; atol=1e-15)
        @test frame.direction == SVector(0.0, 0.0, 1.0)
    end
    @test AL._perpendicular_projection_frame!(geometry.projection_workspace,
        geometry.vertices, SVector(1.0, 0.0, 0.0), options.pixel_size) === nothing
    toric = AL._prepare_interception_data(scene, HelperModule._default_synthetic_models(),
        AL.LightOptions(options; toricity=true)).geometry
    @test toric.projection_workspace === nothing
end

@testitem "Finite projection illuminates elevated geometry outside plot bounds" tags = [:synthetic, :fast, :finite_projection] setup = [HelperModule] begin
    AL = ArchimedLight
    options = HelperModule._synthetic_options(toricity=false, pixel_size=0.02)
    models = HelperModule._default_synthetic_models()
    for elevation in (2.0, 10.0, 45.0, 90.0)
        sky = AL.SkyState(270.0, elevation, 100.0, 70.0, 1.0, 0.0)
        powers = Float64[]
        for (x, y, z) in ((0.0, 0.0, 4.0), (17.0, -9.0, 7.0))
            scene = HelperModule._synthetic_horizontal_scene([
                (x0=x, x1=x + 1, y0=y, y1=y + 1, z=z),
            ])
            original_vertices = copy(HelperModule.GeometryBasics.coordinates(scene.merged_mesh))
            original_face2node = copy(scene.face2node)
            # Neither this tight domain nor a much wider one may crop a finite plate.
            for bounds in ((x + 0.2, y + 0.2, x + 0.8, y + 0.8), (-200.0, -200.0, 200.0, 200.0))
                scene.scene_xy_bounds = bounds
                run = HelperModule._run_direct(scene, sky, options; models)
                push!(powers, run.first.incident_power.par[1])
                @test isapprox(run.first.projected_area_per_node[1], 1.0; atol=2e-6)
                @test isapprox(run.first.incident_power.par[1], 100.0; atol=2e-4)
                @test isapprox(run.first.incident_power.nir[1], 70.0; atol=2e-4)
                @test scene.scene_xy_bounds == bounds
                @test HelperModule.GeometryBasics.coordinates(scene.merged_mesh) == original_vertices
                @test scene.face2node == original_face2node
            end
        end
        @test maximum(powers) - minimum(powers) < 2e-4
    end
end

@testitem "Finite oblique projection retains area and partial shade" tags = [:synthetic, :fast, :finite_projection] setup = [HelperModule] begin
    using StaticArrays: SVector
    AL = ArchimedLight
    options = HelperModule._synthetic_options(toricity=false, pixel_size=0.01)
    models = HelperModule._default_synthetic_models()
    for elevation in (2.0, 10.0, 45.0)
        direction = SVector(cosd(elevation), 0.0, sind(elevation))
        turtle = AL.TurtleGrid([AL.TurtleSector(1, direction, 1.0, :sun)])
        fluxes = AL.DirectionalFluxes([1], [100.0], [60.0])
        # At height tan(elevation), the ray shift is exactly one metre. The
        # upper half-width plate therefore shadows exactly half the lower plate.
        scene = HelperModule._synthetic_horizontal_scene([
            (x0=1.0, x1=1.5, y0=0.0, y1=1.0, z=tand(elevation)),
            (x0=0.0, x1=1.0, y0=0.0, y1=1.0, z=0.0),
        ])
        scene.scene_xy_bounds = (0.25, 0.25, 0.75, 0.75)
        first = AL.compute_first_order(scene, models, turtle, fluxes, options)
        @test isapprox(first.incident_power.par[1], 50.0; atol=0.01)
        # The shade boundary is one metre long. Permit one ground-pixel strip
        # of displacement, with 10% allowance for the area-ratio normalization.
        boundary_area_error = 1.1 * options.pixel_size * 1.0
        @test isapprox(first.incident_power.par[2], 50.0; atol=100 * boundary_area_error)
        @test isapprox(first.incident_power.nir[2], 30.0; atol=60 * boundary_area_error)

        vertical = HelperModule._synthetic_quad_scene([
            (p1=(0.0, 0.0, 0.0), p2=(0.0, 1.0, 0.0),
                p3=(0.0, 1.0, 1.0), p4=(0.0, 0.0, 1.0)),
        ])
        # A vertical square has horizontal-equivalent area cot(elevation).
        # This independently checks normal-plane area conversion at low sun.
        tilted = AL.compute_first_order(vertical, models, turtle, fluxes,
            AL.LightOptions(options; pixel_size=0.04, area_ratio=true))
        @test isapprox(tilted.projected_area_per_node[1], cotd(elevation); rtol=2e-6)
        @test isapprox(tilted.incident_power.par[1], 100 * cotd(elevation); rtol=2e-6)

        # Without weighting the metre-wide plate spans 25 whole columns.
        # The last row can change its projected area by at most 1 m × 0.04 m.
        sampled = AL.compute_first_order(vertical, models, turtle, fluxes,
            AL.LightOptions(options; pixel_size=0.04, area_ratio=false))
        @test abs(sampled.projected_area_per_node[1] - cotd(elevation)) <= 0.04
        @test sampled.incident_power.par[1] ≈ 100 * sampled.projected_area_per_node[1]

        isolated = HelperModule._synthetic_horizontal_scene([
            (x0=0.0, x1=1.0, y0=0.0, y1=1.0, z=4.0),
        ])
        uncorrected = AL.compute_first_order(isolated, models, turtle, fluxes,
            AL.LightOptions(options; area_ratio=false))
        # Without correction, raster edge error is allowed; the physical area
        # must still be ground-equivalent rather than foreshortened by s_z.
        @test isapprox(uncorrected.incident_power.par[1], 100.0; rtol=0.03)
    end
    horizontal = AL.TurtleGrid([AL.TurtleSector(1, SVector(1.0, 0.0, 0.0), 1.0, :sun)])
    scene = HelperModule._synthetic_horizontal_scene([
        (x0=0.0, x1=1.0, y0=0.0, y1=1.0, z=2.0),
    ])
    zero = AL.compute_first_order(scene, models, horizontal, AL.DirectionalFluxes([1], [100.0], [60.0]), options)
    @test all(iszero, values(zero.incident_power.par))
    @test all(iszero, values(zero.hits_per_node))
end

@testitem "Finite projection cache separates exact requested pixel spacings" tags = [:synthetic, :fast, :finite_projection, :cache_pixel_table] setup = [HelperModule] begin
    using StaticArrays: SVector
    AL = ArchimedLight
    scene = HelperModule._synthetic_horizontal_scene([
        (x0=0.0, x1=1.0, y0=0.0, y1=1.0, z=3.0),
    ])
    models = HelperModule._default_synthetic_models()
    options = AL.LightOptions(toricity=false, pixel_size=0.1001, cache_pixel_table=true)
    other_options = AL.LightOptions(options; pixel_size=0.1002)
    a = AL._prepare_interception_data(scene, models, options)
    b = AL._prepare_interception_data(scene, models, other_options)
    # These requests fit the same legacy world-XY grid but different finite grids.
    @test a.geometry.plotbox == b.geometry.plotbox
    @test a.cache_ctx.scene_key != b.cache_ctx.scene_key
    direction = SVector(cosd(10.0), 0.0, sind(10.0))
    mktempdir() do cache_dir
        for (prepared, opts) in ((a, options), (b, other_options)), upper_hit in (false, true)
            geometry = prepared.geometry
            context = AL.ProjectionCacheContext(cache_dir, prepared.cache_ctx.scene_key)
            reference = AL._direction_projection_cached(geometry, direction, opts, nothing; upper_hit)
            raw = AL._direction_projection_cached(geometry.vertices, geometry.faces,
                geometry.face2node, direction, opts, geometry.plotbox, nothing; upper_hit)
            @test AL._dense_projection_hits(raw, geometry) == AL._dense_projection_hits(reference, geometry)
            for _ in 1:2 # first write, then load the serialized materialized table
                cached = AL._direction_projection_cached(geometry, direction, opts, context; upper_hit)
                @test AL._dense_projection_hits(cached, geometry) == AL._dense_projection_hits(reference, geometry)
                visible = projection -> AL._visible_area_from_projection_dense(projection, opts,
                    geometry.plotbox, prepared.virtual_node_mask,
                    prepared.node_transparency_by_index, geometry)
                @test visible(cached) ≈ visible(reference)
            end
            @test isfile(AL._projection_cache_path(context, direction, upper_hit))
        end
        @test length(readdir(cache_dir)) == 4
    end
end

@testitem "Pixel cache isolates debug edits in either run order" tags = [:fast, :finite_projection, :cache_pixel_table] setup = [HelperModule] begin
    using StaticArrays: SVector
    AL = ArchimedLight
    scene = HelperModule._synthetic_horizontal_scene([
        (x0=0.0, x1=1.0, y0=0.0, y1=1.0, z=0.0),
    ])
    models = HelperModule._default_synthetic_models()
    direction = SVector(0.0, 0.0, 1.0)
    normal = AL.LightOptions(toricity=false, pixel_size=0.1, cache_pixel_table=true)
    debug(node_id, x, y) = AL.LightOptions(normal; debug_drop_leading_hit=(; node_id, x, y))
    edited = debug(1, 4, 4)
    function hits(options, dir)
        prepared = AL._prepare_interception_data(scene, models, options)
        ctx = AL.ProjectionCacheContext(dir, prepared.cache_ctx.scene_key)
        projection = AL._direction_projection_cached(prepared.geometry, direction, options, ctx)
        return projection.node_hits[1]
    end
    reference = mktempdir(dir -> hits(normal, dir))
    for edit_first in (false, true)
        mktempdir() do dir
            order = edit_first ? (edited, normal) : (normal, edited)
            for opts in (order..., order...)
                @test hits(opts, dir) == reference - (opts === edited)
            end
            @test hits(debug(2, 4, 4), dir) == reference
            @test hits(debug(1, 5, 4), dir) == reference - 1
            @test hits(debug(1, 4, 5), dir) == reference - 1
            @test length(readdir(dir)) == 5
        end
    end
end

@testitem "Sky fractions are bounded after area normalization" tags = [:fast, :sky_fraction] setup = [HelperModule] begin
    scene = HelperModule._synthetic_horizontal_scene([
        (x0=0.0, x1=2.0, y0=0.0, y1=1.0, z=0.0),
        (x0=0.0, x1=0.5, y0=0.0, y1=1.0, z=1.0),
        (x0=0.0, x1=1.0, y0=0.0, y1=1.0, z=2.0),
    ])
    # A visible area above 1 m² can still represent a partial view.
    visible = [1.5, 0.75, -eps()]
    fractions = ArchimedLight._sky_fraction_by_node(scene, [1, 2, 3], visible)
    @test fractions == Dict(1 => 0.75, 2 => 1.0, 3 => 0.0)
    @test visible == [1.5, 0.75, -eps()]
end

@testitem "Finite sky visibility remains geometric under zero forcing" tags = [:synthetic, :fast, :finite_projection, :sky_fraction] setup = [HelperModule] begin
    AL = ArchimedLight
    scene = HelperModule._synthetic_horizontal_scene([
        (x0=0.0, x1=1.0, y0=0.0, y1=1.0, z=5.0),
    ])
    scene.scene_xy_bounds = (0.4, 0.4, 0.6, 0.6)
    sky = AL.SkyState(180.0, 2.0, 0.0, 0.0, 0.0, 0.0)
    for cache_radiation in (false, true)
        # Isolate the angular quadrature from pixel discretization at oblique angles.
        options = AL.LightOptions(toricity=false, pixel_size=0.05, turtle_sectors=6, area_ratio=true,
            all_in_turtle=true, include_sky_fraction=true, cache_radiation=cache_radiation)
        simulation = AL.LightSimulation(scene, HelperModule._default_synthetic_models(); options)
        step = AL.run_light(simulation, sky; step_duration_seconds=1.0)
        @test all(iszero, values(step.first_order.incident_power.par))
        @test all(iszero, values(step.first_order.incident_power.nir))
        raw = sum(2 * sector.weight * sector.direction[3] for sector in step.turtle.sectors)
        @test raw > 1.0
        @test step.sky_fraction[1] == 1.0
    end
end

@testitem "Isotropic longwave sky view uses opaque geometry and solid angles" tags = [:synthetic, :fast, :sky_fraction] setup = [HelperModule] begin
    AL = ArchimedLight
    H = HelperModule
    models = H._default_synthetic_models()
    translucent = H._default_synthetic_models(; transparency=0.8)
    sky = AL.SkyState(180.0, 60.0, 100.0, 50.0, 0.5, 0.5)
    horizontal = (p1=(0.0, 0.0, 0.0), p2=(1.0, 0.0, 0.0),
        p3=(1.0, 1.0, 0.0), p4=(0.0, 1.0, 0.0), group="leaf")
    tilted = merge(horizontal, (p2=(0.5, 0.0, sqrt(3) / 2), p3=(0.5, 1.0, sqrt(3) / 2)))
    upper = merge(horizontal, (p1=(0.0, 0.0, 0.1), p2=(1.0, 0.0, 0.1),
        p3=(1.0, 1.0, 0.1), p4=(0.0, 1.0, 0.1)))

    solve(scene, models, options) = AL.run_light(AL.LightSimulation(scene, models; options), sky;
        step_duration_seconds=1.0)
    for toricity in (false, true), cache_radiation in (false, true)
        options = AL.LightOptions(; toricity, cache_radiation, pixel_size=0.05,
            turtle_sectors=61, scattering=false, include_sky_fraction=true)
        for (quad, normal) in ((horizontal, (0.0, 0.0, 1.0)), (tilted, (-sqrt(3) / 2, 0.0, 0.5)))
            scene = H._synthetic_quad_scene([quad])
            scene.scene_xy_bounds = (-3.0, -3.0, 4.0, 4.0)
            step = solve(scene, models, options)
            expected = sum(2 * s.weight * abs(sum(normal .* s.direction))
                for s in step.turtle.sectors if s.source == :sky)
            @test step.sky_fraction[1] ≈ min(expected, 1.0) atol=0.02
            @test step.sky_fraction[1] ≈ 1.0 atol=0.04
        end
        scene = H._synthetic_quad_scene([horizontal, upper])
        zenith = AL.LightOptions(options; turtle_sectors=1)
        opaque_step = solve(scene, models, zenith)
        translucent_step = solve(scene, translucent, zenith)
        disabled_step = solve(scene, translucent, AL.LightOptions(zenith; include_sky_fraction=false))
        @test translucent_step.sky_fraction == opaque_step.sky_fraction
        @test opaque_step.sky_fraction[1] == 0.0
        @test opaque_step.sky_fraction[2] == 1.0
        @test disabled_step.sky_fraction === nothing
        @test disabled_step.first_order.incident_power.par == translucent_step.first_order.incident_power.par
        @test disabled_step.first_order.incident_power.nir == translucent_step.first_order.incident_power.nir
    end
end

@testitem "YAML output requests opt in to longwave sky view" tags = [:fast, :sky_fraction] begin
    for block in ("component_variables", "opf_variables"), enabled in (false, true)
        mktemp() do path, io
            write(io, "$(block):\n  sky_fraction: $(enabled)\n")
            close(io)
            @test ArchimedLight.read_options(path).include_sky_fraction == enabled
        end
    end
end

@testitem "Raster storage preserves stable ties, duplicates and clipped counts" tags=[:core, :fast, :finite_projection] begin
    AL = ArchimedLight
    direction = (0.0, 0.0, 1.0)
    # Rasterize the same triangle repeatedly, including an equal-depth duplicate
    # from node 3. These hits participate in native scattering stack traversal.
    surfaces = ((2, 1.0), (3, 2.0), (1, 2.0), (3, 2.0))
    function rasterize(upper_hit, with_scratch, unit_scale; x=0.0, toricity=false)
        hits = upper_hit ? AL.DenseUpperPixelHits(16) : AL.DensePixelHits(AL.SmallHitStack, 16)
        node_hits = zeros(Int, 3)
        mesh_area = zeros(3)
        pixels_area = zeros(3)
        scratch = AL.RasterScanlineScratch()
        for (node, z) in surfaces
            args = (hits, node_hits, mesh_area, pixels_area, node, node,
                (x, 0.0, z), (x + 1.0, 0.0, z), (x, 1.0, z), direction,
                0.0, 0.0, 0.25, 0.25, 0.0625, 4, 4, toricity,
                upper_hit, unit_scale, AL.SmallHitStack)
            if with_scratch
                AL._project_triangle!(args..., scratch)
            else
                AL._project_triangle!(args...)
            end
        end
        # Materialize sorted stacks before comparing different storage policies.
        stacks = Dict{Int,Vector{AL.HitRecord}}()
        for pixel in 1:16
            stack = get(hits, pixel, nothing)
            stack === nothing && continue
            AL._sort_hit_stack!(stack)
            stacks[pixel] = collect(stack)
        end
        return (; stacks, node_hits, mesh_area, pixels_area)
    end

    for with_scratch in (false, true), unit_scale in (1.0f0, 100.0f0)
        all_hits = rasterize(false, with_scratch, unit_scale)
        top_hits = rasterize(true, with_scratch, unit_scale)
        @test length(all_hits.stacks) == length(top_hits.stacks) == 10
        @test all(stack -> stack == [(2.0, 3), (2.0, 1), (2.0, 3), (1.0, 2)],
            values(all_hits.stacks))
        @test all(stack -> stack == [(2.0, 3)], values(top_hits.stacks))
        @test all_hits.node_hits == top_hits.node_hits == [10, 10, 20]
        @test all_hits.mesh_area == top_hits.mesh_area == [0.5, 0.5, 1.0]
        @test all_hits.pixels_area == top_hits.pixels_area == [0.625, 0.625, 1.25]
    end

    # The part outside a finite plot is discarded, while the periodic plot wraps
    # it. Area-ratio denominators still count the complete projected triangle.
    for upper_hit in (false, true), with_scratch in (false, true)
        finite = rasterize(upper_hit, with_scratch, 1.0f0; x=0.75)
        periodic = rasterize(upper_hit, with_scratch, 1.0f0; x=0.75, toricity=true)
        @test length(finite.stacks) == 4
        @test length(periodic.stacks) == 10
        @test finite.node_hits == [4, 4, 8]
        @test periodic.node_hits == [10, 10, 20]
        @test finite.mesh_area == periodic.mesh_area == [0.5, 0.5, 1.0]
        @test finite.pixels_area == periodic.pixels_area == [0.625, 0.625, 1.25]
    end
end

@testitem "Finite raster reuses only the current direction's hits" tags = [:fast, :finite_projection, :hit_workspace] setup = [HelperModule] begin
    using StaticArrays: SVector
    AL = ArchimedLight
    # Deep stacks with tied heights exercise stable ordering and duplicate hits.
    scene = HelperModule._synthetic_horizontal_scene([
        (x0=0., x1=1., y0=0., y1=1., z=Float64(i % 5), object_id=i) for i in 1:40
    ])
    models = HelperModule._default_synthetic_models()
    options = AL.LightOptions(toricity=false, pixel_size=0.1, scattering=true)
    prepared = AL._prepare_interception_data(scene, models, options)
    g = prepared.geometry
    direction = SVector(0., 0., 1.)
    work = AL._raster_hit_workspace(prepared, options, nothing)
    @test work !== nothing
    @test AL._raster_hit_workspace(prepared, options, :ground) === nothing
    for opts in (AL.LightOptions(options; toricity=true), AL.LightOptions(options; scattering=false),
        AL.LightOptions(options; cache_pixel_table=true),
        AL.LightOptions(options; pixel_hit_stack_mode=AL.SmallPixelHitStack),
        AL.LightOptions(options; pixel_hit_stack_mode=AL.VectorPixelHitStack),
        AL.LightOptions(options; debug_drop_leading_hit=(node_id=1, x=4, y=4)))
        @test AL._raster_hit_workspace(AL._prepare_interception_data(scene, models, opts), opts, nothing) === nothing
    end

    too_large = (; nx=typemax(Int), ny=2)
    @test_throws OverflowError AL._direction_projection_prepared(g.vertices, g.faces,
        g.face2node_index, g.node_ids, direction, options, too_large; workspace=work)
    # Alternate dense, sparse and empty frames, then return to the first size.
    # The oversized grid must switch to an index of touched pixels only.
    for (nx, ny, x) in ((301, 1000, 0.), (1001, 501, -2.), (19, 11, 5.), (10000, 10000, 0.), (301, 1000, 0.))
        box = (; nx, ny, origin_x=x, origin_y=0., pix_x=0.1, pix_y=0.1, pixel_area=0.01)
        result = AL._direction_projection_prepared(g.vertices, g.faces, g.face2node_index,
            g.node_ids, direction, options, box; workspace=work)
        ref = AL._direction_projection_materialized(g.vertices, g.faces, g.face2node,
            g.face2node_index, g.node_ids, direction, options, box; dense_pixel_hits=false)
        @test result.pixel_hits === work
        if nx == 10000
            @test isempty(work.pages)
            @test length(work.sparse_slots) == length(ref.pixel_hits)
        else
            @test isempty(work.sparse_slots)
            @test length(work.builder.counts) <= AL._HIT_PAGE_SIZE * length(ref.pixel_hits)
        end
        @test AL._dense_projection_hits(ref, g) == result.node_hits
        @test count(!isempty, values(result.pixel_hits)) == length(ref.pixel_hits)
        @test isempty(ref.pixel_hits) == (x == 5.)
        for (i, refstack) in ref.pixel_hits
            stack = get(result.pixel_hits, i, nothing)
            AL._sort_hit_stack!(stack)
            AL._sort_hit_stack!(refstack)
            @test collect(stack) == [(height, g.node_index[node]) for (height, node) in refstack]
        end
    end
end
