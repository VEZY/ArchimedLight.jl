@testitem "Finite CPU fronts preserve sorted sensor ties and all raster hits" tags = [:synthetic, :fast, :finite_projection] setup = [HelperModule] begin
    using StaticArrays: SVector
    AL = ArchimedLight
    plate(z, group="plant") = (x0=0.0, x1=1.0, y0=0.0, y1=1.0, z=z, group=group, type="plate")
    scene = HelperModule._synthetic_horizontal_scene([
        plate(0.0), plate(0.25, "sensor"),
        plate(0.5, "sensor"), plate(0.5), plate(0.5, "sensor"), plate(0.5),
        plate(0.75, "sensor"),
    ])
    zenith = SVector(0.0, 0.0, 1.0)
    turtle = AL.TurtleGrid([
        AL.TurtleSector(1, zenith, 0.5, :sky),
        AL.TurtleSector(2, SVector(0.6, 0.0, 0.8), 0.5, :sky),
        AL.TurtleSector(3, SVector(1.0, 0.0, 0.0), 0.0, :sky),
        AL.TurtleSector(4, zenith, 1.0, :sun),
    ])

    for sensors in (true, false), area_ratio in (true, false)
        models = sensors ? HelperModule._virtual_sensor_models() : HelperModule._default_synthetic_models()
        options = AL.LightOptions(toricity=false, scattering=false, pixel_size=0.037,
            area_ratio=area_ratio, include_sky_fraction=true)
        prepared = AL._prepare_interception_data(scene, models, options)
        expected = map(turtle.sectors) do sector
            d = sector.direction
            projection = AL._prepared_direction_projection(prepared, d, options)
            visible = AL._first_order_visible_area(prepared, projection, d, options, nothing)
            (; visible, hits=projection.node_hits)
        end

        # At zenith, the first real surface at 0.5 displaces the lower one.
        # A coplanar sensor is visible only if it preceded that winner. With
        # the wildcard model all plates are real and only the highest wins.
        @test all(>(0), expected[1].hits)
        @test findall(>(0), expected[1].visible) == (sensors ? [3, 4, 7] : [7])
        @test all(iszero, expected[3].hits)
        @test expected[4] == expected[1]

        for workers in (1, 3)
            actual = AL._cpu_fast_sectors(prepared, turtle, options, workers)
            @test actual !== nothing
            actual === nothing && continue
            @test length(actual) == length(expected)
            for (got, want) in zip(actual, expected)
                @test got.hits == want.hits
                @test isequal(got.visible, want.visible)
            end
        end
    end
end

@testitem "Finite CPU fronts defer unsupported configurations to the full projector" tags = [:synthetic, :fast, :finite_projection] setup = [HelperModule] begin
    using StaticArrays: SVector
    AL = ArchimedLight
    scene = HelperModule._synthetic_horizontal_scene([
        (x0=0.0, x1=1.0, y0=0.0, y1=1.0, z=0.0),
        (x0=0.0, x1=1.0, y0=0.0, y1=1.0, z=1.0),
    ])
    d = SVector(0.0, 0.0, 1.0)
    turtle = AL.TurtleGrid([AL.TurtleSector(1, d, 1.0, :sun)])
    options = HelperModule._synthetic_options(toricity=false, pixel_size=0.05)
    models = HelperModule._default_synthetic_models(transparency=0.25)
    transmitting = AL._prepare_interception_data(scene, models, options)
    @test AL._cpu_fast_sectors(transmitting, turtle, options, 1) === nothing
    projection = AL._prepared_direction_projection(transmitting, d, options)
    @test AL._first_order_visible_area(transmitting, projection, d, options, nothing) ≈ [0.0, 0.75]

    prepared = AL._prepare_interception_data(scene, HelperModule._default_synthetic_models(), options)
    @test AL._cpu_fast_sectors(prepared, turtle, options, 1) !== nothing
    @test AL._cpu_fast_sectors(prepared, turtle, options, 0) === nothing
    # A 10,000 by 10,000 pixel canvas must request the sparse fallback before
    # allocating the front. It cannot consume a partially computed result.
    fine = AL.LightOptions(options; pixel_size=0.0001)
    @test AL._cpu_fast_sectors(prepared, turtle, fine, 1) === nothing
    for unsupported in (
        AL.LightOptions(options; toricity=true),
        AL.LightOptions(options; scattering=true),
        AL.LightOptions(options; cache_radiation=true),
        AL.LightOptions(options; cache_pixel_table=true),
        AL.LightOptions(options; debug_drop_leading_hit=(node_id=1, x=0, y=0)),
    )
        @test AL._cpu_fast_sectors(prepared, turtle, unsupported, 1) === nothing
    end
end
