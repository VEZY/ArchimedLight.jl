@testitem "Raster boundaries and depth" tags=[:core, :fast, :raster_boundaries] begin
    AL = ArchimedLight
    diagonals = (((1, 2, 3), (3, 4, 1)), ((1, 2, 4), (2, 3, 4)))
    flat(x, y, w, h, z=1.0) = ((x, y, z), (x+w, y, z), (x+w, y+h, z), (x, y+h, z))

    # Capture every write before stack reduction, including duplicates at shared edges.
    record!(pixels, i, hit) = push!(pixels[i], hit)
    function rasterize(faces, plates...; toricity=true, origin=0.0, pitch=1.0)
        pixels = [AL.HitRecord[] for x in 1:8, y in 1:8]
        hits = zeros(Int, length(plates))
        mesh_area = zeros(length(plates))
        pixel_area = zeros(length(plates))
        scratch = AL.RasterScanlineScratch()
        for (node, plate) in enumerate(plates), (a, b, c) in faces
            AL._rasterize_triangle!(record!, pixels, hits, mesh_area, pixel_area, node, node,
                plate[a], plate[b], plate[c], (0.0, 0.0, 1.0), origin, origin, pitch, pitch,
                pitch^2, 8, 8, toricity, 1.0f0, scratch)
        end
        return pixels
    end

    @testset "Periodic translations preserve every pixel" begin
        for faces in diagonals
            ref = rasterize(faces, flat(6.75, 6.25, 4.0, 3.0))
            @test count(!isempty, ref) == 12
            @test sum(length, ref) == 12
            for (dx, dy) in ((0, -8), (-8, 0), (-8, -8))
                @test rasterize(faces, flat(6.75 + dx, 6.25 + dy, 4.0, 3.0)) == ref
            end

            # In Float32 the far boundary (0.9 - 0.1) / 0.1 falls just below 8.
            tile = rasterize(faces, flat(0.1, 0.1, 0.8, 0.8); origin=0.1, pitch=0.1)
            @test all(stack -> length(stack) == 1, tile)
        end
    end

    @testset "Only the outgoing edge owns a shared vertex" begin
        # At x=3 the incoming Float32 slope gives y just below 1. The outgoing
        # edge starts at exactly 1, so the first row must remain empty.
        quad = ((0.375, 4.0, 1.0), (3.0, 1.0, 1.0), (6.0, 1.0, 1.0), (6.0, 4.0, 1.0))
        pixels = rasterize(diagonals[1], quad)
        @test length.(pixels[4, :]) == [0, 1, 1, 1, 0, 0, 0, 0]
        @test pixels == rasterize(diagonals[2], quad)
    end

    @testset "A sloping leaf stays above a lower plane" begin
        # The leaf follows z=y. Its only covered row is j=2, sampled at y=j+1.
        leaf = ((1.75, 2.375, 2.375), (2.875, 2.375, 2.375),
            (2.875, 3.25, 3.25), (1.75, 3.25, 3.25))
        ground = flat(0.0, 0.0, 8.0, 8.0, 2.25)
        for faces in diagonals, toricity in (false, true)
            pixels = rasterize(faces, leaf, ground; toricity)
            @test sum(length, pixels) == 65
            stack = pixels[3, 3]
            AL._sort_hit_stack!(stack)
            @test stack == [(3.0, 1), (2.25, 2)]
        end
    end
end
