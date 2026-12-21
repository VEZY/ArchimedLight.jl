# Shared by the CPU, Metal and CUDA KernelAbstractions suites.
function test_compact_edges(device)
    @testset "Compact dense scattering counts" begin
        AL, KA = ArchimedLight, KernelAbstractions
        # A nonmultiple of the workgroup size exercises the final partial group.
        ids = collect(3:3:(3 * 257))
        counts = zeros(Int32, length(ids)^2)
        counts[1:503:end] .= Int32.(1:cld(length(counts), 503))
        counts[end] = typemax(Int32)
        active = findall(!iszero, counts)
        host = fill(Int32(-1), length(counts))
        dense = KA.allocate(device, Int32, length(counts))
        packed = KA.allocate(device, Int32, 1 + 2 * length(active))
        copyto!(dense, counts)
        compact!(buffer) = AL._rastergpu_read_compact_edges!(host, dense, buffer, device, 128)
        expected = AL._merge_dense_edge_counts!(Dict{UInt64,Int}(), counts, ids)
        for _ in 1:2
            # Repeated reads must reset the counter without a new projection.
            n = compact!(packed)
            @test n == length(active)
            @test host[2*n+1] == -1
            actual = Dict{UInt64,Int}()
            for i in 1:n
                AL._merge_dense_edge!(actual, ids, Int(host[2*i-1]), Int(host[2*i]))
            end
            @test actual == expected
        end

        # Too little scratch or too many records selects the intact matrix.
        @test isnothing(compact!(KA.allocate(device, Int32, 2)))
        @test isnothing(compact!(KA.allocate(device, Int32, length(packed) - 1)))
        @test copyto!(host, dense) == counts
        fill!(counts, Int32(1))
        copyto!(dense, counts)
        @test isnothing(compact!(KA.allocate(device, Int32, 2 * length(counts) + 1)))
        @test copyto!(host, dense) == counts

        fill!(counts, Int32(0))
        copyto!(dense, counts)
        @test compact!(packed) == 0
    end

    @testset "Reduced scattering orders retain the strict Float64 stop test" begin
        AL, KA = ArchimedLight, KernelAbstractions
        n = 257
        lanes = cld(n, AL._SCATTERING_REDUCTION_WIDTH)
        added = KA.allocate(device, Float32, n)
        order = KA.allocate(device, Float32, n)
        previous = KA.allocate(device, Float32, n)
        partials = zeros(Float32, lanes)
        scratch = zeros(Float32, n)
        values = zeros(Float32, n)
        values[1] = 1
        values[end] = 0.5
        # The same Float32 lane contains a contribution below the ulp at 1.
        values[1 + lanes] = 2.0f0^-26
        total = sum(Float64, values)
        copyto!(order, values)
        accumulate = AL._scattering_accumulate_added_kernel!(device, 128)
        for it in 1:2
            accumulate(added, order, previous, it == 1, lanes, n; ndrange=lanes)
            KA.synchronize(device)
            copyto!(partials, 1, previous, 1, lanes)
            @test copyto!(scratch, added) == it .* values
            # A partial sum alone would round the tiny contribution away.
            for threshold in (0.25, prevfloat(total), total, nextfloat(total), 2.0)
                @test AL._scattering_order_converged!(partials, scratch, order, threshold) ==
                    (total < threshold)
            end
        end
        values[1] = -1
        copyto!(order, values)
        accumulate(added, order, previous, true, lanes, n; ndrange=lanes)
        KA.synchronize(device)
        copyto!(partials, 1, previous, 1, lanes)
        @test AL._scattering_order_converged!(partials, scratch, order, 0.0)
        @test scratch == values
    end

    @testset "Lamp contacts, observers and back-facing ground" begin
        AL, KA = ArchimedLight, KernelAbstractions
        tol = 16f0 * eps(Float32)
        for (a, b) in ((0f0, tol), (tol, -eps(tol)/4), (-tol, eps(tol)/4),
                       (1f0, 1f0 + tol), (1f0, nextfloat(1f0 + tol)))
            @test AL._rastergpu_same_emitter_depth(a, b) == AL._same_emitter_origin_depth(a, b)
        end
        # The first ray hits two coplanar triangles of a single source and
        # observer. The second stops at the back of a slope. The last three
        # originate from a second lamp, including a ray with no receiver.
        front, back = AL._GROUND_FRONT | UInt32(3), AL._GROUND_BACK | UInt32(3)
        nodes = UInt32[1,1,2,2,front,4, 1,back,4,0,0,0, 5,2,4,0,0,0,
                       5,0,0,0,0,0, 5,2,2,front,0,0]
        heights = Float32[5,5,4,4,3,2, 5,4,3,0,0,0, 5,4,3,0,0,0,
                          5,0,0,0,0,0, 5,4,3,2,0,0]
        upload(v) = copyto!(KA.allocate(device, eltype(v), length(v)), v)
        ids = [13, 27, 38, 42, 59]
        virtual = Bool[false, true, false, false, false]
        prepared = (geometry=(node_ids=ids,), virtual_node_mask=virtual,
                    emitter_node_mask=Bool[true, false, false, false, true])
        base = (; prepared, backend=device, workgroupsize=64, opaque=true,
            active_plotbox=(nx=5, ny=1), max_hits_per_pixel=6,
            nodes_dev=upload(nodes), heights_dev=upload(heights),
            counts_dev=upload(Int32[6,3,3,1,4]), virtual_node_mask_dev=upload(virtual))
        info = AL._rastergpu_emitter_info(prepared, device)
        # Reuse the same tile buffer on repeated calls. Force the full-stack
        # fallback by removing exactly one bin from the histogram.
        for capacity in (12, 11)
            data = (; base..., tile_faces_dev=KA.allocate(device, Int32, capacity),
                counts_host=Int32[], nodes_host=UInt32[], heights_host=Float32[])
            for _ in 1:2
                received, observed, total = Dict{UInt64,Int}(), Dict{UInt64,Int}(), Dict{Int,Int}()
                AL._accumulate_rastergpu_emitter_counts!(received, observed, total, data, info)
                key = AL._pack_emitter_edge
                @test received == Dict(key(38,13)=>1, key(42,59)=>1, key(38,59)=>1)
                @test observed == Dict(key(27,13)=>1, key(27,59)=>3)
                @test total == Dict(13=>2, 59=>3)
                @test isempty(data.nodes_host) == (capacity == 12)
                @test isempty(data.heights_host) == (capacity == 12)
            end
        end
    end
end
