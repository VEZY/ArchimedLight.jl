# The same tests run on the KA CPU backend, Metal, and CUDA.
function test_radiation_cache_gpu(device)
    AL = ArchimedLight
    PG, GB = AL.PlantGeom, AL.GeometryBasics
    plate = GB.Mesh(
        GB.Point{3,Float64}[(0, 0, 0), (0.18, 0, 0), (0.18, 0.18, 0), (0, 0.18, 0)],
        GB.TriangleFace{Int}[(1, 2, 3), (1, 3, 4)],
    )
    scene = PG.make_scene(domain=(0., 0., 1., 1.)) do b
        PG.add_object!(b, plate; group="tree", id=1, type="Bud", at=(0.24, 0.18, 0.05))
        PG.add_object!(b, plate; group="tree", id=2, type="Leaf", at=(0.24, 0.25, 0.14))
        PG.add_object!(b, plate; group="tree", id=3, type="Ground", at=(0.24, 0.18, 0.0))
    end
    leaf = AL.translucent(par=0.15, nir=0.5, transparency=0.2)
    models(upper, lower) = AL.models_for("tree" => (
        "Leaf" => upper, "Bud" => AL.virtual_sensor(), "Ground" => lower,
    ))
    backend = AL.RasterGPUBackend(; backend=device, tile_face_capacity=16, max_hits_per_pixel=8)
    base = AL.LightOptions(; pixel_size=0.01, turtle_sectors=6, all_in_turtle=false,
        toricity=false, scattering=false, scattering_max_iter=2, cache_pixel_table=false,
        cache_radiation=true, include_sky_fraction=true)
    simulation(m, options; kwargs...) =
        AL.LightSimulation(scene, m; options, interception_backend=backend, kwargs...)
    function solve(sim, y; weight=0.75, nodes=(:Bud,), intensity=1.)
        sectors = [
            AL.TurtleSector(1, (0., 0., 1.), weight, :sky),
            AL.TurtleSector(2, (0.8, 0., 0.6), 1 - weight, :sky),
        ]
        y === nothing || push!(sectors, AL.TurtleSector(3, (0., y, 0.8), 0., :sun))
        ids = collect(eachindex(sectors))
        fluxes = AL.DirectionalFluxes(ids, intensity .* [20., 30., 50.][ids],
            intensity .* [10., 15., 80.][ids])
        ArchimedLight._run_light_prescribed(sim, AL.TurtleGrid(sectors), fluxes;
            step_duration_seconds=600., light_vector_nodes=nodes)
    end
    function compare_map(a, b)
        @test keys(a) == keys(b)
        @test all(isapprox(a[id], b[id]; atol=1e-5, rtol=1e-4) for id in keys(b))
    end
    function compare_step(a, b)
        @test a.first_order.hits_per_node == b.first_order.hits_per_node
        compare_map(a.light_vector, b.light_vector)
        compare_map(a.directional_par_power, b.directional_par_power)
        compare_map(a.sky_fraction, b.sky_fraction)
        for band in (:par, :nir)
            compare_map(getproperty(a.first_order.incident_power, band),
                        getproperty(b.first_order.incident_power, band))
            compare_map(getproperty(a.budget.absorbed_flux.total, band),
                        getproperty(b.budget.absorbed_flux.total, band))
        end
    end

    for (toricity, scattering, lower) in ((false, false, leaf), (true, true, leaf),
                                           (false, true, AL.opaque(par=0.2, nir=0.4)))
        @testset "GPU fixed sky and moving sun, periodic=$toricity, scattering=$scattering" begin
            opts = AL.LightOptions(base; toricity, scattering)
            m = models(leaf, lower)
            sim = simulation(m, opts)
            uncached = simulation(m, AL.LightOptions(opts; cache_radiation=false))
            cpu = AL.LightSimulation(scene, m; options=opts)
            # Zero flux on first use must not leave the visible areas empty.
            dark = solve(sim, nothing; intensity=0.)
            @test all(iszero, values(dark.light_vector))
            @test all(x -> 0.0 <= x <= 1.0, values(dark.sky_fraction))
            @test maximum(values(dark.sky_fraction)) == 1.0
            @test sim.cache.rastergpu_data.backend === device
            entry = only(values(sim.cache.entries))
            areas = entry.responses_cache.dense.projected_area_by_sector
            fixed = copy(areas[:, 1:2])
            @test size(areas) == (3, 3)
            @test maximum(fixed) > 0
            @test all(iszero, areas[:, 3])
            for y in (0.6, -0.6, -0.6, nothing, 0.6)
                step = solve(sim, y)
                compare_step(step, solve(uncached, y))
                compare_step(step, solve(cpu, y))
                @test only(values(sim.cache.entries)) === entry
                @test entry.responses_cache.dense.projected_area_by_sector === areas
                @test areas[:, 1:2] == fixed
                @test dark.sky_fraction == step.sky_fraction
                @test sim.cache.resident_bytes == AL._turtle_cache_entry_retained_bytes(entry)
                @test sim.cache.resident_bytes <= sim.cache.memory_limit_bytes
                @test isempty(uncached.cache.entries)
                if y === nothing
                    @test all(iszero, areas[:, 3])
                else
                    @test maximum(areas[:, 3]) > 0
                    # A returned grid must not mutate the cached sun slot.
                    step.turtle.sectors[3] = AL.TurtleSector(3, (0., -y, 0.8), 0., :sun)
                end
            end
            if scattering
                @test entry.scattering_graph !== nothing
                @test !isempty(AL._dense_scattering_graph(entry.scattering_graph).device_cache)
                @test AL.cache_summary(sim).cached_full_response_sector_count > 0
            end
            @test solve(sim, 0.6; nodes=nothing).light_vector === nothing
            compare_step(solve(sim, 0.6; intensity=2., nodes=:all),
                         solve(uncached, 0.6; intensity=2., nodes=:all))
            solve(sim, 0.6; weight=nextfloat(0.75))
            @test length(sim.cache.entries) == 2
            AL.update_scene!(sim, scene)
            @test sim.cache === nothing
            solve(sim, 0.6)
            @test only(values(sim.cache.entries)) !== entry
        end
    end

    @testset "Incremental sector storage and device cache rollback" begin
        sim = simulation(models(leaf, leaf), AL.LightOptions(base; scattering=true))
        solve(sim, nothing; intensity=0.)
        cache = sim.cache
        entry = only(values(cache.entries))
        graph = AL._cached_scattering_graph!(cache, entry)
        dense = AL._dense_scattering_graph(graph)
        @test dense.static === entry.responses_cache.scattering_topology.dense_static[]
        limit = cache.memory_limit_bytes
        store(i, band) = first(AL._ensure_sector_band_cache!(cache, entry, i, band))
        function check_bytes()
            @test cache.resident_bytes == entry.resident_bytes ==
                AL._summarysize_turtle_cache_entry_retained_bytes(entry)
            @test cache.resident_bytes <= cache.memory_limit_bytes
        end

        # A first upload that cannot fit must leave no device buffers behind.
        cache.memory_limit_bytes = cache.resident_bytes
        transient = store(1, "PAR")
        @test entry.par_added_per_sector[1] === nothing
        @test isempty(dense.static.device_cache) && isempty(dense.device_cache)
        check_bytes()
        cache.memory_limit_bytes = limit
        par = store(1, "PAR")
        @test par ≈ transient
        @test entry.par_added_per_sector[1] === par
        check_bytes()

        # A failed upload must not make an unaccounted buffer look like a hit
        # when the same graph is used again.
        @test_throws ErrorException AL._solve_with_device_snapshot(graph) do
            dense.device_cache[:incomplete] = zeros(3)
            error("simulated failure after upload")
        end
        @test !haskey(dense.device_cache, :incomplete)
        check_bytes()

        # Reusing PAR buffers needs exactly one new host vector.
        delta = Base.summarysize(par)
        cache.memory_limit_bytes = cache.resident_bytes + delta - 1
        store(2, "PAR")
        @test entry.par_added_per_sector[2] === nothing
        check_bytes()
        cache.memory_limit_bytes += 1
        second = store(2, "PAR")
        @test entry.par_added_per_sector[2] === second
        @test store(2, "PAR") === second
        @test cache.resident_bytes == cache.memory_limit_bytes
        check_bytes()

        # NIR also needs new coefficients. Keep the existing PAR buffers.
        saved = copy(dense.static.device_cache)
        cache.memory_limit_bytes += delta
        store(1, "NIR")
        @test entry.nir_added_per_sector[1] === nothing
        @test keys(dense.static.device_cache) == keys(saved)
        @test all(dense.static.device_cache[k] === v for (k, v) in saved)
        check_bytes()
        cache.memory_limit_bytes = limit
        store(1, "NIR")
        @test entry.nir_added_per_sector[1] !== nothing
        check_bytes()
    end

    @testset "Sector answers survive a transient device upload" begin
        opts = AL.LightOptions(base; scattering=true)
        reference = simulation(models(leaf, leaf), opts)
        expected = solve(reference, nothing)
        expected2 = solve(reference, nothing; intensity=2.)
        # Also test the ceiling at which PAR uploads alone would crowd
        # out both NIR answers if the bands were processed separately.
        par_only = simulation(models(leaf, leaf), opts)
        solve(par_only, nothing; intensity=0.)
        par_entry = only(values(par_only.cache.entries))
        for i in 1:2
            AL._ensure_sector_band_cache!(par_only.cache, par_entry, i, "PAR")
        end
        par_limit = par_only.cache.resident_bytes
        for budget in (:exact, :short, :par_only)
            sim = simulation(models(leaf, leaf), opts)
            solve(sim, nothing; intensity=0.)
            cache = sim.cache
            entry = only(values(cache.entries))
            graph = AL._cached_scattering_graph!(cache, entry)
            dense = AL._dense_scattering_graph(graph)
            before = cache.resident_bytes
            delta = Base.summarysize(zeros(Float64, length(graph.node_ids)))
            shortfall = budget == :short ? 1 : 0
            @test par_limit > before + 4 * delta
            cache.memory_limit_bytes = budget == :par_only ? par_limit : before + 4 * delta - shortfall
            compare_step(solve(sim, nothing), expected)
            answers = [entry.par_added_per_sector; entry.nir_added_per_sector]
            @test AL.cache_summary(sim).cached_full_response_sector_count == 4 - shortfall
            @test cache.resident_bytes == before + (4 - shortfall) * delta
            @test cache.resident_bytes == AL._summarysize_turtle_cache_entry_retained_bytes(entry)
            @test isempty(dense.static.device_cache) && isempty(dense.device_cache)
            compare_step(solve(sim, nothing; intensity=2.), expected2)
            @test all(a === b for (a, b) in zip(answers, [entry.par_added_per_sector; entry.nir_added_per_sector]))
            @test isempty(dense.static.device_cache) && isempty(dense.device_cache)
            @test cache.resident_bytes == entry.resident_bytes ==
                AL._summarysize_turtle_cache_entry_retained_bytes(entry) <= cache.memory_limit_bytes
        end
    end


    @testset "GPU response memory limit, emitters and ordinary sky series" begin
        m = models(leaf, leaf)
        limited = simulation(m, base; memory_limit_bytes=1)
        compare_step(solve(limited, 0.6), solve(simulation(m, base), 0.6))
        @test AL.cache_summary(limited).mode === :topology_fallback
        @test iszero(limited.cache.resident_bytes)
        @test limited.cache.rastergpu_data.backend === device

        opts = AL.LightOptions(base; all_in_turtle=true, scattering=true)
        lamp = AL.emitter(radiance=10., par=0.2, nir=0.5)
        lamp.light_emitter.gamma.extras["CUSTOM"] = 0.3
        lamps = models(lamp, leaf)
        sim = simulation(lamps, opts)
        uncached = simulation(lamps, AL.LightOptions(opts; cache_radiation=false))
        skies = [AL.SkyState(180., -5., 0., 0., 0., 1.), AL.SkyState(90., 60., 250., 90., 0.6, 0.4)]
        run(sim) = AL.run_light(sim, skies; step_duration_seconds=600., light_vector_nodes=:all)
        actual, expected = run(sim), run(uncached)
        @test AL.cache_summary(sim).cached_turtle_count == 1
        @test all(iszero, values(actual[1].light_vector))
        @test only(values(sim.cache.entries)).responses_cache.emitter_transfer !== nothing
        function compare_bands(a, b)
            compare_step(a, b)
            @test a.extra_band_irradiance == b.extra_band_irradiance
            for field in (:extra_initial_energy_per_band, :extra_energy_per_band, :emitter_escaped_energy_per_band)
                x, y = getproperty(a.budget, field), getproperty(b.budget, field)
                @test keys(x) == keys(y)
                for band in keys(y)
                    compare_map(x[band], y[band])
                end
            end
        end
        for (a, b) in zip(actual, expected)
            @test haskey(a.budget.extra_initial_energy_per_band, "CUSTOM")
            @test !isempty(a.budget.emitter_escaped_energy_per_band["CUSTOM"])
            compare_bands(a, b)
        end

        # The sun moves independently of the diffuse grid. A pass through
        # the uncached GPU code should only project once for all bands.
        row = (date=AL.Dates.Date(2020, 6, 21), hour_start="09:00:00", hour_end="09:10:00",
               latitude=45., RI_PAR_f=120., RI_NIR_f=80., RI_UV_f=25., RI_BLUE_f=12., direct_fraction=0.7)
        for (model, scattering) in ((m, false), (lamps, true))
            cached_opts = AL.LightOptions(base; scattering)
            opts = AL.LightOptions(cached_opts; cache_radiation=false)
            stream = simulation(model, opts)
            step = AL.run_light(stream, row; light_vector_nodes=:all)
            @test isempty(stream.cache.entries)
            @test step.extra_band_irradiance["UV"] == 25.
            @test step.extra_band_irradiance["BLUE"] == 12.
            @test haskey(step.budget.extra_energy_per_band, "CUSTOM") == (model === lamps)
            for reference in (simulation(model, cached_opts), AL.LightSimulation(scene, model; options=opts))
                compare_bands(step, AL.run_light(reference, row; light_vector_nodes=:all))
            end
        end
    end
end
