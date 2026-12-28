@testmodule RunLightTurtleSupport begin
    using ArchimedLight

    # Exact equality through nested result containers (dictionaries, vectors and
    # structs), for checks that two routes run the same arithmetic.
    identical(a::AbstractDict, b::AbstractDict) =
        Set(keys(a)) == Set(keys(b)) && all(k -> identical(a[k], b[k]), keys(a))
    identical(a::AbstractArray, b::AbstractArray) =
        size(a) == size(b) && all(identical(x, y) for (x, y) in zip(a, b))
    identical(a::Number, b::Number) = isequal(a, b)
    identical(a::Union{Nothing,Symbol,AbstractString}, b::Union{Nothing,Symbol,AbstractString}) =
        isequal(a, b)
    function identical(a, b)
        typeof(a) == typeof(b) || return false
        isstructtype(typeof(a)) || return isequal(a, b)
        all(f -> identical(getfield(a, f), getfield(b, f)), fieldnames(typeof(a)))
    end

    # Everything a step computes, leaving out the result's sky label.
    function identical_steps(a, b)
        identical(a.turtle, b.turtle) &&
            identical(a.fluxes, b.fluxes) &&
            identical(a.first_order, b.first_order) &&
            identical(a.scattering, b.scattering) &&
            identical(a.budget, b.budget) &&
            identical(a.extra_band_irradiance, b.extra_band_irradiance) &&
            identical(a.sky_fraction, b.sky_fraction) &&
            identical(a.light_vector, b.light_vector) &&
            identical(a.directional_par_power, b.directional_par_power)
    end

    # The turtle and fluxes `run_light(sim, sky::SkyState)` builds for itself.
    function turtle_and_fluxes(options, sky)
        turtle = ArchimedLight.build_turtle(options, sky)
        return turtle, ArchimedLight.compute_directional_fluxes(sky, turtle, options)
    end

    # A turtle that `build_turtle` would not produce: AL's 16 sky directions with
    # unequal weights, plus an explicit sun.
    function foreign_turtle(sun_direction)
        base = ArchimedLight.build_turtle(
            LightOptions(turtle_sectors=16), SkyState(0.0, -10.0, 0.0, 0.0, 0.0, 1.0),
        )
        raw = [1.0 + 0.5 * sin(i) for i in eachindex(base.sectors)]
        weights = raw ./ sum(raw)
        sectors = [
            ArchimedLight.TurtleSector(i, s.direction, weights[i], :sky)
            for (i, s) in enumerate(base.sectors)
        ]
        sun_direction === nothing ||
            push!(sectors, ArchimedLight.TurtleSector(length(sectors) + 1, sun_direction, 0.0, :sun))
        return ArchimedLight.TurtleGrid(sectors)
    end

    function foreign_fluxes(turtle, diffuse_par, diffuse_nir, direct_par, direct_nir)
        n = length(turtle.sectors)
        has_sun = last(turtle.sectors).source == :sun
        n_sky = has_sun ? n - 1 : n
        par = [i <= n_sky ? diffuse_par * turtle.sectors[i].weight : direct_par for i in 1:n]
        nir = [i <= n_sky ? diffuse_nir * turtle.sectors[i].weight : direct_nir for i in 1:n]
        return ArchimedLight.DirectionalFluxes(collect(1:n), par, nir)
    end
end

@testitem "The internal prescribed sky solver reproduces the SkyState route" tags = [:fast, :run_light_turtle] setup = [FixedDiffuseCacheSupport, RunLightTurtleSupport] begin
    using ArchimedLight
    S = FixedDiffuseCacheSupport
    R = RunLightTurtleSupport
    scene, models = S.scene(), S.models()
    for scattering in (false, true), toricity in (false, true), all_in_turtle in (false, true),
        cache_radiation in (true, false)
        @testset "scattering=$scattering toricity=$toricity all_in_turtle=$all_in_turtle cache=$cache_radiation" begin
            options = LightOptions(
                S.options(; scattering, toricity, all_in_turtle); cache_radiation,
            )
            # One simulation per route, each reused over the whole sun path, so the
            # cached sky sectors and the moving-sun slot are exercised in both.
            sim_sky = LightSimulation(scene, models; options)
            sim_turtle = LightSimulation(scene, models; options)
            for (index, sky) in enumerate(S.transition_skies())
                duration = 300.0 * index
                nodes = index == 1 ? nothing : [1, 3]
                expected = run_light(sim_sky, sky; step_duration_seconds=duration, light_vector_nodes=nodes)
                turtle, fluxes = R.turtle_and_fluxes(options, sky)
                actual = ArchimedLight._run_light_prescribed(sim_turtle, turtle, fluxes; step_duration_seconds=duration, light_vector_nodes=nodes)
                @test R.identical_steps(actual, expected)
                if nodes === nothing
                    @test actual.light_vector === actual.directional_par_power === nothing
                else
                    @test Set(keys(actual.light_vector)) == Set(nodes)
                end
            end
            if cache_radiation
                @test length(sim_turtle.cache.entries) == length(sim_sky.cache.entries) == 1
            end
        end
    end
end

@testitem "The internal prescribed sky solver ignores NIR when NIR interception is off" tags = [:fast, :run_light_turtle] setup = [FixedDiffuseCacheSupport, RunLightTurtleSupport] begin
    using ArchimedLight
    S = FixedDiffuseCacheSupport
    R = RunLightTurtleSupport
    scene, models = S.scene(), S.models()
    options = S.options(; scattering=true, nir_interception=false, nir_scattering=false)
    sim_sky = LightSimulation(scene, models; options)
    sim_turtle = LightSimulation(scene, models; options)
    for sky in S.transition_skies()
        expected = run_light(sim_sky, sky; step_duration_seconds=600.0)
        # Fluxes built from the full sky still carry NIR; the method drops it.
        turtle, fluxes = R.turtle_and_fluxes(options, sky)
        actual = ArchimedLight._run_light_prescribed(sim_turtle, turtle, fluxes; step_duration_seconds=600.0)
        @test R.identical_steps(actual, expected)
        @test all(iszero, actual.fluxes.nir)
        @test actual.sky.ri_nir_f == 0.0
    end
end

@testitem "run_light with a foreign turtle reuses the cache like a fresh run" tags = [:fast, :run_light_turtle] setup = [FixedDiffuseCacheSupport, RunLightTurtleSupport] begin
    using ArchimedLight
    S = FixedDiffuseCacheSupport
    R = RunLightTurtleSupport
    scene, models = S.scene(), S.models()
    suns = [
        (0.3, -0.2, 0.9327379053088815),
        (-0.5, 0.4, 0.7681145747868608),
        nothing,
        (0.1, 0.6, 0.7937253933193772),
    ]
    for scattering in (false, true), toricity in (false, true)
        @testset "scattering=$scattering toricity=$toricity" begin
            options = S.options(; scattering, toricity)
            sim = LightSimulation(scene, models; options)
            for (index, sun) in enumerate(suns)
                turtle = R.foreign_turtle(sun)
                fluxes = R.foreign_fluxes(turtle, 80.0 + index, 60.0, 150.0, 120.0 + index)
                actual = ArchimedLight._run_light_prescribed(sim, turtle, fluxes; step_duration_seconds=600.0)
                fresh = LightSimulation(scene, models; options)
                expected = ArchimedLight._run_light_prescribed(fresh, turtle, fluxes; step_duration_seconds=600.0)
                S.compare_steps(actual, expected)
                # The uncached route solves scattering on the combined field, with a
                # relative stopping rule, so only first-order results match it exactly.
                if !scattering
                    uncached = LightSimulation(
                        scene, models; options=LightOptions(options; cache_radiation=false),
                    )
                    reference = ArchimedLight._run_light_prescribed(uncached, turtle, fluxes; step_duration_seconds=600.0)
                    S.compare_steps(actual, reference)
                end
            end
            @test length(sim.cache.entries) == 1
        end
    end
end

@testitem "The internal prescribed sky solver summarizes the sky and copies its inputs" tags = [:fast, :run_light_turtle] setup = [FixedDiffuseCacheSupport, RunLightTurtleSupport] begin
    using ArchimedLight
    S = FixedDiffuseCacheSupport
    R = RunLightTurtleSupport
    scene, models = S.scene(), S.models()
    sky = SkyState(185.0, 65.0, 230.0, 160.0, 0.8, 0.2)

    # With an explicit sun, the summary gives back the sky the turtle came from,
    # whatever the scene rotation.
    for rotation in (0.0, 30.0, -115.0)
        options = S.options(; scene_rotation_deg=rotation)
        turtle, fluxes = R.turtle_and_fluxes(options, sky)
        step = ArchimedLight._run_light_prescribed(LightSimulation(scene, models; options), turtle, fluxes;
            step_duration_seconds=600.0)
        @test step.sky.sun_azimuth_deg ≈ sky.sun_azimuth_deg atol = 1e-9
        @test step.sky.sun_elevation_deg ≈ sky.sun_elevation_deg atol = 1e-9
        @test step.sky.ri_par_f ≈ sky.ri_par_f rtol = 1e-12
        @test step.sky.ri_nir_f ≈ sky.ri_nir_f rtol = 1e-12
        @test step.sky.ri_sw_f ≈ sky.ri_sw_f rtol = 1e-12
        @test step.sky.direct_fraction ≈ sky.direct_fraction rtol = 1e-12
        @test step.sky.diffuse_fraction ≈ sky.diffuse_fraction rtol = 1e-12
    end

    # Without a sun sector the direct beam cannot be told apart from the sky.
    options = S.options(; all_in_turtle=true)
    turtle, fluxes = R.turtle_and_fluxes(options, sky)
    step = ArchimedLight._run_light_prescribed(LightSimulation(scene, models; options), turtle, fluxes;
        step_duration_seconds=600.0)
    @test isnan(step.sky.sun_azimuth_deg) && isnan(step.sky.sun_elevation_deg)
    @test step.sky.direct_fraction == 0.0 && step.sky.diffuse_fraction == 1.0
    @test step.sky.ri_par_f ≈ sky.ri_par_f rtol = 1e-12
    @test occursin("LightStepResult", sprint(show, MIME"text/plain"(), step))

    # Changing the inputs after a call must not reach the simulation's cache. The
    # harmful change moves the sun of the caller's turtle to the next step's sun:
    # a cache holding the caller's turtle would then see no sun movement at the
    # next step and reuse the previous sun's response.
    options = S.options(; scattering=true)
    sim = LightSimulation(scene, models; options)
    next_sky = SkyState(250.0, 30.0, 200.0, 150.0, 0.7, 0.3)
    turtle, fluxes = R.turtle_and_fluxes(options, sky)
    next_turtle, next_fluxes = R.turtle_and_fluxes(options, next_sky)
    first_step = ArchimedLight._run_light_prescribed(sim, turtle, fluxes; step_duration_seconds=600.0)
    @test first_step.turtle.sectors !== turtle.sectors
    @test first_step.fluxes.par !== fluxes.par
    turtle.sectors[end] = next_turtle.sectors[end]
    fluxes.par .= 0.0
    # The result itself must not own the sector vector used for the sun slot.
    @test first_step.turtle.sectors !== only(values(sim.cache.entries)).turtle.sectors
    first_step.turtle.sectors[end] = next_turtle.sectors[end]
    actual = ArchimedLight._run_light_prescribed(sim, next_turtle, next_fluxes; step_duration_seconds=600.0)
    expected = ArchimedLight._run_light_prescribed(LightSimulation(scene, models; options), next_turtle, next_fluxes;
        step_duration_seconds=600.0)
    S.compare_steps(actual, expected)
end

@testitem "The internal prescribed sky solver reproduces the SkyState route for emitters, a memory cap and other turtles" tags = [:fast, :run_light_turtle] setup = [FixedDiffuseCacheSupport, RunLightTurtleSupport] begin
    using ArchimedLight
    S = FixedDiffuseCacheSupport
    R = RunLightTurtleSupport
    scene = S.scene()
    base = S.options(; scattering=true)
    emitter_models = models_for(
        "*" => ("*" => translucent(par=0.15, nir=0.3),),
        "leaf" => ("*" => emitter(radiance=20.0),),
    )
    cases = (
        (label="emitter", models=emitter_models, options=base, limit=nothing),
        # A one-byte cap sends every step down the uncached topology fallback.
        (label="memory cap", models=S.models(), options=base, limit=1),
        (label="Fibonacci turtle", models=S.models(),
         options=LightOptions(base; turtle_sectors=10), limit=nothing),
        (label="Java-logged turtle", models=S.models(),
         options=LightOptions(base; turtle_sectors=16, java_logged_turtle_dirs=true), limit=nothing),
        (label="rotated scene", models=S.models(),
         options=LightOptions(base; scene_rotation_deg=30.0), limit=nothing),
    )
    for case in cases
        @testset "$(case.label)" begin
            sim_sky = LightSimulation(scene, case.models; options=case.options,
                memory_limit_bytes=case.limit)
            sim_turtle = LightSimulation(scene, case.models; options=case.options,
                memory_limit_bytes=case.limit)
            for sky in S.transition_skies()
                expected = run_light(sim_sky, sky; step_duration_seconds=600.0)
                turtle, fluxes = R.turtle_and_fluxes(case.options, sky)
                actual = ArchimedLight._run_light_prescribed(sim_turtle, turtle, fluxes; step_duration_seconds=600.0)
                @test R.identical_steps(actual, expected)
                if case.label == "emitter"
                    @test R.identical(actual.budget.emitter_escaped_energy_per_band,
                        expected.budget.emitter_escaped_energy_per_band)
                    @test !isempty(actual.budget.emitter_escaped_energy_per_band)
                end
            end
            case.limit === nothing || @test sim_turtle.cache.mode == :topology_fallback
        end
    end
end

@testitem "Prescribed PAR and geometric sky weights remain independent on both raster paths" tags=[:fast, :run_light_turtle, :light_vector, :sky_fraction, :raster_gpu] setup=[FixedDiffuseCacheSupport] begin
    using ArchimedLight
    import KernelAbstractions
    S = FixedDiffuseCacheSupport
    AL = ArchimedLight
    # Every beam reaches the entire horizontal square metre. The two sky
    # sectors span unequal solid angles, independently of their PAR fluxes.
    scene = S._synthetic_horizontal_scene([
        (x0=0., x1=1., y0=0., y1=1., z=0., group="shoot", type="Bud"),
    ])
    models = S.models()
    grid(y, w=0.75) = AL.TurtleGrid([
        AL.TurtleSector(1, (0., 0., 1.), w, :sky),
        AL.TurtleSector(2, (0.8, 0., 0.6), 1 - w, :sky),
        AL.TurtleSector(3, (0., y, 0.8), 0., :sun),
    ])
    fluxes = AL.DirectionalFluxes([1, 2, 3], [20., 30., 50.], [100., 7., 0.])
    device = KernelAbstractions.CPU()
    gpu = RasterGPUBackend(; backend=device, max_hits_per_pixel=8, tile_face_capacity=16)
    for (backend, cached) in ((:raster_cpu, true), (:raster_cpu, false), (gpu, false))
        options = S.options(; toricity=false, scattering=false, cache_radiation=cached,
                            cache_pixel_table=false, all_in_turtle=false)
        sim = LightSimulation(scene, models; options, interception_backend=backend)
        for y in (0.6, -0.6)
            step = ArchimedLight._run_light_prescribed(sim, grid(y), fluxes; step_duration_seconds=600., light_vector_nodes=(:Bud,))
            @test step.light_vector[1] ≈ [0.24, 0.5 * y, 0.78] atol=1e-5
            @test step.directional_par_power[1] ≈ 100.0 rtol=2e-5
            @test step.sky_fraction[1] == 1.0
            @test step.sky.direct_fraction ≈ 50 / 207
        end
        if backend === gpu
            @test sim.cache.rastergpu_data.backend === device
        elseif cached
            @test length(sim.cache.entries) == 1
            # Distinct fixed weights must not alias even below 12 decimal places.
            ArchimedLight._run_light_prescribed(sim, grid(-0.6, nextfloat(0.75)), fluxes; step_duration_seconds=600.)
            @test length(sim.cache.entries) == 2
        end
        off = ArchimedLight._run_light_prescribed(sim, grid(-0.6), fluxes; step_duration_seconds=600.)
        @test off.light_vector === off.directional_par_power === nothing
        # Resolve unequal sector weights below the upper bound as well.
        low_sky = AL.TurtleGrid([
            AL.TurtleSector(1, (0., 0., 1.), 0.25, :sky),
            AL.TurtleSector(2, (sqrt(0.96), 0., 0.2), 0.75, :sky),
            AL.TurtleSector(3, (0., -0.6, 0.8), 0., :sun),
        ])
        low = AL._run_light_prescribed(sim, low_sky, fluxes; step_duration_seconds=600.)
        @test low.sky_fraction[1] ≈ 2 * (0.25 + 0.75 * 0.2) atol=2e-6
    end
end

@testitem "The internal prescribed sky solver rejects invalid inputs" tags = [:fast, :run_light_turtle] setup = [FixedDiffuseCacheSupport, RunLightTurtleSupport] begin
    using ArchimedLight
    S = FixedDiffuseCacheSupport
    R = RunLightTurtleSupport
    scene, models = S.scene(), S.models()
    options = S.options()
    sim = LightSimulation(scene, models; options)
    sky = SkyState(185.0, 65.0, 230.0, 160.0, 0.8, 0.2)
    turtle, fluxes = R.turtle_and_fluxes(options, sky)
    sectors = turtle.sectors
    n = length(sectors)
    @test last(sectors).source == :sun
    TS = ArchimedLight.TurtleSector
    TG = ArchimedLight.TurtleGrid
    DF = ArchimedLight.DirectionalFluxes
    with_sector(i, sector) = TG([j == i ? sector : s for (j, s) in enumerate(sectors)])
    run_step(t, f=fluxes) = ArchimedLight._run_light_prescribed(sim, t, f; step_duration_seconds=600.0)

    @test !applicable(run_light, sim, turtle, fluxes)
    # The inputs as built pass.
    @test run_step(turtle) isa LightStepResult

    @test_throws ArgumentError ArchimedLight._run_light_prescribed(sim, turtle, fluxes)
    @test_throws ArgumentError run_step(TG(TS[]), DF(Int[], Float64[], Float64[]))
    @test_throws ArgumentError run_step(turtle, DF(fluxes.sector_ids[1:end-1], fluxes.par[1:end-1], fluxes.nir[1:end-1]))
    @test_throws ArgumentError run_step(turtle, DF(fluxes.sector_ids, fluxes.par, fluxes.nir[1:end-1]))
    @test_throws ArgumentError run_step(turtle, DF(reverse(fluxes.sector_ids), fluxes.par, fluxes.nir))
    # Ids out of order.
    s1, s2 = sectors[1], sectors[2]
    @test_throws ArgumentError run_step(TG([TS(2, s1.direction, s1.weight, :sky); TS(1, s2.direction, s2.weight, :sky); sectors[3:end]]))
    # The sun must come last, once.
    @test_throws ArgumentError run_step(TG([TS(1, sectors[n].direction, 0.0, :sun); [TS(i + 1, s.direction, s.weight, s.source) for (i, s) in enumerate(sectors[1:n-1])]]))
    @test_throws ArgumentError run_step(with_sector(1, TS(1, s1.direction, s1.weight, :sun)))
    # A sun sector needs the reserved cache slot of all_in_turtle=false.
    sim_all = LightSimulation(scene, models; options=S.options(; all_in_turtle=true))
    @test_throws ArgumentError ArchimedLight._run_light_prescribed(sim_all, turtle, fluxes; step_duration_seconds=600.0)
    @test_throws ArgumentError run_step(with_sector(1, TS(1, s1.direction, s1.weight, :emitter)))
    # Directions: unit length, upward, three components.
    @test_throws ArgumentError run_step(with_sector(1, TS(1, 2.0 .* s1.direction, s1.weight, :sky)))
    @test_throws ArgumentError run_step(with_sector(1, TS(1, (s1.direction[1], s1.direction[2], -s1.direction[3]), s1.weight, :sky)))
    @test_throws ArgumentError run_step(with_sector(1, TS(1, (0.0, 1.0), s1.weight, :sky)))
    @test_throws ArgumentError run_step(with_sector(1, TS(1, (missing, 0.0, 1.0), s1.weight, :sky)))
    # Sky weights: non-negative shares that add up to 1.
    @test_throws ArgumentError run_step(with_sector(1, TS(1, s1.direction, -s1.weight, :sky)))
    @test_throws ArgumentError run_step(with_sector(1, TS(1, s1.direction, 2 * s1.weight, :sky)))
    @test_throws ArgumentError run_step(TG([TS(1, sectors[n].direction, 0.0, :sun)]), DF([1], [100.0], [80.0]))
    # Fluxes: finite and non-negative.
    @test_throws ArgumentError run_step(turtle, DF(fluxes.sector_ids, [i == 1 ? -1.0 : p for (i, p) in enumerate(fluxes.par)], fluxes.nir))
    @test_throws ArgumentError run_step(turtle, DF(fluxes.sector_ids, fluxes.par, [i == 2 ? NaN : p for (i, p) in enumerate(fluxes.nir)]))
end
