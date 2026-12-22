@testitem "SkyDomes distributes diffuse irradiance on the scene turtle" tags = [:fast, :skydomes] setup = [FixedDiffuseCacheSupport] begin
    using ArchimedLight
    import SkyDomes as SD

    S = FixedDiffuseCacheSupport
    scene, models = S.scene(), S.models()
    opts = S.options(; all_in_turtle=false, scene_rotation_deg=-37.0)
    sky = SkyState(135.0, 40.0, 200.0, 300.0, 0.6, 0.4)
    duration = 1800.0
    run(sim) = run_light(sim, sky; step_duration_seconds=duration)
    native = run(LightSimulation(scene, models; options=opts))
    for model in (SD.UniformSky(), SD.StandardSky, SD.CIE(; type=12, θₛ=35.0, Φₛ=80.0),
                  SD.ArchimedSky(; theta_sun=35.0, phi_sun=80.0, diffuse_fraction=0.3))
        sim = LightSimulation(scene, models; options=opts, sky_model=model)
        step = run(sim)
        # Compare with an actual two-band sky on a rotated scene. This also
        # catches an accidental second projection onto the horizontal plane.
        external = SD.discrete_sky(; Idir=(120.0, 180.0), Idif=(80.0, 120.0),
            sky_model=model, dome_method=SD.turtle(6), alpha=127.0,
            theta_dir=50.0, phi_dir=135.0)
        @test step.fluxes.par ≈ first.(SD.sector_irradiance(external))
        @test step.fluxes.nir ≈ last.(SD.sector_irradiance(external))
        @test step.fluxes.par[end] == native.fluxes.par[end]
        @test step.sky_fraction == native.sky_fraction
        @test step.first_order.hits_per_node == native.first_order.hits_per_node
        @test !(step.fluxes.par ≈ native.fluxes.par)
        @test step.turtle.sectors[end].direction ≈ last(SD.sector_directions(external))
    end

    # Uniform radiance corresponds to cosine-weighted horizontal irradiance.
    sim = LightSimulation(scene, models; options=opts, sky_model=SD.UniformSky())
    step = run(sim)
    z = [s.direction[3] for s in step.turtle.sectors if s.source == :sky]
    @test step.fluxes.par[1:end-1] ≈ 80.0 .* z ./ sum(z)
    @test_throws ArgumentError LightSimulation(scene, models; options=opts, sky_model=:unknown)
    @test_throws ArgumentError LightSimulation(scene, models; options=opts, sky_model=SD.discrete_sky())
    cache = sim.cache
    @test_throws ArgumentError update_options!(sim, LightOptions(opts; turtle_sectors=10))
    @test_throws ArgumentError update_options!(sim, LightOptions(opts; java_logged_turtle_dirs=true))
    @test sim.cache === cache
    @test sim.options === opts
    @test run(sim).fluxes.par == step.fluxes.par
    new_opts = LightOptions(opts; turtle_sectors=16, scene_rotation_deg=90.0)
    update_options!(sim, new_opts)
    @test sim.cache === nothing
    fresh = LightSimulation(scene, models; options=new_opts, sky_model=SD.UniformSky)
    @test run(sim).fluxes.par == run(fresh).fluxes.par
end

@testitem "SkyDomes follows weather substeps and moving suns" tags = [:fast, :skydomes] setup = [FixedDiffuseCacheSupport] begin
    using ArchimedLight, Dates
    import SkyDomes as SD

    S = FixedDiffuseCacheSupport
    scene, models = S.scene(), S.models()
    skies = S.transition_skies()
    push!(skies, SkyState(127.0, 35.0, 200.0, 100.0, 1.0, 0.0))
    rows = [(; date=Date(2020, 6, 21), hour_start=Time(h), duration=3600.0,
        latitude=45.0, clearness=0.68) for h in (1, 4, 9, 14, 19, 22)]
    for all_in_turtle in (false, true), cache_radiation in (false, true)
        opts = S.options(; all_in_turtle, cache_radiation, scattering=true,
            scene_rotation_deg=32.0, radiation_timestep_minutes=5.0)
        native = LightSimulation(scene, models; options=opts)
        external = LightSimulation(scene, models; options=opts, sky_model=SD.ArchimedSky)
        for (forcing, kwargs) in ((skies, (; step_duration_seconds=600.0)), (rows, (;)))
            expected = run_light(native, forcing; light_vector_nodes=:all, kwargs...)
            actual = run_light(external, forcing; light_vector_nodes=:all, kwargs...)
            @test length(actual) == length(expected)
            for (a, b) in zip(actual, expected)
                S.compare_steps(a, b)
                for id in keys(b.light_vector)
                    @test a.light_vector[id] ≈ b.light_vector[id] atol=1e-12
                end
            end
        end
        if cache_radiation
            @test cache_summary(external).cached_turtle_count == 1
        end
    end
end

@testitem "SkyDomes custom bands share the selected sky" tags = [:fast, :skydomes] setup = [FixedDiffuseCacheSupport] begin
    using ArchimedLight, Dates
    import SkyDomes as SD

    S = FixedDiffuseCacheSupport
    scene, models = S.scene(), S.models()
    row = (; date=Date(2020, 6, 21), hour_start=Time(11), duration=3600.0,
        latitude=45.0, RI_PAR_f=120.0, RI_NIR_f=80.0, RI_UV_f=30.0, direct_fraction=0.0)
    for cache_radiation in (false, true)
        opts = S.options(; cache_radiation, all_in_turtle=false, scattering=false)
        sim = LightSimulation(scene, models; options=opts, sky_model=SD.StandardSky())
        step = run_light(sim, row)
        S.compare_steps(only(run_light(sim, [row])), step)
        z = [s.direction[3] for s in step.turtle.sectors if s.source == :sky]
        w = z .* (1 .+ 2 .* z)
        @test step.fluxes.par[1:end-1] ≈ 120.0 .* w ./ sum(w)
        uv = step.budget.extra_initial_energy_per_band["UV"]
        for (id, par) in step.budget.incident_energy.initial.par
            @test uv[id] ≈ par / 4
        end
    end
end

@testitem "Precomputed SkyDomes skies require named horizontal bands" tags=[:fast, :skydomes] setup=[FixedDiffuseCacheSupport] begin
    using ArchimedLight
    import SkyDomes as SD

    S = FixedDiffuseCacheSupport
    opts = S.options(; all_in_turtle=false, scene_rotation_deg=-37.0, scattering=false)
    scene, models = S.scene(), S.models()
    sim = LightSimulation(scene, models; options=opts)
    solve(sky) = run_light(sim, sky; step_duration_seconds=600., light_vector_nodes=:all)
    dome = SD.turtle(6)
    anon = SD.discrete_sky(; Idir=(150.,120.), Idif=(100.,80.), alpha=127., dome_method=dome)
    @test_throws ArgumentError solve(anon)
    @test sim.cache === nothing

    # Exercise the conversion even on SkyDomes 1.1.0, before names were available.
    ext = Base.get_extension(ArchimedLight, :ArchimedLightSkyDomesExt)
    convert_sky(s, names) = ext._prescribed_inputs(s, names, opts)
    grid, flux = convert_sky(anon, (:NIR, :PAR))
    @test sum(flux.par) ≈ 200.
    @test sum(flux.nir) ≈ 250.
    @test map(s -> s.direction, grid.sectors) == SD.sector_directions(anon)
    @test !applicable(run_light, sim, grid, flux)
    for names in (nothing, (:PAR,), (:PAR, :UV), (:PAR, :NIR, :UV))
        @test_throws ArgumentError convert_sky(anon, names)
    end
    for sky in (SD.discrete_sky(; alpha=90.), SD.discrete_sky(; alpha=127., alpha_soil=10.),
                SD.discrete_sky(; alpha=127., Idif=0.))
        @test_throws ArgumentError convert_sky(sky, (:PAR, :NIR))
    end

    if isdefined(SD, :waveband_names)
        native = LightSimulation(scene, models; options=opts)
        for az in (90., 130., 210., 264.)
            sky = SD.discrete_sky(; Idir=(NIR=150., PAR=120.), Idif=(PAR=80., NIR=100.),
                theta_dir=50., phi_dir=az, sky_model=SD.ArchimedSky, dome_method=dome, alpha=127.)
            @test_throws ArgumentError run_light(sim, sky)
            expected = run_light(native, SkyState(az,40.,200.,250.,0.6,0.4);
                step_duration_seconds=600., light_vector_nodes=:all)
            step = solve(sky)
            @test step.fluxes.par ≈ expected.fluxes.par
            @test step.fluxes.nir ≈ expected.fluxes.nir
            @test step.first_order.hits_per_node == expected.first_order.hits_per_node
            S.compare_values(step.budget, expected.budget)
            S.compare_values(step.light_vector, expected.light_vector)
            @test cache_summary(sim).cached_turtle_count == 1
        end
        diffuse = SD.discrete_sky(; Idir=0., Idif=(PAR=80., NIR=100.), alpha=-233., dome_method=dome)
        diffuse_step = run_light(sim, diffuse; step_duration_seconds=600.)
        @test diffuse_step.sky.direct_fraction == 0.
        @test diffuse_step.light_vector === nothing
        @test sum(diffuse_step.fluxes.par) ≈ 80.
        @test sum(diffuse_step.fluxes.nir) ≈ 100.
        @test_throws ArgumentError solve(SD.discrete_sky(; Idir=0., Idif=(PAR=80.,), alpha=127.))
    end
end
