@testitem "Directional PAR follows the actual sky and leaves budgets unchanged" tags=[:fast, :light_vector] setup=[FixedDiffuseCacheSupport] begin
    using ArchimedLight
    using LinearAlgebra: norm, normalize
    S = FixedDiffuseCacheSupport
    AL = ArchimedLight
    scene, models = S.scene(), S.models()
    skies = S.transition_skies()
    # Independent reference, each sector projected alone. This is intentionally
    # more expensive than the single-pass calculation under test.
    function reference(step, options, id)
        moment, total = zeros(3), 0.0
        for (i, sector) in pairs(step.turtle.sectors)
            par = step.fluxes.par[i]
            iszero(par) && continue
            one_sector = AL.TurtleGrid([sector])
            flux = AL.DirectionalFluxes([sector.id], [par], [0.0])
            first_order = AL.compute_first_order(scene, models, one_sector, flux, options)
            power = first_order.incident_power.par[id]
            moment .+= power .* normalize(collect(sector.direction))
            total += power
        end
        return iszero(total) ? moment : moment / total, total
    end

    for cache_radiation in (true, false), scattering in (true, false)
        options = S.options(; cache_radiation, scattering, all_in_turtle=false, toricity=false,
                            include_sky_fraction=false, cache_pixel_table=false)
        sim = LightSimulation(scene, models; options)
        steps = run_light(sim, skies; step_duration_seconds=600., light_vector_nodes=[3, 1])
        for (step, sky) in zip(steps, skies)
            baseline = run_light(sim, sky; step_duration_seconds=600.)
            @test isnothing(baseline.light_vector)
            @test isnothing(baseline.directional_par_power)
            S.compare_steps(step, baseline)
            @test Set(keys(step.light_vector)) == Set([1, 3])
            for id in (1, 3)
                expected, total = reference(step, options, id)
                @test step.light_vector[id] ≈ expected atol=1e-10
                @test step.directional_par_power[id] ≈ total atol=1e-10
                @test norm(step.light_vector[id]) <= 1 + 1e-12
            end
        end
        @test iszero(steps[5].light_vector[1])
        @test steps[1].light_vector[1] != steps[end].light_vector[1]
    end
    sim = LightSimulation(scene, models; options=S.options())
    solve(nodes) = run_light(sim, skies[1]; step_duration_seconds=600., light_vector_nodes=nodes)
    @test length(solve(:all).light_vector) == 3
    @test solve((:plate,)).light_vector == solve(:all).light_vector
    @test isempty(solve((:Bud,)).light_vector)
    @test_throws ArgumentError solve([2, 2])
    @test_throws ArgumentError solve([999])
    @test_throws ArgumentError solve((1, :Bud))
end

@testitem "Local lamps do not bias the direction towards the sky" tags=[:fast, :light_vector] setup=[FixedDiffuseCacheSupport] begin
    using ArchimedLight
    S = FixedDiffuseCacheSupport
    scene = S._synthetic_horizontal_scene([
        (x0=0., x1=1., y0=0., y1=1., z=1., group="lamp", type="panel"),
        (x0=0., x1=1., y0=0., y1=1., z=0., group="tree", type="Bud"),
    ])
    models = models_for(
        "tree" => ("Bud" => translucent(par=0.15, nir=0.3),),
        "lamp" => ("panel" => emitter(radiance=10., par=0.2, nir=0.5),),
    )
    for cache_radiation in (true, false)
        options = S.options(; cache_radiation, store_node_metadata=false,
                            scattering=true, toricity=false, all_in_turtle=true)
        sim = LightSimulation(scene, models; options)
        night = SkyState(90., -10., 0., 0., 0., 1.)
        step = run_light(sim, night; step_duration_seconds=60., light_vector_nodes=(:Bud,))
        @test step.first_order.incident_power.par[2] > 0
        @test only(keys(step.light_vector)) == 2
        @test iszero(step.light_vector[2])
        @test iszero(step.directional_par_power[2])
    end
end

@testitem "RasterGPU directional outputs with KA.CPU" tags=[:fast, :raster_gpu, :light_vector] begin
    using ArchimedLight
    import KernelAbstractions
    include(joinpath(@__DIR__, "gpu", "light-vector.jl"))
    include(joinpath(@__DIR__, "gpu", "opaque.jl"))
    include(joinpath(@__DIR__, "gpu", "radiation-cache.jl"))
    include(joinpath(@__DIR__, "gpu", "compact-edges.jl"))
    include(joinpath(@__DIR__, "gpu", "raster-boundaries.jl"))
    test_raster_light_vectors(KernelAbstractions.CPU())
    test_opaque_gpu(KernelAbstractions.CPU())
    test_radiation_cache_gpu(KernelAbstractions.CPU())
    test_compact_edges(KernelAbstractions.CPU())
    test_raster_boundaries(KernelAbstractions.CPU())
end
