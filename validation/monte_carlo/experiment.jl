module ScatteringExperiment

include("cases.jl")

# Keep the illumination and the scattering quadrature independent. A sector
# with zero solid angle contributes primary light only. A dark sector with
# positive solid angle contributes to the scattering graph only.
function prescribed(source, grid)
    original = source.sectors
    if grid == :turtle16
        return AL.TurtleGrid(original), source.fluxes
    end
    sectors = [AL.TurtleSector(i, s.direction, 0.0, :sky) for (i,s) in pairs(original)]
    if grid == :rings64
        for ring in 1:4, az in 1:16
            z = (ring - 0.5) / 4
            r = sqrt(1 - z^2)
            phi = 2pi * (az - 0.5) / 16
            d = SVector(r * cos(phi), r * sin(phi), z)
            push!(sectors, AL.TurtleSector(length(sectors)+1, d, 1/64, :sky))
        end
    elseif grid in (:turtle46, :fibonacci64)
        n = grid == :turtle46 ? 46 : 64
        opt = AL.LightOptions(; all_in_turtle=true, turtle_sectors=n)
        sky = AL.SkyState(180., 90., 0., 0., 1., 0.)
        for s in AL.build_turtle(opt, sky).sectors
            push!(sectors, AL.TurtleSector(length(sectors)+1, s.direction, s.weight, :sky))
        end
    else
        throw(ArgumentError("unknown quadrature $grid"))
    end
    ids = collect(eachindex(sectors))
    dark = zeros(length(sectors) - length(original))
    series = [AL.DirectionalFluxes(ids, [f.par; dark], [f.nir; dark]) for f in source.fluxes]
    return AL.TurtleGrid(sectors), series
end

function series(sim, turtle, fluxes)
    [AL._run_light_prescribed(sim, turtle, f; step_duration_seconds=DT) for f in fluxes]
end

function check_band(results, source, band, coefficients, retention)
    ids = source.geom.node_ids
    incident = zeros(length(ids))
    initial = zeros(length(ids))
    absorbed = 0.0
    for r in results
        b = r.budget
        first = getproperty(b.incident_energy.initial, band)
        total = getproperty(b.incident_energy.total, band)
        a = getproperty(b.absorbed_energy.total, band)
        for (i,id) in pairs(ids)
            p, q = get(first, id, 0.), get(total, id, 0.)
            @assert isfinite(q) && q + 1e-10 >= p >= 0
            initial[i] += p
            incident[i] += q
            absorbed += get(a, id, 0.)
        end
    end
    @assert initial ≈ (band == :nir ? source.q : source.qpar)
    @assert absorbed ≈ sum((1 .- coefficients) .* incident)
    # A finite iteration leaves the next scattering order unprocessed.
    # Account for rays leaving either side as well as that remainder.
    escape = sum(coefficients .* incident .* (1 .- retention))
    remainder = sum(initial) - absorbed - escape
    @assert min(escape, remainder) >= -1e-10 * sum(initial)
    soil = sum(incident[source.geom.pavement_node_mask])
    return (total=sum(incident)/sum(initial), soil=soil/sum(initial),
        absorbed=absorbed/sum(initial), escape=escape/sum(initial), residual=remainder/sum(initial))
end

function audit(entry, results, source)
    graph = entry.scattering_graph
    @assert graph.node_ids == source.geom.node_ids
    dense = AL._dense_scattering_graph(graph)
    edges = dense.static
    opaque = endswith(source.stats.scene, "-opaque")
    soil = source.geom.pavement_node_mask
    @assert edges.coeff_nir == ifelse.(soil .& opaque, 0.30, 0.90)
    @assert edges.coeff_par == ifelse.(soil .& opaque, 0.10, 0.15)
    retention = zeros(length(graph.node_ids))
    @inbounds for k in eachindex(edges.counts)
        j = edges.from_idx[k]
        retention[j] += edges.counts[k] / (2 * dense.all_hits[j])
    end
    @assert minimum(retention) >= 0 && maximum(retention) <= 1 + 1e-10
    nir = check_band(results, source, :nir, edges.coeff_nir, retention)
    par = check_band(results, source, :par, edges.coeff_par, retention)
    return (; nir_total=nir.total, nir_soil=nir.soil, nir_absorb=nir.absorbed,
        nir_escape=nir.escape, nir_residual=nir.residual, par_total=par.total,
        par_soil=par.soil, par_residual=par.residual)
end

function measure(case, source, grid, threshold, max_iter, rep)
    turtle, fluxes = prescribed(source, grid)
    options = AL.LightOptions(case.options; scattering_stop_ratio=threshold,
        scattering_max_iter=max_iter, turtle_sectors=length(turtle.sectors))
    GC.gc()
    fresh = @timed begin
        sim = simulation(case, options)
        results = series(sim, turtle, fluxes)
    end
    cached = @timed series(sim, turtle, fluxes)
    info = AL.cache_summary(sim)
    @assert info.mode == :full && info.cached_turtle_count == 1
    @assert info.cached_full_response_sector_count == 2 * length(source.sectors)
    entry = only(values(sim.cache.entries))
    for (a,b) in zip(results, cached.value), band in (:par, :nir)
        @assert getproperty(a.budget.incident_energy.total, band) ==
                getproperty(b.budget.incident_energy.total, band)
    end
    stats = audit(entry, results, source)
    active = eachindex(source.sectors)
    it = maximum(entry.nir_iterations_per_sector[active])
    nmiss = count(!, entry.nir_converged_per_sector[active])
    @assert all(entry.par_converged_per_sector[active])
    @assert nmiss == 0 || it == max_iter
    @assert nmiss > 0 || stats.nir_residual <= 0.9 * threshold + 1e-10
    return (; scene=case.name, grid=String(grid), threshold, max_iter, rep, it, nmiss,
        empty_s=fresh.time, reusable_s=cached.time, compile_s=fresh.compile_time+cached.compile_time,
        cache_bytes=info.resident_bytes, stats...)
end

function benchmark(out; scenes=SCENES, repeats=3,
    grids=(:turtle16, :turtle46, :rings64, :fibonacci64), stops=((0.01,20), (0.001,100), (0.0001,100)))
    mkpath(out)
    # Use the same typed call path on a small scene before timing.
    warm = load_case("simple_plant")
    measure(warm, primary(warm), :rings64, 0.01, 20, 0)
    for name in scenes
        case = load_case(name)
        source = primary(case)
        rows = NamedTuple[]
        settings = [(g,t,m) for g in grids for (t,m) in stops]
        for rep in 1:repeats
            for (g,t,m) in circshift(settings, (rep-1)*div(length(settings), repeats))
                row = measure(case, source, g, t, m, rep)
                # Compile any scene-specific specialization outside the observations.
                if row.compile_s > 0
                    row = measure(case, source, g, t, m, rep)
                end
                push!(rows, row)
                @info "Scattering validation" name g t rep row.empty_s row.it row.nmiss
                CSV.write(joinpath(out, "runs-$name.csv"), rows)
            end
        end
    end
end
end
