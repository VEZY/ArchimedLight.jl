using CSV
using Statistics: mean, median, std

function _report_table(path)
    rows = CSV.File(path; strict=true)
    isempty(rows) && throw(ArgumentError("no data in $path"))
    for name in propertynames(rows)
        any(x -> ismissing(x) || (x isa Real && !isfinite(x)), getproperty(rows, name)) &&
            throw(ArgumentError("invalid $name in $path"))
    end
    return rows
end

# Apply the same decomposition to individual solver runs and to paired
# tracer batches, before calculating the standard errors of differences.
function _report_components(tag, band, total, soil)
    leaf_coeff, soil_coeff = band == :nir ? (0.90, 0.30) : (0.15, 0.10)
    endswith(tag, "-opaque") || (soil_coeff = leaf_coeff)
    veg = total .- soil
    added = total .- 1
    absorbed = (1 - leaf_coeff) .* veg .+ (1 - soil_coeff) .* soil
    return (; total, veg, soil, added, absorbed)
end

function _report_reference(folder, tag, uniform_escape)
    batches = _report_table(joinpath(folder, "mc-$tag.csv"))
    batches.batch == 0:199 || throw(ArgumentError("expected 200 batches for $tag"))
    all(==(25_000), batches.n) || throw(ArgumentError("expected 25000 paths per batch for $tag"))

    # Two-sided Student multiplier at 95% confidence with 199 degrees of freedom.
    t95 = 1.972
    estimates = Pair{Symbol,Float64}[]
    function summarize(name, values)
        all(x -> isfinite(x) && x >= 0, values) || throw(ArgumentError("invalid $name in $tag"))
        push!(estimates, name => mean(values),
            Symbol(name, "_half95") => t95 * std(values) / sqrt(length(values)))
    end
    for name in (:nir_total, :nir_soil, :par_total, :par_soil, :nir_first_bounce,
                 :escape_uniform, :first_veg, :square_W, :sky_nir_total, :sky_nir_soil,
                 :sky_par_total, :sky_par_soil)
        summarize(name, getproperty(batches, name))
    end
    for prefix in ("", "sky_"), band in (:nir, :par)
        total = getproperty(batches, Symbol(prefix, band, "_total"))
        soil = getproperty(batches, Symbol(prefix, band, "_soil"))
        derived = _report_components(tag, band, total, soil)
        for key in (:veg, :added, :absorbed)
            summarize(Symbol(prefix, band, "_", key), getproperty(derived, key))
        end
    end
    ref = (; scene=tag, paths=sum(batches.n), estimates...)
    # Check gross discrepancies at five standard errors across all scenes.
    for (name, exact) in ((:escape_uniform, uniform_escape), (:square_W, 5.99474687095))
        se = getproperty(ref, Symbol(name, "_half95")) / t95
        abs(getproperty(ref, name) - exact) <= 5 * se ||
            throw(ArgumentError("$tag failed the $name control"))
    end
    return ref
end

function _report_comparison(folder, tag, ref, repeats, first_fraction)
    samples = _report_table(joinpath(folder, "runs-$tag.csv"))
    all(==(tag), samples.scene) || throw(ArgumentError("scene mismatch for $tag"))
    grids = ("turtle16", "turtle46", "rings64", "fibonacci64")
    stops = ((0.01, 20), (0.001, 100), (0.0001, 100))
    settings = [(g, t, cap) for g in grids for (t, cap) in stops]
    config(row) = (row.grid, row.threshold, row.max_iter)
    Set(config(r) for r in samples) == Set(settings) ||
        throw(ArgumentError("incomplete grid or unexpected settings in $tag"))

    rows = NamedTuple[]
    for (grid, threshold, max_iter) in settings
        group = [r for r in samples if config(r) == (grid, threshold, max_iter)]
        sort([r.rep for r in group]) == 1:repeats ||
            throw(ArgumentError("missing or duplicate samples in $tag, $grid"))
        first_run = first(group)
        for key in (:it, :nmiss, :nir_total, :nir_soil, :par_total, :par_soil)
            estimate = getproperty(first_run, key)
            all(r -> isapprox(getproperty(r, key), estimate; rtol=1e-10), group) ||
                throw(ArgumentError("non-reproducible $key in $tag, $grid"))
        end
        all(r -> iszero(r.compile_s), group) || throw(ArgumentError("repeat with a warm process"))
        errors = Pair{Symbol,Float64}[]
        for band in (:nir, :par)
            total = getproperty(first_run, Symbol(band, "_total"))
            soil = getproperty(first_run, Symbol(band, "_soil"))
            components = _report_components(tag, band, total, soil)
            for (key, estimate) in pairs(components)
                # For sky-launched paths normalize by incoming plot energy.
                # Subtract the solver's own order zero before scaling 'added'.
                for (prefix, scale) in (("", 1.0), ("sky_", first_fraction))
                    name = Symbol(prefix, band, "_", key)
                    value = getproperty(ref, name)
                    value > 0 || throw(ArgumentError("zero reference for $name in $tag"))
                    push!(errors, Symbol(name, "_error_pct") => 100 * (scale * estimate / value - 1))
                end
            end
        end
        push!(rows, (; scene=tag, grid, threshold, max_iter, iterations=first_run.it,
            unconverged=first_run.nmiss, errors..., remaining_nir_pct=100 * first_run.nir_residual,
            empty_s=median(r.empty_s for r in group), reusable_s=median(r.reusable_s for r in group),
            cache_bytes=median(r.cache_bytes for r in group)))
    end
    return rows
end

"""
    report(folder, repeats=3, scenes=nothing)

Check the recorded tracer batches and repeated solver runs, then regenerate
the reference, interception and accuracy tables in `folder`. Supply `scenes`
to check that the primary table covers exactly the expected set of scenes.
"""
function report(folder, repeats=3, scenes=nothing)
    repeats > 0 || throw(ArgumentError("repeats must be positive"))
    settings = TOML.parsefile(joinpath(folder, "settings.toml"))
    primary = _report_table(joinpath(folder, "primary.csv"))
    tags = unique(primary.scene)
    isnothing(scenes) || Set(tags) == Set(scenes) || throw(ArgumentError("missing or unexpected scene"))
    comparison, references, interception = NamedTuple[], NamedTuple[], NamedTuple[]
    for tag in tags
        inputs = [r for r in primary if r.scene == tag]
        expected = Set((p, a) for p in (0.01, 0.02) for a in (true, false))
        length(inputs) == 4 && Set((r.pixel, r.area_ratio) for r in inputs) == expected ||
            throw(ArgumentError("$tag needs both pitches and both area corrections"))
        ref = _report_reference(folder, tag, first(inputs).escape_uniform)
        push!(references, ref)
        for row in inputs
            push!(interception, (; scene=tag, pixel_m=row.pixel, row.area_ratio, row.first_veg,
                mc_first_veg=ref.first_veg, first_veg_delta_pp=100 * (row.first_veg - ref.first_veg),
                closure_pct=100 * row.closure))
        end
        base = only(r for r in inputs if
            r.area_ratio == settings["area_ratio"] && r.pixel == settings["pixel_m"])
        base.input_J > 0 || throw(ArgumentError("invalid incident energy in $tag"))
        append!(comparison, _report_comparison(folder, tag, ref, repeats, base.first_J / base.input_J))
    end
    CSV.write(joinpath(folder, "reference.csv"), references)
    CSV.write(joinpath(folder, "interception.csv"), interception)
    CSV.write(joinpath(folder, "accuracy.csv"), comparison)
    @info "Compared Monte Carlo and solver outputs" scenes=length(tags) configurations=length(comparison)
    return nothing
end
