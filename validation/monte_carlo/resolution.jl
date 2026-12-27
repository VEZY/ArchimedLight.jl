"""
    refine(out)

Compare the complete energy transfer from the sky at 1 and 2 cm with
Fibonacci 64, a stopping ratio of 0.001 and both area correction settings.
Reuse the independent sky samples. Skip palms to keep memory bounded.
This is an accuracy check only.
"""
function refine(out)
    reference = CSV.File(joinpath(out, "reference.csv"))
    rows = NamedTuple[]
    for r in reference
        name = String(r.scene)
        name == "elaeis_two_plants" && continue
        base = E.load_case(name)
        for pixel in (0.02, 0.01), area_ratio in (true, false)
            options = E.AL.LightOptions(base.options; area_ratio, pixel_size=pixel)
            case = merge(base, (; options))
            source = E.primary(case; area_ratio, pixel)
            m = E.measure(case, source, :fibonacci64, 0.001, 100, 0)
            @assert m.nmiss == 0
            scale = source.stats.first_J / source.stats.input_J
            relative(value, ref) = 100 * (scale * value / ref - 1)
            push!(rows, (; scene=name, area_ratio, pixel,
                sky_nir_total_error_pct=relative(m.nir_total, r.sky_nir_total),
                sky_nir_veg_error_pct=relative(m.nir_total - m.nir_soil, r.sky_nir_veg),
                sky_par_total_error_pct=relative(m.par_total, r.sky_par_total),
                sky_par_veg_error_pct=relative(m.par_total - m.par_soil, r.sky_par_veg)))
        end
        CSV.write(joinpath(out, "resolution-errors.csv"), rows)
    end
    return rows
end
