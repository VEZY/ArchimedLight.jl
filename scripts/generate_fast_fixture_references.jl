#!/usr/bin/env julia

using ArchimedLight
using PlantGeom
using CSV
using CairoMakie

include(joinpath(dirname(@__DIR__), "test", "fast_fixture_support.jl"))

function _component_rows(scene, models, options, step)
    values = _source_topology_area_q(scene, models, options, step)
    return [
        (; step_number=0, source_topology_id, object_id, values[(source_topology_id, object_id)]...)
        for (source_topology_id, object_id) in sort!(collect(keys(values)))
    ]
end

function write_case(case_name::String)
    case_root = joinpath(dirname(@__DIR__), "test", "fast_fixtures", case_name)
    config_path = joinpath(case_root, "input", "config.yml")
    options, scene, meteo, models = ArchimedLight.read_config(config_path)
    step = first(ArchimedLight.run_light_series(scene, models, meteo, options))

    # Preserve the historical clipped-ground references for the finite scene.
    folder = case_name == "simpleplant_16_notoric" ? "expected_perpendicular" : "expected"
    expected_root = joinpath(case_root, folder)
    mkpath(expected_root)

    csv_path = joinpath(expected_root, "component_values.csv")
    CSV.write(csv_path, _component_rows(scene, models, options, step); delim=';')

    png_path = joinpath(expected_root, "ri_par_f_step0.png")
    fig = _render_ri_par_f_figure(scene, models, options, step; title="$(case_name) | Ri_PAR_f")
    save(png_path, fig)

    println("updated ", case_name)
    println("  ", csv_path)
    println("  ", png_path)
end

for case_name in ("simpleplant_16_notoric", "simpleplant_16_toric")
    write_case(case_name)
end
