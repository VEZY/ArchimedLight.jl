module ArchimedLightSkyDomesExt

import ArchimedLight as AL
import SkyDomes as SD

const FixedModel = Union{SD.StandardSky,SD.UniformSky,SD.CIE,SD.ArchimedSky}
struct FixedDiffuseSky
    weights::Vector{Float64}
end

struct WeatherArchimedSky{D}
    dome::D
    alpha::Float64
end

# SkyDomes returns horizontal irradiance, including the cosine and solid angle.
# A unit diffuse band therefore gives the weights for every ArchimedLight band.
_unit_sky(model, dome, alpha) =
    SD.discrete_sky(; Idir=0.0, Idif=1.0, sky_model=model, dome_method=dome, alpha)

function _weights(sky)
    weights = first.(SD.sector_irradiance(sky))
    all(w -> isfinite(w) && w >= 0.0, weights) && sum(weights) ≈ 1.0 ||
        throw(ArgumentError("SkyDomes returned invalid diffuse irradiance weights."))
    return weights
end

function AL._prepare_diffuse_sky(
    model::Union{FixedModel,Type{<:FixedModel}}, options::AL.LightOptions,
)
    options.java_logged_turtle_dirs && throw(ArgumentError(
        "SkyDomes requires the standard turtle directions. Set java_logged_turtle_dirs=false.",
    ))
    n = options.turtle_sectors
    dome = SD.turtle(n)
    alpha = mod(90.0 - options.scene_rotation_deg, 360.0)
    # Verify sector ordering once, including for the time-varying model.
    sky = _unit_sky(model, dome, alpha)
    SD.sector_directions(sky) == AL._java_turtle_incoming(n) || throw(ArgumentError(
        "SkyDomes and ArchimedLight disagree on the directions of the $n-sector turtle.",
    ))
    return model === SD.ArchimedSky ? WeatherArchimedSky(dome, alpha) : FixedDiffuseSky(_weights(sky))
end

AL._diffuse_weights(plan::FixedDiffuseSky, sky, turtle, sky_ids, options) = plan.weights

function AL._diffuse_weights(plan::WeatherArchimedSky, sky, turtle, sky_ids, options)
    # With a unit diffuse input, passing the type directly would force a
    # diffuse fraction of one. Use the actual fraction at this solar substep.
    model = SD.ArchimedSky(;
        theta_sun=90.0 - sky.sun_elevation_deg,
        phi_sun=sky.sun_azimuth_deg,
        diffuse_fraction=sky.diffuse_fraction,
    )
    return _weights(_unit_sky(model, plan.dome, plan.alpha))
end

# SkyDomes 1.1 supplies diffuse models but cannot label a precomputed sky.
# Never infer the order of bands from their values or positions.
function _prescribed_inputs(sky, names, options)
    names in ((:PAR, :NIR), (:NIR, :PAR)) || throw(ArgumentError(
        "Use named PAR and NIR inputs to discrete_sky, for example " *
        "Idir=(PAR=200.0, NIR=250.0), Idif=(PAR=50.0, NIR=60.0), in W m⁻².",
    ))
    iszero(SD.soil_slope(sky).alpha_soil) || throw(ArgumentError(
        "ArchimedLight requires horizontal irradiance. Set alpha_soil=0 in discrete_sky.",
    ))
    alpha = mod(90.0 - options.scene_rotation_deg, 360.0)
    abs(rem(SD.x_azimuth(sky) - alpha, 360.0, RoundNearest)) <= 1e-10 ||
        throw(ArgumentError("Sky and scene orientations differ. Use alpha=$alpha in discrete_sky."))

    directions = SD.sector_directions(sky)
    weights = SD.sector_weights(sky)
    kinds = SD.sector_kinds(sky)
    values = SD.sector_irradiance(sky)
    n = length(sky)
    length(directions) == length(weights) == length(kinds) == length(values) == n ||
        throw(ArgumentError("SkyDomes sector arrays must have the same length."))
    :sky in kinds || throw(ArgumentError(
        "ArchimedLight requires diffuse sectors. A sun-only DiscreteSky has none.",
    ))
    # The per-sector irradiances already include solid angle and projection.
    sectors = [AL.TurtleSector(i, directions[i], weights[i], kinds[i]) for i in 1:n]
    par, nir = first(names) == :PAR ? (1, 2) : (2, 1)
    fluxes = AL.DirectionalFluxes(collect(1:n), getindex.(values, par), getindex.(values, nir))
    return AL.TurtleGrid(sectors), fluxes
end

"""
    run_light(sim, sky::SkyDomes.DiscreteSky; step_duration_seconds, light_vector_nodes=nothing)

Run one step with a horizontal sky containing named `PAR` and `NIR` irradiances
in W m⁻². Supply at least one diffuse sector and use `all_in_turtle=false`
for a separate sun. Set `alpha=90 - sim.options.scene_rotation_deg` when building
the sky. Its sector irradiances bypass the weather-based diffuse model.
"""
function AL.run_light(
    sim::AL.LightSimulation, sky::SD.DiscreteSky;
    step_duration_seconds=nothing, light_vector_nodes=nothing,
)
    isdefined(SD, :waveband_names) || throw(ArgumentError(
        "A precomputed sky requires SkyDomes with waveband_names support. " *
        "With SkyDomes 1.1.0, use sky_model on LightSimulation or read_simulation.",
    ))
    turtle, fluxes = _prescribed_inputs(sky, SD.waveband_names(sky), sim.options)
    return AL._run_light_prescribed(sim, turtle, fluxes; step_duration_seconds, light_vector_nodes)
end

end
