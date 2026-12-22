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

end
