# Only requested receivers need a first moment and its denominator. Indices
# belong to this scene's raster rows, never to the source plant's MTG.
struct _DirectionalPAR
    ids::Vector{Int}
    rows::Vector{Int}
    moments::Vector{_LightVector}
    power::Vector{Float64}
end

_directional_par(cache, ::Nothing) = nothing

function _directional_par(cache, selection)
    cache.resolved_interception_backend isa Union{RasterCPUBackend,RasterGPUBackend} || throw(ArgumentError(
        "light_vector_nodes requires a raster CPU or GPU interception backend."))
    geometry = cache.prepared.geometry
    ids = if selection === :all
        copy(geometry.node_ids)
    elseif (selection isa Tuple || selection isa AbstractVector) &&
           all(x -> x isa Integer && !(x isa Bool), selection)
        allunique(selection) || throw(ArgumentError("duplicate light_vector_nodes"))
        Int[id for id in selection]
    elseif (selection isa Tuple || selection isa AbstractVector) && all(x -> x isa Symbol, selection)
        types = String.(selection)
        metadata = cache.node_metadata
        if metadata !== nothing
            Int[metadata.node_id[i] for i in eachindex(metadata.type) if metadata.type[i] in types]
        else
            filter(geometry.node_ids) do id
                i = geometry.node_index[id]
                _node_metadata_display_type(cache.models, geometry.node_group_by_index[i],
                                            geometry.node_type_by_index[i]) in types
            end
        end
    else
        throw(ArgumentError("light_vector_nodes expects :all, geometry IDs or organ types such as (:Bud,)"))
    end
    rows = map(ids) do id
        get(geometry.node_index, id) do
            throw(ArgumentError("light_vector_nodes contains unknown geometry ID $id"))
        end
    end
    return _DirectionalPAR(ids, rows, zeros(_LightVector, length(ids)), zeros(length(ids)))
end

@inline _accumulate_direction!(::Nothing, sector, flux, area, scale) = nothing

function _accumulate_direction!(out::_DirectionalPAR, sector, flux, area, scale)
    iszero(flux) && return
    # TurtleSector also accepts arbitrary coordinate containers. Recover
    # the concrete vector once per sector, outside the receiver loop.
    raw = sector.direction
    v = raw isa _LightVector ? raw : _LightVector(raw)::_LightVector
    direction = v / norm(v)
    # Sector weights and incidence angles are already in the flux and the
    # visible projected area. Do not apply a second cosine or solid angle.
    @inbounds for k in eachindex(out.rows)
        power = flux * (Float64(area[out.rows[k]]) * scale)
        power > 0 || continue
        out.power[k] += power
        out.moments[k] += power * direction
    end
    return nothing
end

@inline _finish_directions(::Nothing, responses, turtle, fluxes) = (nothing, nothing)

function _finish_directions(out::_DirectionalPAR, responses, turtle, fluxes)
    # Both streaming paths accumulated in the projection loop. Cached
    # responses can have an unused sun column, so follow the current sky.
    if responses !== nothing
        areas = responses.dense.projected_area_by_sector
        for i in eachindex(fluxes.par)
            _accumulate_direction!(out, turtle.sectors[i], fluxes.par[i], view(areas, :, i), 1.0)
        end
    end
    vectors = Dict{Int,_LightVector}()
    powers = Dict{Int,Float64}()
    sizehint!(vectors, length(out.ids))
    sizehint!(powers, length(out.ids))
    for (i,id) in pairs(out.ids)
        weight = out.power[i]
        powers[id] = weight
        vectors[id] = iszero(weight) ? zero(_LightVector) : out.moments[i] / weight
    end
    return vectors, powers
end

_light_vector_power(step::LightStepResult, id) = step.directional_par_power[id]
