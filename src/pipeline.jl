function _zero_float_node_dict(node_ids)
    out = Dict{Int,Float64}()
    sizehint!(out, length(node_ids))
    for nid in node_ids
        out[nid] = 0.0
    end
    return out
end

function _zero_spectral_node_values(node_ids)
    SpectralNodeValues(
        _zero_float_node_dict(node_ids),
        _zero_float_node_dict(node_ids),
    )
end

function _zero_initial_total_spectral_node_values(node_ids)
    InitialTotalSpectralNodeValues(
        _zero_spectral_node_values(node_ids),
        _zero_spectral_node_values(node_ids),
    )
end

function _zero_budget_components(node_ids)
    return (
        incident_flux=_zero_initial_total_spectral_node_values(node_ids),
        incident_energy=_zero_initial_total_spectral_node_values(node_ids),
        absorbed_flux=_zero_initial_total_spectral_node_values(node_ids),
        absorbed_energy=_zero_initial_total_spectral_node_values(node_ids),
    )
end

function _store_node_budget!(
    budget,
    nid::Int,
    area::Float64,
    par0::Float64,
    nir0::Float64,
    par_scat::Float64,
    nir_scat::Float64,
    abs_par::Float64,
    abs_nir::Float64,
    step_duration_seconds::Float64,
)
    ri_par_0_f = par0 / area
    ri_nir_0_f = nir0 / area
    ri_par_f = (par0 + par_scat) / area
    ri_nir_f = (nir0 + nir_scat) / area

    budget.incident_flux.initial.par[nid] = ri_par_0_f
    budget.incident_flux.initial.nir[nid] = ri_nir_0_f
    budget.incident_flux.total.par[nid] = ri_par_f
    budget.incident_flux.total.nir[nid] = ri_nir_f

    budget.incident_energy.initial.par[nid] = par0 * step_duration_seconds
    budget.incident_energy.initial.nir[nid] = nir0 * step_duration_seconds
    budget.incident_energy.total.par[nid] = (par0 + par_scat) * step_duration_seconds
    budget.incident_energy.total.nir[nid] = (nir0 + nir_scat) * step_duration_seconds

    budget.absorbed_flux.initial.par[nid] = ri_par_0_f * abs_par
    budget.absorbed_flux.initial.nir[nid] = ri_nir_0_f * abs_nir
    budget.absorbed_flux.total.par[nid] = ri_par_f * abs_par
    budget.absorbed_flux.total.nir[nid] = ri_nir_f * abs_nir
    budget.absorbed_energy.initial.par[nid] = par0 * abs_par * step_duration_seconds
    budget.absorbed_energy.initial.nir[nid] = nir0 * abs_nir * step_duration_seconds
    budget.absorbed_energy.total.par[nid] = (par0 + par_scat) * abs_par * step_duration_seconds
    budget.absorbed_energy.total.nir[nid] = (nir0 + nir_scat) * abs_nir * step_duration_seconds
    return nothing
end

function _scale_extra_band_energy(extra_q_per_band, step_duration_seconds::Float64)
    Dict{String,Dict{Int,Float64}}(
        band => Dict{Int,Float64}(nid => value * step_duration_seconds for (nid, value) in values)
        for (band, values) in extra_q_per_band
    )
end

"""
    integrate_light(scene, models, first, scat, options; meteo_row=nothing, step_duration_seconds=nothing, check_boundaries=options.check_meteo_boundaries, ...)::LightBudget

Combine first-order interception and scattering into per-node incident and
absorbed light budgets.

The result stores both irradiance-style outputs (`*_f`, W m^-2) and energy
outputs (`*_q`, J component^-1 timestep^-1), plus optional extra-waveband
energies when they were carried through the pipeline.
"""
function integrate_light(
    scene::PlantGeom.SceneGeometry,
    models::LightModels,
    first::FirstOrderResult,
    scat::Union{Nothing,ScatteringResult},
    options::LightOptions;
    meteo_row=nothing,
    extra_initial_energy_per_band::Dict{String,Dict{Int,Float64}}=Dict{String,Dict{Int,Float64}}(),
    extra_energy_per_band::Dict{String,Dict{Int,Float64}}=Dict{String,Dict{Int,Float64}}(),
    extra_emitter_escaped_power_per_band::Dict{String,Dict{Int,Float64}}=Dict{String,Dict{Int,Float64}}(),
    step_duration_seconds::Union{Nothing,Float64}=nothing,
    component_area_per_node::Union{Nothing,Dict{Int,Float64}}=nothing,
    absorption_par_per_node::Union{Nothing,Dict{Int,Float64}}=nothing,
    absorption_nir_per_node::Union{Nothing,Dict{Int,Float64}}=nothing,
    check_boundaries::Bool=options.check_meteo_boundaries,
)
    dt_seconds =
        if step_duration_seconds !== nothing
            _duration_seconds_strict(
                step_duration_seconds;
                field_name="step_duration_seconds",
            )
        elseif meteo_row !== nothing
            _resolved_meteo_step_or_error(
                meteo_row,
                options;
                check_boundaries=check_boundaries,
            ).duration_seconds
        else
            error("integrate_light requires `step_duration_seconds` or a resolvable `meteo_row`.")
        end
    area_map = component_area_per_node === nothing ? _interception_area_per_node_local(scene, models, options) : component_area_per_node
    abs_par_map = absorption_par_per_node === nothing ? _node_absorptance_per_band(scene, models, options, "PAR") : absorption_par_per_node
    abs_nir_map = absorption_nir_per_node === nothing ? _node_absorptance_per_band(scene, models, options, "NIR") : absorption_nir_per_node
    default_abs_par = clamp(1.0 - options.scattering_coeff_par, 0.0, 1.0)
    default_abs_nir = clamp(1.0 - options.scattering_coeff_nir, 0.0, 1.0)

    emitter_escaped_power_per_band = Dict{String,Dict{Int,Float64}}(
        "PAR" => first.emitter_escaped_power.par,
        "NIR" => first.emitter_escaped_power.nir,
    )
    for (band, values) in extra_emitter_escaped_power_per_band
        emitter_escaped_power_per_band[uppercase(band)] = values
    end

    dense_first = first.dense
    dense_scat = scat === nothing ? nothing : scat.dense
    if dense_first !== nothing &&
       (dense_scat === nothing || dense_scat.node_ids == dense_first.node_ids)
        node_ids = dense_first.node_ids
        budget = _zero_budget_components(node_ids)
        pa0 = dense_first.projected_area_per_node
        par0 = dense_first.incident_power.par
        nir0 = dense_first.incident_power.nir
        scat_par = dense_scat === nothing ? nothing : dense_scat.added_power.par
        scat_nir = dense_scat === nothing ? nothing : dense_scat.added_power.nir

        @inbounds for i in eachindex(node_ids)
            nid = node_ids[i]
            pa = get(area_map, nid, pa0[i])
            pa = max(pa, eps(Float64))
            ps = scat_par === nothing ? 0.0 : scat_par[i]
            ns = scat_nir === nothing ? 0.0 : scat_nir[i]
            abs_par = clamp(get(abs_par_map, nid, default_abs_par), 0.0, 1.0)
            abs_nir = clamp(get(abs_nir_map, nid, default_abs_nir), 0.0, 1.0)
            _store_node_budget!(budget, nid, pa, par0[i], nir0[i], ps, ns, abs_par, abs_nir, dt_seconds)
        end

        return LightBudget(
            budget.incident_flux,
            budget.incident_energy,
            budget.absorbed_flux,
            budget.absorbed_energy,
            _scale_extra_band_energy(extra_initial_energy_per_band, dt_seconds),
            _scale_extra_band_energy(extra_energy_per_band, dt_seconds),
            _scale_extra_band_energy(emitter_escaped_power_per_band, dt_seconds),
        )
    end

    node_ids = collect(keys(first.projected_area_per_node))
    budget = _zero_budget_components(node_ids)
    for nid in node_ids
        pa = get(area_map, nid, get(first.projected_area_per_node, nid, 0.0))
        pa = max(pa, eps(Float64))
        p0 = get(first.incident_power.par, nid, 0.0)
        n0 = get(first.incident_power.nir, nid, 0.0)
        ps = scat === nothing ? 0.0 : get(scat.added_power.par, nid, 0.0)
        ns = scat === nothing ? 0.0 : get(scat.added_power.nir, nid, 0.0)
        abs_par =
            clamp(get(abs_par_map, nid, default_abs_par), 0.0, 1.0)
        abs_nir =
            clamp(get(abs_nir_map, nid, default_abs_nir), 0.0, 1.0)

        _store_node_budget!(budget, nid, pa, p0, n0, ps, ns, abs_par, abs_nir, dt_seconds)
    end

    return LightBudget(
        budget.incident_flux,
        budget.incident_energy,
        budget.absorbed_flux,
        budget.absorbed_energy,
        _scale_extra_band_energy(extra_initial_energy_per_band, dt_seconds),
        _scale_extra_band_energy(extra_energy_per_band, dt_seconds),
        _scale_extra_band_energy(emitter_escaped_power_per_band, dt_seconds),
    )
end

struct DenseNodeMap{T}
    node_ids::Vector{Int}
    values::Vector{T}
    active_indices::Vector{Int}
end

Base.eltype(::Type{DenseNodeMap{T}}) where {T} = Pair{Int,T}

function _dense_node_map_active_indices(values::Vector{T}) where {T}
    active = Int[]
    sizehint!(active, min(length(values), 64))
    @inbounds for i in eachindex(values)
        iszero(values[i]) && continue
        push!(active, i)
    end
    return active
end

DenseNodeMap(node_ids::Vector{Int}, values::Vector{T}) where {T} =
    DenseNodeMap{T}(node_ids, values, _dense_node_map_active_indices(values))

function Base.iterate(map::DenseNodeMap{T}, state::Int=1) where {T}
    state > length(map.active_indices) && return nothing
    idx = map.active_indices[state]
    @inbounds v = map.values[idx]
    @inbounds nid = map.node_ids[idx]
    return ((nid, v), state + 1)
end

@inline Base.length(map::DenseNodeMap) = length(map.active_indices)
@inline _active_indices(map::DenseNodeMap) = map.active_indices

function _dense_node_map(values::Vector{T}, geometry::InterceptionSceneData) where {T}
    return DenseNodeMap(geometry.node_ids, values)
end

struct DenseSectorResponseStorage
    projected_area_by_sector::Matrix{Float64}
    projected_area_active_indices::Vector{Int}
    projected_area_active_offsets::Vector{Int}
    hits_all_sectors::Vector{Int}
    emitter_incident_power_par::Vector{Float64}
    emitter_incident_power_par_active::Vector{Int}
    emitter_incident_power_nir::Vector{Float64}
    emitter_incident_power_nir_active::Vector{Int}
    device_cache::IdDict{Any,Any}
end

struct SectorResponsesCache
    prepared::PreparedInterceptionData
    dense::DenseSectorResponseStorage
    node_ids::Vector{Int}
    emitter_incident_power_par::DenseNodeMap{Float64}
    emitter_incident_power_nir::DenseNodeMap{Float64}
    emitter_escaped_power_par::DenseNodeMap{Float64}
    emitter_escaped_power_nir::DenseNodeMap{Float64}
    emitter_transfer::Union{Nothing,EmitterTransferResult}
    scattering_topology::Union{Nothing,ScatteringTopologyCache}
    sky_visible_sum::Union{Nothing,Vector{Float64}}
end

function _dense_sector_response_storage(
    projected_area_by_sector::Matrix{Float64},
    projected_area_active_indices::Vector{Int},
    projected_area_active_offsets::Vector{Int},
    hits_all_sectors::Vector{Int},
    emitter_incident_power_par::DenseNodeMap{Float64},
    emitter_incident_power_nir::DenseNodeMap{Float64},
)
    return DenseSectorResponseStorage(
        projected_area_by_sector,
        projected_area_active_indices,
        projected_area_active_offsets,
        hits_all_sectors,
        emitter_incident_power_par.values,
        _active_indices(emitter_incident_power_par),
        emitter_incident_power_nir.values,
        _active_indices(emitter_incident_power_nir),
        IdDict{Any,Any}(),
    )
end

@inline _sector_count(responses::SectorResponsesCache) = size(responses.dense.projected_area_by_sector, 2)
@inline _sector_area_value(responses::SectorResponsesCache, sector_idx::Int, node_idx::Int) =
    responses.dense.projected_area_by_sector[node_idx, sector_idx]
@inline function _sector_active_indices(responses::SectorResponsesCache, sector_idx::Int)
    offsets = responses.dense.projected_area_active_offsets
    first_idx = offsets[sector_idx]
    last_idx = offsets[sector_idx+1] - 1
    return @view responses.dense.projected_area_active_indices[first_idx:last_idx]
end
@inline _hits_all_sectors(responses::SectorResponsesCache) = responses.dense.hits_all_sectors
@inline _emitter_incident_power_par(responses::SectorResponsesCache) = responses.dense.emitter_incident_power_par
@inline _emitter_incident_power_nir(responses::SectorResponsesCache) = responses.dense.emitter_incident_power_nir
@inline _emitter_incident_power_par_active(responses::SectorResponsesCache) =
    responses.dense.emitter_incident_power_par_active
@inline _emitter_incident_power_nir_active(responses::SectorResponsesCache) =
    responses.dense.emitter_incident_power_nir_active

function _sector_projected_area_pairs(responses::SectorResponsesCache, sector_idx::Int)
    node_ids = responses.node_ids
    active = _sector_active_indices(responses, sector_idx)
    values = responses.dense.projected_area_by_sector
    return ((node_ids[j], values[j, sector_idx]) for j in active)
end

function _sector_responses_host_bytes(responses::SectorResponsesCache)
    dense = responses.dense
    return sizeof(responses.node_ids) +
           (responses.sky_visible_sum === nothing ? 0 : _cache_vector_retained_bytes(responses.sky_visible_sum)) +
           sizeof(dense.projected_area_by_sector) +
           sizeof(dense.projected_area_active_indices) +
           sizeof(dense.projected_area_active_offsets) +
           sizeof(dense.hits_all_sectors) +
           sizeof(dense.emitter_incident_power_par) +
           sizeof(dense.emitter_incident_power_par_active) +
           sizeof(dense.emitter_incident_power_nir) +
           sizeof(dense.emitter_incident_power_nir_active)
end

function _store_sector_area_and_active_indices!(
    projected_area_by_sector::Matrix{Float64},
    active_indices::Vector{Int},
    active_offsets::Vector{Int},
    sector_idx::Int,
    values::AbstractVector{<:Real},
    scale::Float64=1.0,
)
    @inbounds for i in eachindex(values)
        v = Float64(values[i]) * scale
        projected_area_by_sector[i, sector_idx] = v
        v == 0.0 && continue
        push!(active_indices, i)
    end
    active_offsets[sector_idx+1] = length(active_indices) + 1
    return active_indices
end

function _dense_sector_float(values::Dict{Int,Float64}, geometry::InterceptionSceneData)
    out = zeros(Float64, length(geometry.node_ids))
    for (nid, v) in values
        out[geometry.node_index[nid]] = v
    end
    return _dense_node_map(out, geometry)
end

function _dense_sector_int(values::Dict{Int,Int}, geometry::InterceptionSceneData)
    out = zeros(Int, length(geometry.node_ids))
    for (nid, v) in values
        out[geometry.node_index[nid]] = v
    end
    return _dense_node_map(out, geometry)
end

function _dense_emitter_power(
    transfer::Union{Nothing,EmitterTransferResult},
    prepared::PreparedInterceptionData,
    ;
    emitter_band_par::Union{Nothing,AbstractString}="PAR",
    emitter_band_nir::Union{Nothing,AbstractString}="NIR",
)
    geometry = prepared.geometry
    incident_par = zeros(Float64, length(geometry.node_ids))
    incident_nir = zeros(Float64, length(geometry.node_ids))
    escaped_par = zeros(Float64, length(geometry.node_ids))
    escaped_nir = zeros(Float64, length(geometry.node_ids))
    if transfer !== nothing
        _accumulate_emitter_band_power!(
            incident_par,
            escaped_par,
            transfer,
            _emitter_band_power_by_index(prepared, emitter_band_par),
            geometry,
        )
        _accumulate_emitter_band_power!(
            incident_nir,
            escaped_nir,
            transfer,
            _emitter_band_power_by_index(prepared, emitter_band_nir),
            geometry,
        )
    end
    return (
        _dense_node_map(incident_par, geometry),
        _dense_node_map(incident_nir, geometry),
        _dense_node_map(escaped_par, geometry),
        _dense_node_map(escaped_nir, geometry),
    )
end

function _turtle_cache_key(turtle::TurtleGrid, options::LightOptions)
    # The explicit sun moves independently of the fixed sky quadrature. Its
    # current response occupies one replaceable slot in the same cache entry.
    n_fixed = count(s -> s.source != :sun, turtle.sectors)
    h = hash((n_fixed, options.pixel_size, options.area_ratio))
    for s in turtle.sectors
        s.source == :sun && continue
        # Caller-defined grids can differ even below a pixel. Exact keys
        # also keep distinct solid-angle weights out of each other's cache.
        d = s.direction
        direction = d isa _LightVector ? d : _LightVector(d)::_LightVector
        h = hash((Tuple(direction), s.weight, s.source), h)
    end
    h
end

function _build_sector_responses(
    prepared::PreparedInterceptionData,
    scene::PlantGeom.SceneGeometry,
    models::LightModels,
    turtle::TurtleGrid,
    options::LightOptions;
    reserve_sun::Bool=false,
)
    n = length(turtle.sectors)
    geometry = prepared.geometry
    capacity = n + Int(reserve_sun)
    projected_area_by_sector = zeros(Float64, length(geometry.node_ids), capacity)
    projected_area_active_indices = Int[]
    projected_area_active_offsets = Vector{Int}(undef, capacity + 1)
    projected_area_active_offsets[1] = 1
    hits_all_sectors = zeros(Int, length(geometry.node_ids))
    emitter_sector_fraction = _lambertian_sector_fractions(turtle)
    emitter_received_fraction =
        isempty(prepared.emitter_nodes) ? nothing : Dict{Tuple{Int,Int},Float64}()
    emitter_observed_fraction =
        isempty(prepared.emitter_nodes) ? nothing : Dict{Tuple{Int,Int},Float64}()
    emitter_escaped_fraction =
        isempty(prepared.emitter_nodes) ? nothing : Dict{Int,Float64}()
    scattering_edge_counts = options.scattering ? Dict{UInt64,Float64}() : nothing
    scattering_weighted_hits = options.scattering ? Dict{Int,Float64}() : nothing
    scattering_weighted_hits_by_node = options.scattering ? zeros(Float64, length(geometry.node_ids)) : nothing
    scattering_scratch = options.scattering ? ScatteringStackScratch() : nothing
    opaque_ground = _prepared_opaque_ground_context(prepared)
    no_virtual_nodes = isempty(prepared.virtual_nodes)
    # When the shortwave areas already describe geometric visibility, the
    # cached path can recover the sky sum directly from the sector responses.
    sky_scratch = options.include_sky_fraction ? _sky_area_scratch(prepared, opaque_ground) : nothing
    sky_visible_sum = sky_scratch === nothing ? nothing : zeros(Float64, length(geometry.node_ids))

    hit_workspace = _raster_hit_workspace(prepared, options, opaque_ground)
    for i in 1:n
        sector = turtle.sectors[i]
        projection = _prepared_direction_projection(prepared, sector.direction, options, hit_workspace)
        sector_area = _first_order_visible_area(prepared, projection,
            sector.direction, options, opaque_ground)
        if sky_visible_sum !== nothing
            _accumulate_projected_sky!(sky_visible_sum, sector, sector_area,
                projection, prepared, options, sky_scratch)
        end
        _store_sector_area_and_active_indices!(
            projected_area_by_sector,
            projected_area_active_indices,
            projected_area_active_offsets,
            i,
            sector_area,
        )
        _accumulate_projection_hits!(hits_all_sectors, projection, geometry)
        if emitter_received_fraction !== nothing && emitter_sector_fraction[i] > 0.0
            emitter_edge_counts = Dict{UInt64,Int}()
            emitter_observed_edge_counts = Dict{UInt64,Int}()
            emitter_total_from = Dict{Int,Int}()
            _first_order_emitter_counts!(emitter_edge_counts, emitter_observed_edge_counts,
                emitter_total_from, projection, prepared, sector.direction, options, opaque_ground)
            _merge_emitter_direction_transfer!(
                emitter_received_fraction,
                emitter_observed_fraction,
                emitter_escaped_fraction,
                prepared.emitter_nodes,
                emitter_sector_fraction[i],
                emitter_edge_counts,
                emitter_observed_edge_counts,
                emitter_total_from,
            )
        end
        if scattering_edge_counts !== nothing && opaque_ground === nothing
            if projection isa DenseDirectionProjectionResult
                _accumulate_scattering_counts!(
                    scattering_edge_counts,
                    scattering_weighted_hits_by_node,
                    sector,
                    projection,
                    prepared.virtual_node_mask,
                    geometry.pavement_node_mask,
                    scattering_scratch;
                    node_ids=geometry.node_ids,
                    stacks_sorted=true,
                    no_virtual_nodes=no_virtual_nodes,
                )
            else
                _accumulate_scattering_counts!(
                    scattering_edge_counts,
                    scattering_weighted_hits,
                    sector,
                    projection,
                    prepared.virtual_nodes,
                    geometry.node_group,
                    scattering_scratch;
                    node_ids=geometry.node_ids,
                    stacks_sorted=true,
                )
            end
        end
    end
    emitter_transfer =
        emitter_received_fraction === nothing ? nothing :
        _finish_emitter_transfer(
            emitter_received_fraction,
            emitter_observed_fraction,
            emitter_escaped_fraction,
            prepared.emitter_nodes,
            emitter_sector_fraction,
        )
    scattering_topology =
        if scattering_edge_counts !== nothing
            opaque_ground !== nothing ? _opaque_ground_topology(scene, models, prepared, turtle, options, opaque_ground) : _build_scattering_topology_cache(
                scene,
                models,
                prepared,
                _edge_counts_from_packed(scattering_edge_counts),
                scattering_weighted_hits_by_node,
                scattering_weighted_hits,
            )
        else
            nothing
        end
    return _finish_sector_responses(
        prepared, projected_area_by_sector, projected_area_active_indices,
        projected_area_active_offsets, hits_all_sectors, emitter_transfer,
        scattering_topology, sky_visible_sum, reserve_sun,
    )
end

function _finish_sector_responses(
    prepared, projected_area_by_sector, projected_area_active_indices,
    projected_area_active_offsets, hits_all_sectors, emitter_transfer,
    scattering_topology, sky_visible_sum, reserve_sun,
)
    geometry = prepared.geometry
    if reserve_sun
        # Keep the solar index span fixed as well as its matrix column. This
        # bounds retained storage independently of the number of sun positions
        # visited and avoids reallocating the diffuse active-index prefix.
        append!(projected_area_active_indices, eachindex(geometry.node_ids))
        projected_area_active_offsets[end] = length(projected_area_active_indices) + 1
    end
    (
        emitter_incident_power_par,
        emitter_incident_power_nir,
        emitter_escaped_power_par,
        emitter_escaped_power_nir,
    ) = _dense_emitter_power(emitter_transfer, prepared)
    return SectorResponsesCache(
        prepared,
        _dense_sector_response_storage(
            projected_area_by_sector,
            projected_area_active_indices,
            projected_area_active_offsets,
            hits_all_sectors,
            emitter_incident_power_par,
            emitter_incident_power_nir,
        ),
        geometry.node_ids,
        emitter_incident_power_par,
        emitter_incident_power_nir,
        emitter_escaped_power_par,
        emitter_escaped_power_nir,
        emitter_transfer,
        scattering_topology,
        sky_visible_sum,
    )
end

function _build_sector_responses(scene::PlantGeom.SceneGeometry, models::LightModels, turtle::TurtleGrid, options::LightOptions)
    prepared = _prepare_interception_data(scene, models, options; include_budget_maps=true)
    return _build_sector_responses(prepared, scene, models, turtle, options)
end

# Both raster modes report horizontal projected area. The finite-scene
# raster converts its ray-normal pixel area back to this basis internally.
@inline function _sky_sector_weight(sector::TurtleSector)
    dz = Float64(sector.direction[3])::Float64
    return 2 * sector.weight * dz
end

function _sky_has_transmitting_geometry(prepared)
    return any(eachindex(prepared.node_transparency_by_index)) do i
        !prepared.virtual_node_mask[i] && !iszero(prepared.node_transparency_by_index[i])
    end
end

function _opaque_sky_area!(area, prepared, projection, options, zero_transparency; stacks_sorted=false)
    geometry = prepared.geometry
    return _visible_area_from_projection_dense!(area, projection, options, geometry.plotbox,
        prepared.virtual_node_mask, zero_transparency, geometry, stacks_sorted)
end

# Longwave sky view treats all real surfaces as opaque and two-sided.
# In the common case the first-order area already has those semantics.
function _sky_area_scratch(prepared, opaque_ground)
    opaque_ground === nothing && !_sky_has_transmitting_geometry(prepared) && return nothing
    area = zeros(Float64, length(prepared.geometry.node_ids))
    return (; area, zero_transparency=zero(area), stacks_sorted=opaque_ground === nothing)
end

function _accumulate_projected_sky!(sky_sum, sector, visible_area,
    projection, prepared, options, scratch)
    sector.source === :sky || return nothing
    if scratch !== nothing
        # Only the facet projection is sorted on the ground path.
        visible_area = _opaque_sky_area!(scratch.area, prepared, projection, options,
            scratch.zero_transparency; stacks_sorted=scratch.stacks_sorted)
    end
    _accumulate_scaled!(sky_sum, visible_area, _sky_sector_weight(sector))
    return nothing
end

function _sky_fraction_by_node(scene, node_ids, visible_sum)
    out = Dict{Int,Float64}()
    sizehint!(out, length(node_ids))
    @inbounds for (i, nid) in enumerate(node_ids)
        area = _scene_area(scene, nid, 0.0)
        # Coarse sky grids and pixel coverage can overestimate the visible area.
        # Bound only the final fraction, leaving the projected areas intact.
        out[nid] = area > 0.0 ? clamp(visible_sum[i] / area, 0.0, 1.0) : 0.0
    end
    return out
end

function _sky_fraction_from_sector_responses(
    scene::PlantGeom.SceneGeometry,
    responses::SectorResponsesCache,
    turtle::TurtleGrid,
)
    visible_sum = responses.sky_visible_sum
    if visible_sum === nothing
        visible_sum = zeros(Float64, length(responses.node_ids))
        for (i, sector) in enumerate(turtle.sectors)
            sector.source == :sky || continue
            weight = _sky_sector_weight(sector)
            @inbounds for j in _sector_active_indices(responses, i)
                visible_sum[j] += weight * _sector_area_value(responses, i, j)
            end
        end
    end
    return _sky_fraction_by_node(scene, responses.node_ids, visible_sum)
end

function _compute_sky_fraction(
    scene::PlantGeom.SceneGeometry,
    models::LightModels,
    turtle::TurtleGrid,
    options::LightOptions;
    prepared::Union{Nothing,PreparedInterceptionData}=nothing,
    responses_cache::Union{Nothing,SectorResponsesCache}=nothing,
)
    responses_cache === nothing ||
        return _sky_fraction_from_sector_responses(scene, responses_cache, turtle)

    prepared === nothing && (prepared = _prepare_interception_data(scene, models, options))
    node_ids = prepared.geometry.node_ids
    visible_sum = zeros(Float64, length(node_ids))
    opaque_area = similar(visible_sum)
    zero_transparency = zeros(Float64, length(node_ids))
    for sector in turtle.sectors
        sector.source == :sky || continue
        projection = _prepared_direction_projection(prepared, sector.direction, options)
        _opaque_sky_area!(opaque_area, prepared, projection, options, zero_transparency)
        _accumulate_scaled!(visible_sum, opaque_area, _sky_sector_weight(sector))
    end
    return _sky_fraction_by_node(scene, node_ids, visible_sum)
end

function _combine_sector_responses(
    responses::SectorResponsesCache,
    fluxes::DirectionalFluxes,
    materialize_public::Bool=true,
    ;
    emitter_band_par::Union{Nothing,AbstractString}="PAR",
    emitter_band_nir::Union{Nothing,AbstractString}="NIR",
)
    node_ids = responses.node_ids
    projected_area_per_node = zeros(Float64, length(node_ids))
    incident_power_par = zeros(Float64, length(node_ids))
    incident_power_nir = zeros(Float64, length(node_ids))
    hits_per_node = copy(_hits_all_sectors(responses))

    for i in eachindex(fluxes.par)
        pf = fluxes.par[i]
        nf = fluxes.nir[i]
        active_flux = (pf != 0.0) || (nf != 0.0)

        if active_flux
            @inbounds for j in _sector_active_indices(responses, i)
                pa = _sector_area_value(responses, i, j)
                projected_area_per_node[j] += pa
                pf != 0.0 && (incident_power_par[j] += pf * pa)
                nf != 0.0 && (incident_power_nir[j] += nf * pa)
            end
        end
    end

    (
        emitter_incident_power_par,
        emitter_incident_power_nir,
        emitter_escaped_power_par,
        emitter_escaped_power_nir,
    ) =
        emitter_band_par == "PAR" && emitter_band_nir == "NIR" ?
        (
            responses.emitter_incident_power_par,
            responses.emitter_incident_power_nir,
            responses.emitter_escaped_power_par,
            responses.emitter_escaped_power_nir,
        ) :
        _dense_emitter_power(
            responses.emitter_transfer,
            responses.prepared;
            emitter_band_par=emitter_band_par,
            emitter_band_nir=emitter_band_nir,
        )

    emitter_par = emitter_incident_power_par.values
    @inbounds for idx in _active_indices(emitter_incident_power_par)
        incident_power_par[idx] += emitter_par[idx]
    end
    emitter_nir = emitter_incident_power_nir.values
    @inbounds for idx in _active_indices(emitter_incident_power_nir)
        incident_power_nir[idx] += emitter_nir[idx]
    end

    return _first_order_result_from_dense(
        node_ids,
        projected_area_per_node,
        incident_power_par,
        incident_power_nir,
        hits_per_node,
        materialize_public;
        emitter_escaped_power=SpectralNodeValues(
            _emitter_source_node_map(responses.prepared, emitter_escaped_power_par.values),
            _emitter_source_node_map(responses.prepared, emitter_escaped_power_nir.values),
        ),
    )
end

function _combine_single_sector_response(
    responses::SectorResponsesCache,
    sector_idx::Int,
    band::String,
    materialize_public::Bool=false,
)
    node_ids = responses.node_ids
    projected_area_per_node = zeros(Float64, length(node_ids))
    incident_power_par = zeros(Float64, length(node_ids))
    incident_power_nir = zeros(Float64, length(node_ids))
    hits_per_node = copy(_hits_all_sectors(responses))

    target_power = uppercase(band) == "NIR" ? incident_power_nir : incident_power_par
    @inbounds for j in _sector_active_indices(responses, sector_idx)
        pa = _sector_area_value(responses, sector_idx, j)
        projected_area_per_node[j] = pa
        target_power[j] = pa
    end

    emitter_par = _emitter_incident_power_par(responses)
    @inbounds for idx in _emitter_incident_power_par_active(responses)
        incident_power_par[idx] += emitter_par[idx]
    end
    emitter_nir = _emitter_incident_power_nir(responses)
    @inbounds for idx in _emitter_incident_power_nir_active(responses)
        incident_power_nir[idx] += emitter_nir[idx]
    end

    return _first_order_result_from_dense(
        node_ids,
        projected_area_per_node,
        incident_power_par,
        incident_power_nir,
        hits_per_node,
        materialize_public,
    )
end

@inline function _accumulate_visible_stack_into!(
    projected_area_per_node::Vector{Float64},
    incident_power_par::Vector{Float64},
    incident_power_nir::Vector{Float64},
    projection::DenseDirectionProjectionResult,
    stack,
    options::LightOptions,
    pixel_area::Float64,
    virtual_node_mask::Vector{Bool},
    node_transparency_by_index::Vector{Float64},
    par_flux::Float64,
    nir_flux::Float64,
)
    @inbounds for hit in stack
        node_idx = _hit_node(hit)
        if virtual_node_mask[node_idx]
            ratio = _projection_area_ratio(projection, options, node_idx)
            pa = pixel_area * ratio
            projected_area_per_node[node_idx] += pa
            par_flux != 0.0 && (incident_power_par[node_idx] += par_flux * pa)
            nir_flux != 0.0 && (incident_power_nir[node_idx] += nir_flux * pa)
            continue
        end

        transparency = node_transparency_by_index[node_idx]
        intercepted_fraction = 1.0 - transparency
        if intercepted_fraction > 0.0
            ratio = _projection_area_ratio(projection, options, node_idx)
            pa = pixel_area * intercepted_fraction * ratio
            projected_area_per_node[node_idx] += pa
            par_flux != 0.0 && (incident_power_par[node_idx] += par_flux * pa)
            nir_flux != 0.0 && (incident_power_nir[node_idx] += nir_flux * pa)
        end
        transparency > 0.0 || break
    end
    return nothing
end

function _accumulate_dense_projection_first_order_and_scattering!(
    projected_area_per_node::Vector{Float64},
    incident_power_par::Vector{Float64},
    incident_power_nir::Vector{Float64},
    hits_per_node::Vector{Int},
    scattering_edge_counts::Dict{UInt64,Float64},
    scattering_weighted_hits_by_node::Vector{Float64},
    sector::TurtleSector,
    projection::DenseDirectionProjectionResult,
    prepared::PreparedInterceptionData,
    options::LightOptions,
    par_flux::Float64,
    nir_flux::Float64,
    scratch::ScatteringStackScratch,
    stacks_sorted::Bool=false,
)
    geometry = prepared.geometry
    @inbounds for i in eachindex(projection.node_hits)
        hits_per_node[i] += projection.node_hits[i]
    end
    weight = _scattering_direction_weight(sector)
    _accumulate_weighted_hits!(scattering_weighted_hits_by_node, projection, weight)
    directional_edges = empty!(scratch.directional_edges)
    active_flux = par_flux != 0.0 || nir_flux != 0.0
    pixel_area = _projection_pixel_area(options, geometry.plotbox)
    no_virtual_nodes = isempty(prepared.virtual_nodes)
    @inbounds for stack in values(projection.pixel_hits)
        n_hits = length(stack)
        n_hits == 0 && continue
        stacks_sorted || _sort_hit_stack!(stack)
        if active_flux
            _accumulate_visible_stack_into!(
                projected_area_per_node,
                incident_power_par,
                incident_power_nir,
                projection,
                stack,
                options,
                pixel_area,
                prepared.virtual_node_mask,
                prepared.node_transparency_by_index,
                par_flux,
                nir_flux,
            )
        end
        if weight > 0.0 && n_hits > 1
            if no_virtual_nodes
                _accumulate_scattering_counts_dense_no_virtual!(
                    directional_edges,
                    stack,
                    geometry.pavement_node_mask,
                    geometry.node_ids,
                )
            else
                _accumulate_scattering_counts_dense!(
                    directional_edges,
                    stack,
                    prepared.virtual_node_mask,
                    geometry.pavement_node_mask,
                    scratch,
                    geometry.node_ids,
                )
            end
        end
    end
    _merge_weighted_edges!(scattering_edge_counts, directional_edges, weight)
    return nothing
end

function _fill_dense_projection_area_hits_and_scattering!(
    sector_area::Vector{Float64},
    hits_all_sectors::Vector{Int},
    scattering_edge_counts::Dict{UInt64,Float64},
    scattering_weighted_hits_by_node::Vector{Float64},
    sector::TurtleSector,
    projection::DenseDirectionProjectionResult,
    prepared::PreparedInterceptionData,
    options::LightOptions,
    scratch::ScatteringStackScratch;
    stacks_sorted::Bool=false,
)
    geometry = prepared.geometry
    @inbounds for i in eachindex(projection.node_hits)
        hits_all_sectors[i] += projection.node_hits[i]
    end
    weight = _scattering_direction_weight(sector)
    _accumulate_weighted_hits!(scattering_weighted_hits_by_node, projection, weight)
    directional_edges = empty!(scratch.directional_edges)
    pixel_area = _projection_pixel_area(options, geometry.plotbox)
    no_virtual_nodes = isempty(prepared.virtual_nodes)
    @inbounds for stack in values(projection.pixel_hits)
        n_hits = length(stack)
        n_hits == 0 && continue
        stacks_sorted || _sort_hit_stack!(stack)
        _accumulate_visible_area_dense!(
            sector_area,
            projection,
            stack,
            options,
            pixel_area,
            prepared.virtual_node_mask,
            prepared.node_transparency_by_index,
        )
        if weight > 0.0 && n_hits > 1
            if no_virtual_nodes
                _accumulate_scattering_counts_dense_no_virtual!(
                    directional_edges,
                    stack,
                    geometry.pavement_node_mask,
                    geometry.node_ids,
                )
            else
                _accumulate_scattering_counts_dense!(
                    directional_edges,
                    stack,
                    prepared.virtual_node_mask,
                    geometry.pavement_node_mask,
                    scratch,
                    geometry.node_ids,
                )
            end
        end
    end
    _merge_weighted_edges!(scattering_edge_counts, directional_edges, weight)
    return nothing
end

function _stream_first_order_with_scattering_topology(
    prepared::PreparedInterceptionData,
    scene::PlantGeom.SceneGeometry,
    models::LightModels,
    turtle::TurtleGrid,
    fluxes::DirectionalFluxes,
    options::LightOptions,
    directional=nothing;
    sky_sum=nothing,
)
    geometry = prepared.geometry
    projected_area_per_node = zeros(Float64, length(geometry.node_ids))
    incident_power_par = zeros(Float64, length(geometry.node_ids))
    incident_power_nir = zeros(Float64, length(geometry.node_ids))
    emitter_escaped_power_par = zeros(Float64, length(geometry.node_ids))
    emitter_escaped_power_nir = zeros(Float64, length(geometry.node_ids))
    hits_per_node = zeros(Int, length(geometry.node_ids))
    scattering_edge_counts = Dict{UInt64,Float64}()
    scattering_weighted_hits = Dict{Int,Float64}()
    scattering_weighted_hits_by_node = zeros(Float64, length(geometry.node_ids))
    scattering_scratch = ScatteringStackScratch()
    opaque_ground = _opaque_ground_context(geometry, models)
    sky_scratch = sky_sum === nothing ? nothing : _sky_area_scratch(prepared, opaque_ground)
    no_virtual_nodes = isempty(prepared.virtual_nodes)
    emitter_sector_fraction = _lambertian_sector_fractions(turtle)
    emitter_received_fraction =
        isempty(prepared.emitter_nodes) ? nothing : Dict{Tuple{Int,Int},Float64}()
    emitter_observed_fraction =
        isempty(prepared.emitter_nodes) ? nothing : Dict{Tuple{Int,Int},Float64}()
    emitter_escaped_fraction =
        isempty(prepared.emitter_nodes) ? nothing : Dict{Int,Float64}()

    hit_workspace = _raster_hit_workspace(prepared, options, opaque_ground)
    for (k, sector) in enumerate(turtle.sectors)
        projection = _prepared_direction_projection(prepared, sector.direction, options, hit_workspace)
        visible_area = _first_order_visible_area(prepared, projection,
            sector.direction, options, opaque_ground)

        if sky_sum !== nothing
            _accumulate_projected_sky!(sky_sum, sector, visible_area, projection,
                prepared, options, sky_scratch)
        end
        _accumulate_projection_hits!(hits_per_node, projection, geometry)

        par_flux = fluxes.par[k]
        nir_flux = options.nir_interception ? fluxes.nir[k] : 0.0
        _accumulate_sky_sector!(projected_area_per_node, incident_power_par, incident_power_nir,
            directional, sector, par_flux, nir_flux, visible_area)

        if emitter_received_fraction !== nothing && emitter_sector_fraction[k] > 0.0
            emitter_edge_counts = Dict{UInt64,Int}()
            emitter_observed_edge_counts = Dict{UInt64,Int}()
            emitter_total_from = Dict{Int,Int}()
            _first_order_emitter_counts!(emitter_edge_counts, emitter_observed_edge_counts,
                emitter_total_from, projection, prepared, sector.direction, options, opaque_ground)
            _merge_emitter_direction_transfer!(
                emitter_received_fraction,
                emitter_observed_fraction,
                emitter_escaped_fraction,
                prepared.emitter_nodes,
                emitter_sector_fraction[k],
                emitter_edge_counts,
                emitter_observed_edge_counts,
                emitter_total_from,
            )
        end
        if opaque_ground !== nothing
            continue # The facet-aware topology is prepared below.
        elseif projection isa DenseDirectionProjectionResult
            _accumulate_scattering_counts!(
                scattering_edge_counts,
                scattering_weighted_hits_by_node,
                sector,
                projection,
                prepared.virtual_node_mask,
                geometry.pavement_node_mask,
                scattering_scratch;
                node_ids=geometry.node_ids,
                stacks_sorted=true,
                no_virtual_nodes=no_virtual_nodes,
            )
        else
            _accumulate_scattering_counts!(
                scattering_edge_counts,
                scattering_weighted_hits,
                sector,
                projection,
                prepared.virtual_nodes,
                geometry.node_group,
                scattering_scratch;
                node_ids=geometry.node_ids,
                stacks_sorted=true,
            )
        end
    end

    if emitter_received_fraction !== nothing
        emitter_transfer = _finish_emitter_transfer(
            emitter_received_fraction,
            emitter_observed_fraction,
            emitter_escaped_fraction,
            prepared.emitter_nodes,
            emitter_sector_fraction,
        )
        (
            emitter_incident_power_par,
            emitter_incident_power_nir,
            escaped_power_par,
            escaped_power_nir,
        ) = _dense_emitter_power(
            emitter_transfer,
            prepared;
            emitter_band_nir=options.nir_interception ? "NIR" : nothing,
        )
        @inbounds for idx in _active_indices(emitter_incident_power_par)
            incident_power_par[idx] += emitter_incident_power_par.values[idx]
        end
        @inbounds for idx in _active_indices(emitter_incident_power_nir)
            incident_power_nir[idx] += emitter_incident_power_nir.values[idx]
        end
        emitter_escaped_power_par .= escaped_power_par.values
        emitter_escaped_power_nir .= escaped_power_nir.values
    end

    first = _first_order_result_from_dense(
        geometry.node_ids,
        projected_area_per_node,
        incident_power_par,
        incident_power_nir,
        hits_per_node,
        emitter_escaped_power=SpectralNodeValues(
            _emitter_source_node_map(prepared, emitter_escaped_power_par),
            _emitter_source_node_map(prepared, emitter_escaped_power_nir),
        ),
    )
    topology = opaque_ground !== nothing ? _opaque_ground_topology(scene, models, prepared, turtle, options, opaque_ground) : _build_scattering_topology_cache(
        scene,
        models,
        prepared,
        _edge_counts_from_packed(scattering_edge_counts),
        scattering_weighted_hits_by_node,
        scattering_weighted_hits,
    )
    return first, topology
end

function _row_number_local(row, name::Symbol, default::Float64=0.0)
    if name in _row_propertynames(row)
        v = getproperty(row, name)
        if v isa Number
            return Float64(v)
        elseif v !== missing
            try
                return parse(Float64, string(v))
            catch
            end
        end
    end
    return default
end

function _parse_time_or_default_local(v)
    v isa Dates.Time && return v
    v isa Dates.DateTime && return Dates.Time(v)
    s = strip(string(v))
    if isempty(s)
        return Dates.Time(0)
    end
    try
        Dates.Time(s, Dates.DateFormat("HH:MM:SS"))
    catch
        try
            Dates.Time(s, Dates.DateFormat("HH:MM"))
        catch
            Dates.Time(0)
        end
    end
end

function _step_duration_seconds_local(row)
    names = _row_propertynames(row)
    if (:step_duration in names)
        return _duration_seconds_strict(getproperty(row, :step_duration); field_name="step_duration")
    end
    if (:duration in names)
        return _duration_seconds_strict(getproperty(row, :duration); field_name="duration")
    end
    if (:hour_start in names) && (:hour_end in names)
        t0 = _parse_time_or_default_local(getproperty(row, :hour_start))
        t1 = _parse_time_or_default_local(getproperty(row, :hour_end))
        dt0 = Dates.DateTime(Dates.Date(2000, 1, 1), t0)
        dt1 = Dates.DateTime(Dates.Date(2000, 1, 1), t1)
        dt1 < dt0 && (dt1 += Dates.Day(1))
        dt_seconds = Dates.value(dt1 - dt0) / 1000.0
        dt_seconds > 0.0 || error("Invalid meteo timestep: non-positive duration from hour_start/hour_end.")
        return dt_seconds
    end
    return 1.0
end

function _row_datetime_interval_local(row; index::Int=0)
    errors = String[]
    sources = Dict{Symbol,Symbol}()
    temporal = _meteo_resolve_temporal!(errors, row, index, sources)
    isempty(errors) || error(
        "invalid datetime interval at meteo row $(index): $(join(errors, "; "))",
    )
    temporal.date !== nothing || error(
        "invalid datetime interval at meteo row $(index): a finite date is required for datetime meteo_range selection",
    )
    temporal.start_hour !== nothing && temporal.end_hour !== nothing || error(
        "invalid datetime interval at meteo row $(index): a start time and positive duration are required",
    )

    base = Dates.DateTime(temporal.date)
    start = base + Dates.Millisecond(round(Int, temporal.start_hour * 3_600_000))
    stop = base + Dates.Millisecond(round(Int, temporal.end_hour * 3_600_000))
    return start, stop
end

function _cfg_meteo_range_spec_local(options::LightOptions)
    v = options.meteo_range
    v === nothing && return nothing
    s = strip(string(v))
    isempty(s) ? nothing : s
end

function _parse_bool_strict_local(v, field_name::String)
    if v isa Bool
        return v
    elseif v isa Integer
        (v == 0 || v == 1) && return v == 1
    elseif v isa Number
        isfinite(v) && (abs(v) < eps(Float64) || abs(v - 1.0) < eps(Float64)) && return v > 0
    end

    s = lowercase(strip(string(v)))
    s in ("true", "t", "1", "yes", "y") && return true
    s in ("false", "f", "0", "no", "n") && return false
    error("invalid $(field_name) value: $(repr(v))")
end

function _cfg_bool_override_local(options::LightOptions, key::String)
    key == "nir_scattering" && return options.nir_scattering
    key == "nir_interception" && return options.nir_interception
    return nothing
end

"""
    _nir_scattering_enabled_local(options)::Bool

NIR scattering activation with optional explicit override (`nir_scattering`).
Default behavior remains enabled whenever scattering is enabled.
"""
function _nir_scattering_enabled_local(options::LightOptions)
    options.scattering || return false
    override = _cfg_bool_override_local(options, "nir_scattering")
    override === nothing ? true : override
end

"""
    _nir_interception_enabled_local(options)::Bool

NIR interception activation with optional explicit override (`nir_interception`).
Default behavior remains enabled.
"""
function _nir_interception_enabled_local(options::LightOptions)
    override = _cfg_bool_override_local(options, "nir_interception")
    override === nothing ? true : override
end

function _disable_nir_sky_local(sky::SkyState)
    SkyState(
        sky.sun_azimuth_deg,
        sky.sun_elevation_deg,
        sky.ri_sw_f,
        sky.ri_par_f,
        0.0,
        sky.direct_fraction,
        sky.diffuse_fraction,
    )
end

function _disable_nir_first_order_local(first::FirstOrderResult)
    zero_incident = Dict{Int,Float64}(nid => 0.0 for nid in keys(first.incident_power.nir))
    zero_escaped =
        Dict{Int,Float64}(nid => 0.0 for nid in keys(first.emitter_escaped_power.nir))
    dense = first.dense
    zero_dense =
        dense === nothing ? nothing :
        DenseFirstOrderResult(
            dense.node_ids,
            dense.projected_area_per_node,
            DenseSpectralNodeValues(dense.incident_power.par, zeros(Float64, length(dense.node_ids))),
            dense.hits_per_node,
        )
    return FirstOrderResult(
        first.projected_area_per_node,
        SpectralNodeValues(first.incident_power.par, zero_incident),
        first.hits_per_node,
        SpectralNodeValues(first.emitter_escaped_power.par, zero_escaped),
        zero_dense,
    )
end

function _parse_range_datetime_token_local(s::AbstractString)
    ss = strip(String(s))
    for fmt in (
        Dates.DateFormat("yyyy/mm/dd-HH:MM:SS"),
        Dates.DateFormat("yyyy/mm/dd-HH:MM"),
        Dates.DateFormat("yyyy-mm-dd-HH:MM:SS"),
        Dates.DateFormat("yyyy-mm-dd-HH:MM"),
    )
        try
            return Dates.DateTime(ss, fmt)
        catch
        end
    end
    error("invalid meteo_range datetime token: $(repr(s))")
end

function _meteo_range_indices_local(
    meteo::PlantMeteo.TimeStepTable,
    options::LightOptions,
)
    spec = _cfg_meteo_range_spec_local(options)
    spec === nothing && return collect(1:length(meteo))

    parts = split(spec, ","; limit=2)
    length(parts) == 2 || error("invalid meteo_range format: $(repr(spec))")
    a = strip(parts[1])
    b = strip(parts[2])
    isempty(a) && error("invalid meteo_range format: $(repr(spec))")
    isempty(b) && error("invalid meteo_range format: $(repr(spec))")

    ia = tryparse(Int, a)
    ib = tryparse(Int, b)
    if ia !== nothing && ib !== nothing
        n = length(meteo)
        ia >= 1 || error("invalid meteo_range: start step must be >= 1")
        ib >= ia || error("invalid meteo_range: end step is before start step")
        ib <= n || error("invalid meteo_range: end step exceeds meteo size")
        return collect(ia:ib)
    end

    t0 = _parse_range_datetime_token_local(a)
    t1 = _parse_range_datetime_token_local(b)
    t1 >= t0 || error("invalid meteo_range: end datetime is before start datetime")

    selected = Int[]
    for (i, row) in enumerate(meteo)
        s, e = _row_datetime_interval_local(row; index=i)
        # Java uses closed-interval overlap semantics.
        s <= t1 && e >= t0 && push!(selected, i)
    end
    isempty(selected) && error("invalid meteo_range: selection is empty")
    return selected
end

function _apply_meteo_range_local(
    meteo::PlantMeteo.TimeStepTable,
    options::LightOptions,
)
    selected = _meteo_range_indices_local(meteo, options)
    length(selected) == length(meteo) && selected == collect(1:length(meteo)) &&
        return meteo
    return meteo[selected]
end

function _meteo_active_indices_local(
    meteo::PlantMeteo.TimeStepTable;
    source_indices::AbstractVector{<:Integer}=collect(1:length(meteo)),
)
    isempty(meteo) && return Int[]
    length(source_indices) == length(meteo) ||
        error("Internal meteo row-index mismatch during active selection.")
    names = _row_propertynames(first(meteo))
    :active in names || return collect(1:length(meteo))

    selected = Int[]
    for (i, row) in enumerate(meteo)
        flag = try
            _parse_bool_strict_local(getproperty(row, :active), "active")
        catch err
            error(
                "invalid active value at meteo row $(source_indices[i]): $(sprint(showerror, err))",
            )
        end
        flag && push!(selected, i)
    end
    isempty(selected) && error("invalid meteo: no active meteo step")
    return selected
end

function _apply_meteo_active_filter_local(meteo::PlantMeteo.TimeStepTable)
    selected = _meteo_active_indices_local(meteo)
    length(selected) == length(meteo) && selected == collect(1:length(meteo)) &&
        return meteo
    return meteo[selected]
end

function _select_meteo_with_source_indices_local(
    meteo::PlantMeteo.TimeStepTable,
    options::LightOptions,
)
    meteo_for_selection = _with_inferred_datetime_durations(meteo)
    range_indices = _meteo_range_indices_local(meteo_for_selection, options)
    ranged =
        length(range_indices) == length(meteo_for_selection) &&
        range_indices == collect(1:length(meteo_for_selection)) ?
        meteo_for_selection : meteo_for_selection[range_indices]
    active_indices = _meteo_active_indices_local(
        ranged;
        source_indices=range_indices,
    )
    selected =
        length(active_indices) == length(ranged) &&
        active_indices == collect(1:length(ranged)) ? ranged : ranged[active_indices]
    selected = _with_inferred_datetime_durations(selected)
    return selected, range_indices[active_indices]
end

function _resolved_datetime_interval_local(step::ResolvedMeteoStep)
    step.start_hour !== nothing && step.end_hour !== nothing || return nothing
    base = Dates.DateTime(something(step.date, Dates.Date(2000, 1, 1)))
    # Chronology uses UTC so repeated civil hours at the end of daylight saving
    # time remain distinct. Raw timestamps and meteo_range stay in civil time.
    start = base + Dates.Millisecond(round(Int,
        (step.start_hour - step.utc_offset_hours) * 3_600_000))
    stop = base + Dates.Millisecond(round(Int,
        (step.end_hour - step.utc_offset_hours) * 3_600_000))
    return start, stop
end

function _validate_meteo_sequence_local(steps::Vector{ResolvedMeteoStep})
    previous_stop = nothing
    for step in steps
        interval = _resolved_datetime_interval_local(step)
        interval === nothing && continue
        start, stop = interval
        if previous_stop !== nothing && start < previous_stop
            error("invalid overlapping meteo steps at row $(step.row_index)")
        end
        previous_stop = stop
    end
    return nothing
end

_meteo_rows(meteo::PlantMeteo.TimeStepTable) = collect(meteo)

function _prepare_meteo_for_series(
    meteo::PlantMeteo.TimeStepTable,
    options::LightOptions;
    check_boundaries::Bool=options.check_meteo_boundaries,
    return_resolved::Bool=false,
)
    isempty(meteo) && error("invalid meteo: no meteo steps")
    source_indices = Int[]
    meteo, source_indices = _select_meteo_with_source_indices_local(meteo, options)
    errors = String[]
    warnings = String[]
    infos = String[]
    resolved_steps = ResolvedMeteoStep[]
    for (i, row) in enumerate(meteo)
        source_index = source_indices[i]
        result = _resolve_meteo_step(
            row,
            options;
            row_index=source_index,
            check_boundaries=check_boundaries,
        )
        append!(errors, result.errors)
        append!(warnings, result.warnings)
        append!(infos, result.infos)
        result.step === nothing || push!(resolved_steps, result.step)
    end
    report = ValidationReport(unique(errors), unique(warnings), unique(infos))
    if !isempty(report.errors)
        error(_validation_error_message(
            "Invalid meteo input",
            report;
            next="Run `check_meteo(meteo; options=options, check_boundaries=$(check_boundaries))` to inspect the failing rows and variables.",
        ))
    end
    length(resolved_steps) == length(meteo) || error("Meteo resolution did not produce every selected step.")
    options.allow_overlapping_meteo_steps ||
        _validate_meteo_sequence_local(resolved_steps)
    return return_resolved ? (meteo, resolved_steps) : meteo
end

"""
    prepare_meteo(meteo, options; check_boundaries=options.check_meteo_boundaries)::PlantMeteo.TimeStepTable

Return the effective meteo table after Java-like meteo controls are applied:
sequence validation, optional `meteo_range`, and optional `active` filtering.

Arguments:

- `meteo`: a `PlantMeteo.TimeStepTable` or Tables.jl-compatible table of meteo
  rows.
- `options`: [`LightOptions`](@ref) controlling overlap validation,
  `meteo_range`, and active-row filtering.

Keywords:

- `check_boundaries`: check physical ranges for used meteo values. Missing,
  nonfinite, derivability, and conflicting-input checks always remain enabled.
"""
function prepare_meteo(
    meteo::PlantMeteo.TimeStepTable,
    options::LightOptions;
    check_boundaries::Bool=options.check_meteo_boundaries,
)
    _prepare_meteo_for_series(meteo, options; check_boundaries=check_boundaries)
end

function prepare_meteo(
    meteo,
    options::LightOptions;
    check_boundaries::Bool=options.check_meteo_boundaries,
)
    Tables.istable(typeof(meteo)) || error("Unsupported meteo input: expected PlantMeteo.TimeStepTable or a Tables.jl-compatible table.")
    meteo isa PlantMeteo.TimeStepTable &&
        return prepare_meteo(meteo, options; check_boundaries=check_boundaries)
    prepare_meteo(
        _as_plantmeteo_table(meteo),
        options;
        check_boundaries=check_boundaries,
    )
end

function _default_scattering_factor_local(options::LightOptions, band::String)
    b = uppercase(band)
    b == "NIR" && return options.scattering_coeff_nir
    return options.scattering_coeff_par
end

function _compute_scattering_with_flags(
    scene::PlantGeom.SceneGeometry,
    models::LightModels,
    turtle::TurtleGrid,
    first::FirstOrderResult,
    options::LightOptions;
    mode::Symbol=:raycast,
    backend::Union{Nothing,ScatteringBackend}=nothing,
    nir_scattering::Bool=true,
    scattering_graph::Union{Nothing,ScatteringTransferGraph}=nothing,
    responses_cache::Union{Nothing,SectorResponsesCache}=nothing,
    scattering_topology::Union{Nothing,ScatteringTopologyCache}=nothing,
    rastergpu_data::Union{Nothing,RasterGPUSceneData}=nothing,
)
    options.scattering || return nothing
    if nir_scattering
        scattering_graph !== nothing &&
            return compute_scattering(scattering_graph, first, options; mode=mode, backend=backend)
        scattering_topology !== nothing && return compute_scattering(scattering_topology, first, options; mode=mode, backend=backend)
        if responses_cache !== nothing && responses_cache.scattering_topology !== nothing
            return compute_scattering(responses_cache.scattering_topology, first, options; mode=mode, backend=backend)
        end
        if rastergpu_data !== nothing && backend isa RasterGPUScatteringBackend
            return compute_scattering(scene, models, rastergpu_data, turtle, first, options, backend)
        end
        return compute_scattering(scene, models, turtle, first, options; mode=mode, backend=backend)
    end

    par_only =
        if scattering_graph !== nothing
            compute_scattering_band(
                scattering_graph,
                first,
                options;
                mode=mode,
                backend=backend,
                band="PAR",
                default_coeff=options.scattering_coeff_par,
            )
        elseif scattering_topology !== nothing
            compute_scattering_band(
                scattering_topology,
                first,
                options;
                mode=mode,
                backend=backend,
                band="PAR",
                default_coeff=options.scattering_coeff_par,
            )
        elseif responses_cache !== nothing && responses_cache.scattering_topology !== nothing
            compute_scattering_band(
                responses_cache.scattering_topology,
                first,
                options;
                mode=mode,
                backend=backend,
                band="PAR",
                default_coeff=options.scattering_coeff_par,
            )
        elseif rastergpu_data !== nothing && backend isa RasterGPUScatteringBackend
            compute_scattering_band(
                scene,
                models,
                rastergpu_data,
                turtle,
                first,
                options,
                backend;
                band="PAR",
                default_coeff=options.scattering_coeff_par,
            )
        else
            compute_scattering_band(
                scene,
                models,
                turtle,
                first,
                options;
                mode=mode,
                backend=backend,
                band="PAR",
                default_coeff=options.scattering_coeff_par,
            )
        end
    dense =
        if hasproperty(par_only, :node_ids) && hasproperty(par_only, :dense_added_power_per_node)
            dense_par = par_only.dense_added_power_per_node
            dense_nir = zeros(Float64, length(dense_par))
            DenseScatteringResult(par_only.node_ids, DenseSpectralNodeValues(dense_par, dense_nir))
        else
            nothing
        end
    return ScatteringResult(
        SpectralNodeValues(par_only.added_power_per_node, Dict{Int,Float64}()),
        par_only.iterations,
        par_only.converged,
        dense,
    )
end

function _interception_area_per_node_local(scene::PlantGeom.SceneGeometry, models::LightModels, options::LightOptions)
    geometry = _scene_geometry_for_interception(scene, models, options)
    return _interception_area_per_node_from_geometry(geometry)
end

function _node_absorptance_per_band(scene::PlantGeom.SceneGeometry, models::LightModels, options::LightOptions, band::String)
    geometry = _scene_geometry_for_interception(scene, models, options)
    virtual_nodes = _virtual_sensor_node_ids(geometry.node_group, geometry.node_type, models)
    return _node_absorptance_per_band_from_geometry(scene, models, options, geometry, virtual_nodes, band)
end

function _extra_band_irradiance(meteo_row)
    extras = Dict{String,Float64}()
    for p in _row_propertynames(meteo_row)
        s = String(p)
        su = uppercase(s)
        startswith(su, "RI_") || continue
        endswith(su, "_F") || continue
        # TIR is thermal forcing for the energy-balance model in Java ARCHIMED,
        # not a shortwave interception/scattering band. ArchimedLight is
        # deliberately light-only, so keep it out of the extra-band pipeline.
        su in ("RI_PAR_F", "RI_NIR_F", "RI_SW_F", "RI_TIR_F") && continue
        band = su[4:(end - 2)]
        isempty(band) && continue
        v = _row_number_local(meteo_row, p, NaN)
        isfinite(v) || continue
        extras[band] = max(v, 0.0)
    end
    extras
end

function _extra_band_irradiance(meteo_row, options::LightOptions)
    extras = _extra_band_irradiance(meteo_row)
    isempty(extras) && return extras
    scale = _radiation_input_effective_scale(meteo_row, options)
    return Dict{String,Float64}(
        band => irradiance * scale
        for (band, irradiance) in extras
    )
end

function _extra_band_irradiance(
    resolved::ResolvedMeteoStep,
    meteo_row,
    options::LightOptions,
)
    isempty(resolved.extra_irradiance) && return Dict{String,Float64}()
    scale = _radiation_input_effective_scale(meteo_row, options, resolved)
    return Dict{String,Float64}(
        band => max(irradiance, 0.0) * scale
        for (band, irradiance) in resolved.extra_irradiance
    )
end

function _include_emitter_extra_bands!(
    extras_irradiance::Dict{String,Float64},
    emitter_power_per_band::Dict{String,Dict{Int,Float64}},
)
    for band in keys(emitter_power_per_band)
        band in ("PAR", "NIR", "TIR") && continue
        get!(extras_irradiance, band, 0.0)
    end
    return extras_irradiance
end

function _single_band_flux(
    total_irradiance::Float64,
    meteo_row,
    sky::SkyState,
    turtle::TurtleGrid,
    options::LightOptions;
    resolved_step::Union{Nothing,ResolvedMeteoStep}=nothing,
    reference::Union{Nothing,DirectionalFluxes}=nothing,
    diffuse_sky=nothing,
)
    total_irradiance <= 0.0 && return zeros(Float64, length(turtle.sectors))

    # Extra shortwave bands follow the same directional sky distribution as
    # the effective PAR/NIR forcing. Reusing that distribution is important
    # for clearness-only rows: re-running `_radiation_substeps` with a temporary
    # custom-band SkyState would otherwise replace the supplied custom-band
    # magnitude with a newly derived total shortwave irradiance.
    if reference === nothing
        reference = compute_directional_fluxes(
            meteo_row, sky, turtle, options; resolved_step, diffuse_sky,
        )
    end
    reference_sw = reference.par .+ reference.nir
    reference_total = sum(reference_sw)
    if reference_total > 0.0
        return reference_sw .* (total_irradiance / reference_total)
    end

    # Defensive fallback for an interval with custom forcing but no usable
    # PAR/NIR reference (for example, an interval-mean nighttime input).
    tmp = SkyState(
        sky.sun_azimuth_deg,
        sky.sun_elevation_deg,
        total_irradiance,
        0.0,
        sky.direct_fraction,
        sky.diffuse_fraction,
    )
    compute_directional_fluxes(tmp, turtle, options; diffuse_sky).par
end

const _ExtraBandLightResult = Tuple{
    Dict{String,Dict{Int,Float64}},
    Dict{String,Dict{Int,Float64}},
    Dict{String,Float64},
    Dict{String,Dict{Int,Float64}},
}

function _compute_extra_band_light(
    scene::PlantGeom.SceneGeometry,
    models::LightModels,
    meteo_row,
    sky::SkyState,
    turtle::TurtleGrid,
    options::LightOptions;
    interception_backend::InterceptionBackend=RasterCPUBackend(),
    scattering_mode::Symbol=:raycast,
    scattering_backend::Union{Nothing,ScatteringBackend}=nothing,
    responses_cache::Union{Nothing,SectorResponsesCache}=nothing,
    prepared::Union{Nothing,PreparedInterceptionData}=nothing,
    resolved_step::Union{Nothing,ResolvedMeteoStep}=nothing,
    reference::Union{Nothing,DirectionalFluxes}=nothing,
    diffuse_sky=nothing,
)
    extras_irr =
        meteo_row === nothing ? Dict{String,Float64}() :
        resolved_step === nothing ? _extra_band_irradiance(meteo_row, options) :
        _extra_band_irradiance(resolved_step, meteo_row, options)
    emitter_power_per_band =
        responses_cache !== nothing ?
        responses_cache.prepared.emitter_power_per_band_per_node :
        prepared !== nothing ?
        prepared.emitter_power_per_band_per_node :
        _emitter_power_per_band_per_node(scene, models)
    _include_emitter_extra_bands!(extras_irr, emitter_power_per_band)
    extra_0_q = Dict{String,Dict{Int,Float64}}()
    extra_q = Dict{String,Dict{Int,Float64}}()
    extra_emitter_escaped_power = Dict{String,Dict{Int,Float64}}()

    isempty(extras_irr) &&
        return extra_0_q, extra_q, extras_irr, extra_emitter_escaped_power

    ids = [s.id for s in turtle.sectors]
    n = length(ids)
    for (band, total_irr) in extras_irr
        flux_band = _single_band_flux(
            total_irr,
            meteo_row,
            sky,
            turtle,
            options;
            resolved_step, reference, diffuse_sky,
        )
        first_band =
            if responses_cache === nothing
                compute_first_order(
                    scene,
                    models,
                    turtle,
                    DirectionalFluxes(ids, flux_band, zeros(Float64, n)),
                    options;
                    backend=interception_backend,
                    emitter_band_par=band,
                    emitter_band_nir=nothing,
                )
            else
                _combine_sector_responses(
                    responses_cache,
                    DirectionalFluxes(ids, flux_band, zeros(Float64, n));
                    emitter_band_par=band,
                    emitter_band_nir=nothing,
                )
            end
        order0 = Dict{Int,Float64}(nid => v for (nid, v) in first_band.incident_power.par)

        added =
            if options.scattering
                if responses_cache !== nothing && responses_cache.scattering_topology !== nothing
                    compute_scattering_band(
                        responses_cache.scattering_topology,
                        first_band,
                        options;
                        mode=scattering_mode,
                        backend=scattering_backend,
                        band=band,
                    ).added_power_per_node
                else
                    compute_scattering_band(
                        scene,
                        models,
                        turtle,
                        first_band,
                        options;
                        mode=scattering_mode,
                        backend=scattering_backend,
                        band=band,
                    ).added_power_per_node
                end
            else
                Dict{Int,Float64}()
            end

        total = Dict{Int,Float64}()
        for nid in union(keys(order0), keys(added))
            total[nid] = get(order0, nid, 0.0) + get(added, nid, 0.0)
        end
        extra_0_q[band] = order0
        extra_q[band] = total
        extra_emitter_escaped_power[band] =
            Dict{Int,Float64}(first_band.emitter_escaped_power.par)
    end
    return extra_0_q, extra_q, extras_irr, extra_emitter_escaped_power
end

function _can_use_series_radiation_cache(::Union{RasterCPUBackend,RasterGPUBackend})
    true
end

function _can_use_series_radiation_cache(::InterceptionBackend)
    false
end

mutable struct TurtleLightCacheEntry
    key::UInt64
    turtle::TurtleGrid
    responses_cache::SectorResponsesCache
    sun_hits::Vector{Int}
    par_added_per_sector::Vector{Union{Nothing,Vector{Float64}}}
    nir_added_per_sector::Vector{Union{Nothing,Vector{Float64}}}
    extra_added_per_sector::Dict{String,Vector{Union{Nothing,Vector{Float64}}}}
    par_iterations_per_sector::Vector{Int}
    nir_iterations_per_sector::Vector{Int}
    par_converged_per_sector::Vector{Bool}
    nir_converged_per_sector::Vector{Bool}
    extra_iterations_per_sector::Dict{String,Vector{Int}}
    extra_converged_per_sector::Dict{String,Vector{Bool}}
    scattering_graph::Union{Nothing,ScatteringTransferGraph}
    resident_bytes::Int
    last_used_tick::Int
end

mutable struct LightSimulationCache
    scene::PlantGeom.SceneGeometry
    scene_revision::Union{Nothing,Int}
    scene_face2node::Vector{Int}
    models::LightModels
    options::LightOptions
    interception_backend::Any
    resolved_interception_backend::InterceptionBackend
    scattering_mode::Symbol
    scattering_backend::Union{Nothing,ScatteringBackend}
    prepared::Union{Nothing,PreparedInterceptionData}
    # Retain the device object without putting its many array type parameters
    # into host-side cache inference; kernels dispatch on its concrete type.
    rastergpu_data::Any
    render_geometry::LightRenderGeometry
    component_metadata::Union{Nothing,LightComponentMetadata}
    node_metadata::Union{Nothing,LightNodeMetadata}
    mode::Symbol
    estimated_entry_bytes::Int
    memory_limit_bytes::Int
    resident_bytes::Int
    tick::Int
    entries::Dict{UInt64,TurtleLightCacheEntry}
end

function _build_light_component_metadata(
    scene::PlantGeom.SceneGeometry,
    models::LightModels,
    options::LightOptions,
    geometry::InterceptionSceneData;
    component_area_per_node=nothing,
)
    scene.mtg === nothing && return nothing

    candidate_ids = sort!(copy(geometry.node_ids))
    area_by_node = component_area_per_node === nothing ?
                   _interception_area_per_node_local(scene, models, options) :
                   component_area_per_node
    node_ids = Int[]
    owners = PlantGeom.SourceOwnerKey[]
    areas = Float64[]
    sizehint!(node_ids, length(candidate_ids))
    sizehint!(owners, length(candidate_ids))
    sizehint!(areas, length(candidate_ids))

    for node_id in candidate_ids
        haskey(area_by_node, node_id) || throw(ArgumentError(
            "Scene component node $node_id has no radiative area in the filtered interception scene.",
        ))
        area = Float64(area_by_node[node_id])
        isfinite(area) && area >= 0.0 || throw(ArgumentError(
            "Scene component node $node_id has invalid radiative area $area.",
        ))
        # Degenerate faces have no radiative support. They remain part of the
        # source scene, but are not light-coupling components and therefore
        # must not create zero denominators in owner-level flux aggregation.
        iszero(area) && continue

        owner = PlantGeom.source_owner(scene, node_id)
        # Source ownership was added after the original SceneGeometry API.
        # Keep those historical scenes simulatable; only identity-keyed output
        # publication requires a complete attribution snapshot.
        owner === nothing && return nothing
        push!(node_ids, node_id)
        push!(owners, owner)
        push!(areas, area)
    end

    return LightComponentMetadata(node_ids, owners, areas)
end

function _node_metadata_narrow(values::Vector{Any})
    isempty(values) && return Any[]
    value_type = foldl((acc, value) -> typejoin(acc, typeof(value)), values; init=Union{})
    value_type === Union{} && return Any[]
    value_type[values...]
end

function _node_metadata_attribute_table(names::Tuple, columns::AbstractVector)
    narrowed = Tuple(_node_metadata_narrow(column) for column in columns)
    NamedTuple{names}(narrowed)
end

function _validate_lightweight_node_metadata_value(value, attribute::Symbol, nid::Int)
    lightweight = value === nothing || value === missing || value isa Number ||
                  value isa AbstractString || value isa Symbol || value isa Char || isbits(value)
    lightweight && return value
    throw(ArgumentError(
        "node_metadata_attributes requested `$attribute`, but node $nid stores " *
        "a non-scalar $(typeof(value)). Only lightweight scalar identifiers can be retained.",
    ))
end

function _node_metadata_object_value!(cache::Dict{Int,Any}, node)
    node_id = Int(MultiScaleTreeGraph.node_id(node))
    haskey(cache, node_id) && return cache[node_id]
    raw = nothing
    for key in (:object_id, :plantID, :plant_id, :item_id, :itemID, :id)
        raw = _mtg_node_attr(node, key)
        raw === nothing || break
    end
    value =
        if raw !== nothing
            raw
        elseif MultiScaleTreeGraph.isroot(node)
            nothing
        else
            _node_metadata_object_value!(cache, MultiScaleTreeGraph.parent(node))
        end
    cache[node_id] = value
    return value
end

function _node_metadata_inherited_attr(node, attribute::Symbol)
    current = node
    while current !== nothing
        value = _mtg_node_attr(current, attribute)
        value === nothing || return value
        MultiScaleTreeGraph.isroot(current) && break
        current = MultiScaleTreeGraph.parent(current)
    end
    return nothing
end

function _node_metadata_display_type(
    models::LightModels,
    group::String,
    type_name0::String,
)
    type_name = strip(type_name0)
    if isempty(type_name) || lowercase(type_name) == "mesh"
        if haskey(models, group)
            group_model = models[group]
            length(group_model.types) == 1 && return first(keys(group_model.types))
        elseif group == "pavement"
            return "Cobblestone"
        end
    end
    return type_name
end

function _build_light_node_metadata(
    scene::PlantGeom.SceneGeometry,
    models::LightModels,
    options::LightOptions,
    geometry::InterceptionSceneData,
)
    node_ids = sort!(copy(geometry.node_ids))
    source_topology_ids = Int[]
    object_ids = Int[]
    item_ids = Int[]
    component_ids = Int[]
    groups = String[]
    types = String[]
    symbols = Symbol[]
    scales = Int[]
    attribute_names = options.node_metadata_attributes
    local_columns = [Any[] for _ in attribute_names]
    inherited_columns = [Any[] for _ in attribute_names]
    object_id_cache = Dict{Int,Any}()
    pavement_index = 0

    scene.mtg === nothing && throw(
        ArgumentError("store_node_metadata=true requires an MTG-backed scene."),
    )
    available_attributes = Set(Symbol.(MultiScaleTreeGraph.get_attributes(scene.mtg)))
    missing_attributes = Symbol[name for name in attribute_names if !(name in available_attributes)]
    isempty(missing_attributes) || throw(ArgumentError(
        "Unknown node_metadata_attributes: $(join(string.(missing_attributes), ", ")).",
    ))

    # Keep the index local to this preparation, so topology and attribute
    # updates never reuse stale MTG nodes. Geometry summaries are not MTG nodes.
    wanted_node_ids = Set(node_ids)
    mtg_nodes = Dict{Int,Any}()
    MultiScaleTreeGraph.traverse!(scene.mtg) do node
        nid = MultiScaleTreeGraph.node_id(node)
        nid in wanted_node_ids && (mtg_nodes[nid] = node)
        nothing
    end
    for nid in node_ids
        node = get(mtg_nodes, nid, nothing)
        node === nothing && throw(ArgumentError("Geometric node id $nid is absent from the scene MTG."))
        geometry_index = geometry.node_index[nid]
        group = geometry.node_group_by_index[geometry_index]
        type_name = _node_metadata_display_type(
            models,
            group,
            geometry.node_type_by_index[geometry_index],
        )
        source_topology_id = _scene_source_topology_id(scene, nid, nid)
        output_component_id = _scene_source_topology_id(scene, nid, nid + 1)
        object_value = _node_metadata_object_value!(object_id_cache, node)
        object_id = _as_int_or_default(object_value, -1)
        item_id, component_id =
            if group == "pavement"
                pavement_index += 1
                (-1, pavement_index + 1)
            else
                (_as_int_or_default(object_value, 1), output_component_id)
            end
        push!(source_topology_ids, source_topology_id)
        push!(object_ids, object_id)
        push!(item_ids, item_id)
        push!(component_ids, component_id)
        push!(groups, group)
        push!(types, type_name)
        push!(symbols, Symbol(MultiScaleTreeGraph.symbol(node)))
        push!(scales, Int(MultiScaleTreeGraph.scale(node)))

        for (i, attribute) in enumerate(attribute_names)
            local_value = MultiScaleTreeGraph.attribute(node, attribute; default=nothing)
            inherited_value = _node_metadata_inherited_attr(node, attribute)
            push!(
                local_columns[i],
                _validate_lightweight_node_metadata_value(local_value, attribute, nid),
            )
            push!(
                inherited_columns[i],
                _validate_lightweight_node_metadata_value(inherited_value, attribute, nid),
            )
        end
    end

    LightNodeMetadata(
        node_ids,
        source_topology_ids,
        object_ids,
        item_ids,
        component_ids,
        groups,
        types,
        symbols,
        scales,
        _node_metadata_attribute_table(attribute_names, local_columns),
        _node_metadata_attribute_table(attribute_names, inherited_columns),
    )
end

function _default_light_cache_memory_limit()
    fallback = 512 * 1024 * 1024
    try
        total = Sys.total_memory()
        total > 0 || return fallback
        return max(128 * 1024 * 1024, min(fallback, Int(fld(total, 8))))
    catch
        return fallback
    end
end

function _estimate_light_cache_entry_bytes(prepared::PreparedInterceptionData, options::LightOptions)
    n_nodes = length(prepared.geometry.node_ids)
    n_sectors = max(options.turtle_sectors + (options.all_in_turtle ? 0 : 1), 1)
    base_sector_bytes = n_nodes * sizeof(Float64)
    all_sector_hits_bytes = n_nodes * sizeof(Int)
    scatter_sector_bytes = options.scattering ? n_nodes * 2 * sizeof(Float64) : 0
    base = Int128(all_sector_hits_bytes) + Int128(n_sectors) * (base_sector_bytes + scatter_sector_bytes)
    if !isempty(prepared.emitter_nodes)
        # A transfer can contain receiver/source and observer/source pairs.
        # Use a conservative pair-dictionary upper bound for mode selection,
        # then replace it with measured storage in each built entry.
        pair_count = Int128(length(prepared.emitter_nodes)) * n_nodes
        edge_bytes = 2 * pair_count * 64
        dense_emitter_bytes = Int128(4) * n_nodes * sizeof(Float64)
        base += edge_bytes + dense_emitter_bytes
    end
    return Int(min(base, Int128(typemax(Int))))
end

const _CACHE_CONTAINER_OVERHEAD_BYTES = 64
const _CACHE_EMPTY_DICT_BYTES = 256
const _CACHE_TURTLE_SECTOR_BYTES = 256

@inline _cache_vector_retained_bytes(values::Vector) =
    _CACHE_CONTAINER_OVERHEAD_BYTES + sizeof(values)

@inline function _cache_dense_map_retained_bytes(values::DenseNodeMap)
    return _CACHE_CONTAINER_OVERHEAD_BYTES +
           _cache_vector_retained_bytes(values.values) +
           _cache_vector_retained_bytes(values.active_indices)
end

function _plain_turtle_cache_entry_retained_bytes(entry::TurtleLightCacheEntry)
    responses = entry.responses_cache
    bytes = 4 * _CACHE_CONTAINER_OVERHEAD_BYTES # entry, response cache, dense storage, turtle
    bytes += _cache_vector_retained_bytes(entry.turtle.sectors)
    bytes += _CACHE_TURTLE_SECTOR_BYTES * length(entry.turtle.sectors)
    bytes += _sector_responses_host_bytes(responses)
    bytes += _cache_vector_retained_bytes(entry.sun_hits)
    for values in (
        responses.emitter_incident_power_par,
        responses.emitter_incident_power_nir,
        responses.emitter_escaped_power_par,
        responses.emitter_escaped_power_nir,
    )
        bytes += _cache_dense_map_retained_bytes(values)
    end

    for values in (
        entry.par_added_per_sector,
        entry.nir_added_per_sector,
        entry.par_iterations_per_sector,
        entry.nir_iterations_per_sector,
        entry.par_converged_per_sector,
        entry.nir_converged_per_sector,
    )
        bytes += _cache_vector_retained_bytes(values)
    end
    entry.scattering_graph === nothing || (bytes += Base.summarysize(entry.scattering_graph))
    bytes += 3 * _CACHE_EMPTY_DICT_BYTES
    return bytes
end

function _summarysize_turtle_cache_entry_retained_bytes(entry::TurtleLightCacheEntry)
    responses = entry.responses_cache
    # Measure every allocation retained only because this entry is resident.
    # `responses.prepared` is deliberately represented by one pointer-sized
    # scalar instead of traversed: the prepared geometry is owned by the parent
    # LightSimulationCache even when no turtle response is cached. Shared node
    # vectors reached through the response maps are counted, making this a
    # conservative retained-size measurement.
    retained = (
        entry.key,
        entry.turtle,
        UInt(0),
        responses.dense,
        responses.node_ids,
        responses.emitter_incident_power_par,
        responses.emitter_incident_power_nir,
        responses.emitter_escaped_power_par,
        responses.emitter_escaped_power_nir,
        responses.emitter_transfer,
        responses.scattering_topology,
        responses.sky_visible_sum,
        entry.sun_hits,
        entry.scattering_graph,
        entry.par_added_per_sector,
        entry.nir_added_per_sector,
        entry.extra_added_per_sector,
        entry.par_iterations_per_sector,
        entry.nir_iterations_per_sector,
        entry.par_converged_per_sector,
        entry.nir_converged_per_sector,
        entry.extra_iterations_per_sector,
        entry.extra_converged_per_sector,
        entry.resident_bytes,
        entry.last_used_tick,
    )
    graph = entry.scattering_graph
    if graph !== nothing
        dense = graph.dense[]
        if dense !== nothing && (!isempty(dense.device_cache) || !isempty(dense.static.device_cache))
            return _rastergpu_retained_bytes(retained, dense)
        end
    end
    return Base.summarysize(retained)
end

function _uses_plain_cache_accounting(entry::TurtleLightCacheEntry)
    responses = entry.responses_cache
    return responses.emitter_transfer === nothing &&
           responses.scattering_topology === nothing &&
           isempty(entry.extra_added_per_sector) &&
           isempty(entry.extra_iterations_per_sector) &&
           isempty(entry.extra_converged_per_sector)
end

function _turtle_cache_entry_retained_bytes(entry::TurtleLightCacheEntry)
    if _uses_plain_cache_accounting(entry)
        # The common no-emitter/no-scattering entry contains only vectors and
        # empty dictionaries. Count their storage directly instead of walking
        # the entire object graph with `summarysize`. The constants deliberately
        # overestimate Julia container/header storage so the cache cap remains
        # conservative.
        return _plain_turtle_cache_entry_retained_bytes(entry)
    end
    return _summarysize_turtle_cache_entry_retained_bytes(entry)
end

@inline function _dense_vector_from_node_values(values::Dict{Int,Float64}, geometry::InterceptionSceneData)
    out = zeros(Float64, length(geometry.node_ids))
    for (nid, v) in values
        out[geometry.node_index[nid]] = v
    end
    return out
end

function _float_dict_from_dense(node_ids::Vector{Int}, values::Vector{Float64})
    out = Dict{Int,Float64}()
    @inbounds for i in eachindex(node_ids)
        v = values[i]
        iszero(v) && continue
        out[node_ids[i]] = v
    end
    return out
end

@inline function _accumulate_scaled!(dst::Vector{Float64}, src::Vector{<:AbstractFloat}, scale::Float64)
    iszero(scale) && return dst
    @inbounds for i in eachindex(dst)
        dst[i] += src[i] * scale
    end
    return dst
end

@inline function _unit_directional_fluxes(turtle::TurtleGrid, sector_idx::Int; par::Float64=0.0, nir::Float64=0.0)
    ids = [s.id for s in turtle.sectors]
    n = length(ids)
    par_flux = zeros(Float64, n)
    nir_flux = zeros(Float64, n)
    par != 0.0 && (par_flux[sector_idx] = par)
    nir != 0.0 && (nir_flux[sector_idx] = nir)
    return DirectionalFluxes(ids, par_flux, nir_flux)
end

function _cache_supports_full_response(
    prepared::Union{Nothing,PreparedInterceptionData},
    ib::InterceptionBackend,
)
    prepared !== nothing || return false
    return ib isa Union{RasterCPUBackend,RasterGPUBackend}
end

function _cache_mode_for(
    prepared::Union{Nothing,PreparedInterceptionData},
    options::LightOptions,
    ib::InterceptionBackend,
    memory_limit_bytes::Int,
)
    _cache_supports_full_response(prepared, ib) || return :topology_fallback
    estimate = _estimate_light_cache_entry_bytes(prepared, options)
    estimate <= memory_limit_bytes || return :topology_fallback
    return options.all_in_turtle ? :full : :partial
end

# Only the GPU scattering path consumes edges from the interception pass.
_rastergpu_needs_edges(options, scattering_backend) =
    options.scattering && (scattering_backend === nothing || scattering_backend isa RasterGPUScatteringBackend)

function prepare_light_cache(
    scene::PlantGeom.SceneGeometry,
    models::LightModels,
    options::LightOptions;
    interception_backend=:raster_cpu,
    scattering_mode::Symbol=:raycast,
    scattering_backend::Union{Nothing,ScatteringBackend}=nothing,
    memory_limit_bytes=nothing,
)
    scene_unit = PlantGeom.scene_length_unit(scene)
    metre = PlantGeom.scene_length_unit(PlantGeom.SceneUnits())
    scene_unit == metre || throw(ArgumentError(
        "ArchimedLight expects scene coordinates in metres, but this scene declares " *
        "length unit $scene_unit. Convert geometry when assembling the PlantGeom scene " *
        "with `geometry_length_unit=...` and keep the target SceneUnits in metres.",
    ))
    ib = _resolve_interception_backend(interception_backend, scene, options)
    prepared =
        if ib isa RasterCPUBackend || ib isa RasterGPUBackend
            _prepare_interception_data(
                scene,
                models,
                options;
                include_budget_maps=true,
            )
        else
            nothing
        end
    interception_geometry =
        prepared === nothing ? _scene_geometry_for_interception(scene, models, options) : prepared.geometry
    render_geometry = _light_render_geometry(interception_geometry)
    component_metadata = _build_light_component_metadata(
        scene,
        models,
        options,
        interception_geometry;
        component_area_per_node=prepared === nothing ? nothing : prepared.component_area_per_node,
    )
    node_metadata =
        options.store_node_metadata && scene.mtg !== nothing ?
        _build_light_node_metadata(scene, models, options, interception_geometry) : nothing
    limit = memory_limit_bytes === nothing ? _default_light_cache_memory_limit() : Int(memory_limit_bytes)
    limit = max(limit, 1)
    estimated = prepared === nothing ? 0 : _estimate_light_cache_entry_bytes(prepared, options)
    rastergpu_data = nothing
    if ib isa RasterGPUBackend && prepared !== nothing
        rastergpu_data = _rastergpu_scene_data(prepared, ib.config;
            needs_edges=_rastergpu_needs_edges(options, scattering_backend))
    end
    mode = _cache_mode_for(prepared, options, ib, limit)
    return LightSimulationCache(
        scene,
        _light_scene_revision(scene),
        scene.face2node,
        models,
        options,
        interception_backend,
        ib,
        scattering_mode,
        scattering_backend,
        prepared,
        rastergpu_data,
        render_geometry,
        component_metadata,
        node_metadata,
        mode,
        estimated,
        limit,
        0,
        0,
        Dict{UInt64,TurtleLightCacheEntry}(),
    )
end

function cache_summary(cache::LightSimulationCache)
    zenith = cache.prepared === nothing ? nothing : cache.prepared.zenith[]
    cached_sector_count = sum(length(entry.turtle.sectors) for entry in values(cache.entries); init=0)
    cached_full_response_sector_count =
        sum(
            count(x -> !isnothing(x), entry.par_added_per_sector) +
            count(x -> !isnothing(x), entry.nir_added_per_sector) +
            sum(count(x -> !isnothing(x), band_values) for band_values in values(entry.extra_added_per_sector); init=0)
            for entry in values(cache.entries);
            init=0,
        )
    component_metadata = cache.component_metadata
    return (
        mode=cache.mode,
        requested_backend=cache.interception_backend,
        resolved_backend=cache.resolved_interception_backend,
        device=cache.rastergpu_data === nothing ? nothing : cache.rastergpu_data.backend,
        estimated_entry_bytes=cache.estimated_entry_bytes,
        resident_bytes=cache.resident_bytes,
        zenith_cached=zenith !== nothing,
        zenith_bytes=zenith === nothing ? 0 : sizeof(zenith),
        node_metadata_bytes=cache.node_metadata === nothing ? 0 : Base.summarysize(cache.node_metadata),
        node_metadata_count=cache.node_metadata === nothing ? 0 : length(cache.node_metadata.node_id),
        component_metadata_bytes=component_metadata === nothing ? 0 : Base.summarysize(component_metadata),
        component_metadata_count=component_metadata === nothing ? 0 : length(component_metadata.node_id),
        cached_turtle_count=length(cache.entries),
        cached_sector_count=cached_sector_count,
        cached_full_response_sector_count=cached_full_response_sector_count,
        memory_limit_bytes=cache.memory_limit_bytes,
        full_response_enabled=cache.mode != :topology_fallback,
    )
end

mutable struct LightSimulation{M,D}
    const sky_model::M
    diffuse_sky::D
    scene::PlantGeom.SceneGeometry
    models::LightModels
    options::LightOptions
    interception_backend::Any
    scattering_mode::Symbol
    scattering_backend::Union{Nothing,ScatteringBackend}
    memory_limit_bytes::Any
    cache::Union{Nothing,LightSimulationCache}
    validation::Union{Nothing,ValidationReport}
end

"""
    LightSimulation(scene, models; options=LightOptions(), sky_model=nothing, kwargs...)

Create a reusable light simulation. Expensive geometry preparation and radiation
caches are built lazily by [`run_light`](@ref).

Arguments:

- `scene`: prepared `PlantGeom.SceneGeometry` used by the solver.
- `models`: model specification accepted by [`prepare_models`](@ref).

Keywords:

- `options`: [`LightOptions`](@ref) controlling interception, scattering, and
  caching.
- `sky_model`: optional diffuse radiance model. The default `nothing` uses the
  built-in ARCHIMED model. With SkyDomes loaded, pass e.g. `StandardSky()`
  or `UniformSky()`. This affects weather and `SkyState` inputs only.
- `interception_backend`: interception backend selector or backend instance.
  The default is `:raster_cpu`.
- `scattering_mode`: scattering algorithm selector. The default is `:raycast`.
- `scattering_backend`: optional scattering backend instance.
- `memory_limit_bytes`: optional limit for resident directional-response cache
  data. `nothing` uses the package default.
"""
function LightSimulation(
    scene::PlantGeom.SceneGeometry,
    models;
    options::LightOptions=LightOptions(),
    sky_model=nothing,
    interception_backend=:raster_cpu,
    scattering_mode::Symbol=:raycast,
    scattering_backend::Union{Nothing,ScatteringBackend}=nothing,
    memory_limit_bytes=nothing,
)
    LightSimulation(
        sky_model,
        _prepare_diffuse_sky(sky_model, options),
        scene,
        prepare_models(models),
        options,
        interception_backend,
        scattering_mode,
        scattering_backend,
        memory_limit_bytes,
        nothing,
        nothing,
    )
end

function _drop_light_cache!(sim::LightSimulation)
    sim.cache = nothing
    sim.validation = nothing
    return sim
end

_light_scene_revision(scene) = scene.mtg === nothing ? nothing : PlantGeom.scene_version(scene)

function _ensure_light_cache!(sim::LightSimulation)
    cache = sim.cache
    if cache !== nothing
        # PlantGeom replaces the face map when rebuilding the merged mesh.
        # A version bump alone can also mean that only the MTG was edited.
        if cache.scene === sim.scene && cache.scene_face2node === sim.scene.face2node
            cache.scene_revision == _light_scene_revision(sim.scene) && return cache
            throw(ArgumentError(
                "The scene MTG changed without a refreshed face map. " *
                "Rebuild the scene geometry and call `update_scene!(sim, new_scene)` before running light.",
            ))
        end
        _drop_light_cache!(sim)
    end
    report = check_simulation(sim)
    if !isempty(report.errors)
        error(_validation_error_message(
            "Invalid light simulation",
            report;
            next="Run `check_simulation(sim)` and `summarize_scene(sim.scene; models=sim.models)` to inspect the scene/model inputs.",
        ))
    end
    sim.validation = report
    sim.cache = prepare_light_cache(
        sim.scene,
        sim.models,
        sim.options;
        interception_backend=sim.interception_backend,
        scattering_mode=sim.scattering_mode,
        scattering_backend=sim.scattering_backend,
        memory_limit_bytes=sim.memory_limit_bytes,
    )
    return sim.cache
end

"""
    zenith_areas(sim::LightSimulation; pixel_size=sim.options.pixel_size,
                 toricity=sim.options.toricity)

Return a fresh dictionary of horizontal first-contact areas (m²) keyed by
geometry node ID. Sheltered surfaces have zero area. Virtual sensors and
ignored geometry are excluded. All physical faces block vertical rays from
above, regardless of optical transmission, side or `area_ratio`.

A triangle raster simulation retains its exact zenith projection when it
occurs, even with `cache_radiation=false`. If needed, this call projects just
the vertical direction. A different pixel size or boundary condition uses a
separate CPU projection and leaves the simulation grid and its cache intact.
Use [`update_scene!`](@ref) after changing geometry.

```julia
areas = zenith_areas(sim)
first_contact_kg = sum(values(areas)) * rainfall_mm
```
"""
function zenith_areas(sim::LightSimulation; pixel_size::Real=sim.options.pixel_size,
                      toricity::Bool=sim.options.toricity)
    cache = _ensure_light_cache!(sim)
    options = cache.options
    prepared = cache.prepared
    prepared === nothing && throw(ArgumentError("Zenith areas require a triangle raster backend"))
    native = pixel_size == options.pixel_size && toricity == options.toricity
    if !native
        options = LightOptions(options; pixel_size=Float64(pixel_size), toricity,
            scattering=false, area_ratio=false, cache_pixel_table=false)
        prepared = _prepare_interception_data(cache.scene, cache.models, options)
    end
    if isnothing(prepared.zenith[])
        direction = StaticArrays.SVector(0.0, 0.0, 1.0)
        if native && cache.rastergpu_data !== nothing
            _rastergpu_project_direction!(cache.rastergpu_data, direction, options)
        else
            projection = _prepared_direction_projection(prepared, direction, options)
            prepared.zenith[] = _geometric_zenith(prepared, projection, options)
        end
    end
    areas = something(prepared.zenith[])
    return Dict{Int,Float64}(id => areas[i] for (i,id) in enumerate(prepared.geometry.node_ids)
                             if !prepared.virtual_node_mask[i])
end

function _validation_error_message(title::AbstractString, report::ValidationReport; next::AbstractString="")
    parts = String[string(title, ":")]
    append!(parts, ["- " * e for e in report.errors])
    if !isempty(report.warnings)
        push!(parts, "Warnings:")
        append!(parts, ["- " * w for w in report.warnings])
    end
    isempty(next) || push!(parts, next)
    return join(parts, "\n")
end

"""
    update_scene!(sim, new_scene)

Replace the scene and immediately release all prepared data tied to the old
scene. The next `run_light` call prepares the new scene lazily.

Arguments:

- `sim`: [`LightSimulation`](@ref) to update in place.
- `new_scene`: replacement `PlantGeom.SceneGeometry`.
"""
function update_scene!(sim::LightSimulation, new_scene::PlantGeom.SceneGeometry)
    _drop_light_cache!(sim)
    sim.scene = new_scene
    return sim
end

"""
    update_models!(sim, new_models)

Replace the model specification in `sim` and release all prepared cache data.
The next [`run_light`](@ref) call prepares the new models lazily.

Arguments:

- `sim`: [`LightSimulation`](@ref) to update in place.
- `new_models`: replacement model specification accepted by
  [`prepare_models`](@ref).
"""
function update_models!(sim::LightSimulation, new_models)
    _drop_light_cache!(sim)
    sim.models = prepare_models(new_models)
    return sim
end

"""
    update_options!(sim, new_options)

Replace the runtime options in `sim` and release all prepared cache data. The
next [`run_light`](@ref) call prepares data using the new options.

Arguments:

- `sim`: [`LightSimulation`](@ref) to update in place.
- `new_options`: replacement [`LightOptions`](@ref).
"""
function update_options!(sim::LightSimulation, new_options::LightOptions)
    diffuse_sky = _prepare_diffuse_sky(sim.sky_model, new_options)
    _drop_light_cache!(sim)
    sim.options = new_options
    sim.diffuse_sky = diffuse_sky
    return sim
end

"""
    cache_summary(sim)

Return the requested and resolved interception backends, the active device and the radiation cache state for a
[`LightSimulation`](@ref).

Arguments:

- `sim`: simulation whose prepared cache should be summarized. If no cache has
  been prepared yet, the summary reports `mode=:unprepared`.
"""
function cache_summary(sim::LightSimulation)
    sim.cache === nothing && return (
        mode=:unprepared,
        zenith_cached=false,
        zenith_bytes=0,
        requested_backend=sim.interception_backend,
        resolved_backend=nothing,
        device=nothing,
        estimated_entry_bytes=0,
        resident_bytes=0,
        node_metadata_bytes=0,
        node_metadata_count=0,
        component_metadata_bytes=0,
        component_metadata_count=0,
        cached_turtle_count=0,
        cached_sector_count=0,
        cached_full_response_sector_count=0,
        memory_limit_bytes=sim.memory_limit_bytes === nothing ? _default_light_cache_memory_limit() : Int(sim.memory_limit_bytes),
        full_response_enabled=false,
    )
    return cache_summary(sim.cache)
end

"""
    check_scene(scene)::ValidationReport

Validate basic scene readiness for light interception.

Arguments:

- `scene`: `PlantGeom.SceneGeometry` to check for geometry nodes, faces, and a
  valid xy domain.
"""
function check_scene(scene::PlantGeom.SceneGeometry)
    errors = String[]
    warnings = String[]
    infos = String[]
    isempty(scene.face2node) && push!(errors, "Scene has no geometry faces.")
    isempty(scene.nodes) && push!(errors, "Scene has no geometric nodes.")
    scene.scene_xy_bounds === nothing && push!(errors, "Scene has no XY domain. Pass `domain=` to `PlantGeom.make_scene` or `scene_xy_bounds=` to `PlantGeom.prepare_scene`.")
    if scene.scene_xy_bounds !== nothing
        xmin, ymin, xmax, ymax = scene.scene_xy_bounds
        (xmax > xmin && ymax > ymin) || push!(errors, "Scene XY domain must satisfy xmax > xmin and ymax > ymin.")
    end
    push!(infos, "$(length(scene.nodes)) geometric node(s) found.")
    return ValidationReport(errors, warnings, infos)
end

function _missing_model_pairs(scene::PlantGeom.SceneGeometry, models::LightModels)
    node_ids = unique(scene.face2node)
    node_group, node_type = _scene_group_type_maps(scene, node_ids)
    return _missing_model_pairs(node_ids, models, node_group, node_type)
end

function _missing_model_pairs(node_ids, models::LightModels, node_group, node_type)
    missing = Set{Tuple{String,String}}()
    ignored = _ignored_group_types(models)
    ignored_nodes = _ignored_node_ids(node_ids, node_group, node_type, ignored)
    for nid in node_ids
        nid in ignored_nodes && continue
        group = strip(get(node_group, nid, ""))
        type_name = strip(get(node_type, nid, ""))
        _type_model(models, group, type_name) === nothing && push!(missing, (group, type_name))
    end
    return sort!(collect(missing))
end

function _missing_models_snippet(missing::Vector{Tuple{String,String}})
    isempty(missing) && return ""
    grouped = OrderedDict{String,Vector{String}}()
    for (group, type_name) in missing
        push!(get!(grouped, group, String[]), type_name)
    end
    lines = ["Add model entries for these geometric nodes, for example:", "models = models_for("]
    for (group, types) in grouped
        push!(lines, "    $(repr(group)) => (")
        for type_name in types
            push!(lines, "        $(repr(type_name)) => translucent(par=0.15, nir=0.90),")
        end
        push!(lines, "    ),")
    end
    push!(lines, ")")
    return join(lines, "\n")
end

"""
    check_models(scene, models)::ValidationReport

Validate that `models` cover the geometric group/type pairs present in `scene`.

Arguments:

- `scene`: `PlantGeom.SceneGeometry` whose geometric nodes define the required
  group/type pairs.
- `models`: model specification accepted by [`prepare_models`](@ref).
"""
function check_models(scene::PlantGeom.SceneGeometry, models)
    lm = prepare_models(models)
    missing = _missing_model_pairs(scene, lm)
    errors = String[]
    if !isempty(missing)
        details = join(["group=$(repr(g)), type=$(repr(t))" for (g, t) in missing], "; ")
        push!(errors, "Missing model(s) for geometric node group/type pairs: $details.\n" * _missing_models_snippet(missing))
    end
    infos = ["Models are checked only for nodes with geometry."]
    return ValidationReport(errors, String[], infos)
end

"""
    summarize_scene(scene; models=nothing)

Return a `SceneSummary` describing the prepared scene domain, geometric nodes,
faces, group/type pairs, object ids, and missing model pairs.

Pass `models` to include a model coverage check in the summary.

Arguments:

- `scene`: `PlantGeom.SceneGeometry` to summarize.

Keywords:

- `models`: optional model specification used to report missing group/type
  coverage.
"""
function summarize_scene(scene::PlantGeom.SceneGeometry; models=nothing)
    buckets = Dict{Tuple{String,String},NamedTuple}()
    face_counts = Dict{Int,Int}()
    for nid in scene.face2node
        face_counts[nid] = get(face_counts, nid, 0) + 1
    end
    object_values = Dict{Int,Any}()
    groups, types = _scene_group_type_maps(scene, keys(scene.nodes); object_values)
    all_object_ids = Set{Int}()
    for nid in keys(scene.nodes)
        group, type_name = groups[nid], types[nid]
        object_id = _as_int_or_default(get(object_values, nid, nothing), -1)
        object_id > 0 && push!(all_object_ids, object_id)
        key = (group, type_name)
        current = get(buckets, key, (nodes=0, faces=0, area=0.0, object_ids=Set{Int}()))
        object_ids = current.object_ids
        object_id > 0 && push!(object_ids, object_id)
        buckets[key] = (
            nodes=current.nodes + 1,
            faces=current.faces + get(face_counts, nid, 0),
            area=current.area + Float64(_scene_area(scene, nid, 0.0)),
            object_ids=object_ids,
        )
    end
    group_types = NamedTuple[]
    for ((group, type_name), data) in sort!(collect(buckets); by=x -> x[1])
        push!(
            group_types,
            (
                group=group,
                type=type_name,
                nodes=data.nodes,
                faces=data.faces,
                area=data.area,
                object_ids=sort!(collect(data.object_ids)),
            ),
        )
    end
    missing = models === nothing ? Tuple{String,String}[] :
        _missing_model_pairs(collect(keys(face_counts)), prepare_models(models), groups, types)
    warnings = String[]
    scene.scene_xy_bounds === nothing && push!(warnings, "Scene has no XY domain. Pass `domain=` to `PlantGeom.make_scene` or `scene_xy_bounds=` to `PlantGeom.prepare_scene`.")
    isempty(scene.nodes) && push!(warnings, "Scene has no geometric nodes.")
    domain = scene.scene_xy_bounds === nothing ? nothing : Tuple(Float64(v) for v in scene.scene_xy_bounds)
    return SceneSummary(domain, length(scene.nodes), length(scene.face2node), length(all_object_ids), group_types, missing, warnings)
end

function _meteo_rows_and_indices_for_check(
    meteo,
    options::LightOptions;
    apply_selection::Bool=true,
)
    table =
        meteo isa PlantMeteo.TimeStepTable ? meteo :
        Tables.istable(typeof(meteo)) ? _as_plantmeteo_table(meteo) : nothing
    table === nothing && return Any[meteo], [1]
    if apply_selection && !isempty(table)
        table, source_indices = _select_meteo_with_source_indices_local(table, options)
        return _meteo_rows(table), source_indices
    end
    return _meteo_rows(table), collect(1:length(table))
end

function _meteo_rows_for_check(
    meteo,
    options::LightOptions;
    apply_selection::Bool=true,
)
    rows, _ = _meteo_rows_and_indices_for_check(
        meteo,
        options;
        apply_selection=apply_selection,
    )
    return rows
end

"""
    check_meteo(meteo; options=LightOptions(), check_boundaries=options.check_meteo_boundaries)::ValidationReport

Validate meteo rows for required solar geometry, radiation inputs, and timestep
duration data.

Arguments:

- `meteo`: a meteo row, `PlantMeteo.TimeStepTable`, or Tables.jl-compatible
  table.

Keywords:

- `options`: [`LightOptions`](@ref) used for checks that depend on runtime
  meteo handling.
- `check_boundaries`: check physical ranges for used meteo values. Missing,
  nonfinite, derivability, and conflicting-input checks are always performed.
"""
function check_meteo(
    meteo;
    options::LightOptions=LightOptions(),
    check_boundaries::Bool=options.check_meteo_boundaries,
    _apply_selection::Bool=true,
    _row_indices::Union{Nothing,Vector{Int}}=nothing,
)
    rows = Any[]
    selected_indices = Int[]
    errors = String[]
    warnings = String[]
    infos = String[]
    try
        rows, selected_indices = _meteo_rows_and_indices_for_check(
            meteo,
            options;
            apply_selection=_apply_selection,
        )
        _row_indices === nothing || (selected_indices = _row_indices)
    catch err
        push!(errors, "Could not read meteo input as a table or row: $(sprint(showerror, err))")
        return ValidationReport(errors, warnings, infos)
    end
    isempty(rows) && push!(errors, "Meteo input has no rows.")
    isempty(rows) && return ValidationReport(errors, warnings, infos)

    length(selected_indices) == length(rows) || error("Internal meteo row-index mismatch.")
    for (i, row) in enumerate(rows)
        source_index = selected_indices[i]
        result = _resolve_meteo_step(
            row,
            options;
            row_index=source_index,
            check_boundaries=check_boundaries,
        )
        append!(errors, result.errors)
        append!(warnings, result.warnings)
        append!(infos, result.infos)
        if result.step === nothing && isempty(result.errors)
            push!(errors, "Meteo row $source_index could not be resolved for an unknown reason.")
        end
    end
    push!(infos, "$(length(rows)) meteo row(s) checked.")
    return ValidationReport(unique(errors), unique(warnings), unique(infos))
end

"""
    summarize_meteo(meteo; options=LightOptions(), check_boundaries=options.check_meteo_boundaries)

Return a `MeteoSummary` describing row count, columns, timestep duration,
radiation inputs, and the detected solar-geometry path for a meteo table or row.

Arguments:

- `meteo`: a meteo row, `PlantMeteo.TimeStepTable`, or Tables.jl-compatible
  table.

Keywords:

- `options`: [`LightOptions`](@ref) used for checks that depend on runtime
  meteo handling.
- `check_boundaries`: check physical ranges while resolving the summary.
"""
function summarize_meteo(
    meteo;
    options::LightOptions=LightOptions(),
    check_boundaries::Bool=options.check_meteo_boundaries,
)
    warnings = String[]
    rows, source_indices = try
        _meteo_rows_and_indices_for_check(meteo, options)
    catch err
        push!(warnings, "Could not read meteo input as a table or row: $(sprint(showerror, err))")
        return MeteoSummary(0, Symbol[], nothing, false, String[], "unknown", warnings)
    end
    if isempty(rows)
        push!(warnings, "Meteo input has no rows.")
        return MeteoSummary(0, Symbol[], nothing, false, String[], "unknown", warnings)
    end
    first_row = first(rows)
    columns = Symbol[Symbol(name) for name in _row_propertynames(first_row)]
    first_resolution = _resolve_meteo_step(
        first_row,
        options;
        row_index=first(source_indices),
        check_boundaries=check_boundaries,
    )
    append!(warnings, first_resolution.errors)
    append!(warnings, first_resolution.warnings)
    radiation_inputs = String[]
    solar_geometry = "unknown"
    if first_resolution.step !== nothing && isempty(first_resolution.errors)
        step = first_resolution.step
        for (logical_name, label) in (
            (:ri_sw_f, "RI_SW_f"),
            (:ri_par_f, "RI_PAR_f"),
            (:ri_nir_f, "RI_NIR_f"),
            (:ri_sw_direct, "RI_SW_f_direct"),
            (:ri_sw_diffuse, "RI_SW_f_diffuse"),
            (:direct_fraction, "direct_fraction"),
            (:clearness, "clearness"),
        )
            source = get(step.sources, logical_name, nothing)
            source === nothing && continue
            source in getproperty(_METEO_ALIASES, logical_name) || continue
            push!(radiation_inputs, label)
        end
        solar_geometry =
            step.solar_geometry_source == :explicit ? "explicit sun_azimuth/sun_elevation" :
            step.solar_geometry_source == :zero_forcing_default ? "irrelevant for zero radiation" :
            "reconstructed from date/time and latitude"
    else
        has_sun =
            (:sun_azimuth in columns || :sun_azimut in columns) &&
            (:sun_elevation in columns)
        latitude = _row_value(first_row, [:latitude, :lat], NaN)
        solar_geometry =
            has_sun ? "explicit sun_azimuth/sun_elevation" :
            isfinite(latitude) ? "reconstructed from date/time and latitude" :
            "missing latitude or explicit sun position"
    end
    duration_values = Float64[]
    for (i, row) in enumerate(rows)
        source_index = source_indices[i]
        resolution = _resolve_meteo_step(
            row,
            options;
            row_index=source_index,
            check_boundaries=check_boundaries,
        )
        append!(warnings, resolution.errors)
        append!(warnings, resolution.warnings)
        resolution.step === nothing ||
            push!(duration_values, resolution.step.duration_seconds)
    end
    duration_seconds = isempty(duration_values) ? nothing : first(duration_values)
    variable_duration =
        !isempty(duration_values) && any(v -> !isapprox(v, first(duration_values); rtol=0.0, atol=1e-9), duration_values)
    report = check_meteo(
        meteo;
        options=options,
        check_boundaries=check_boundaries,
    )
    append!(warnings, report.errors)
    append!(warnings, report.warnings)
    return MeteoSummary(length(rows), columns, duration_seconds, variable_duration, radiation_inputs, solar_geometry, unique(warnings))
end

function _inferred_radiation_input_columns(row)
    inputs = String[]
    _has_any_column(row, [:clearness, :Kt]) && push!(inputs, "clearness")
    _has_any_column(row, [:RI_SW_f, :Ri_SW_f, :Rg, :rg, :sw_global, :global]) && push!(inputs, "RI_SW_f")
    _has_any_column(row, [:RI_PAR_f, :Ri_PAR_f, :PAR, :par]) && push!(inputs, "RI_PAR_f")
    _has_any_column(row, [:RI_NIR_f, :Ri_NIR_f, :NIR, :nir]) && push!(inputs, "RI_NIR_f")
    return inputs
end

"""
    check_simulation(sim)::ValidationReport
    check_simulation(scene, meteo; models, options=LightOptions(), check_boundaries=options.check_meteo_boundaries)::ValidationReport

Validate a reusable simulation or the separate inputs needed to build and run
one.

Arguments:

- `sim`: [`LightSimulation`](@ref) to validate.
- `scene`: `PlantGeom.SceneGeometry` to validate when checking separate inputs.
- `meteo`: meteo row or table to validate when checking separate inputs.

Keywords:

- `models`: required model specification when checking separate inputs.
- `options`: [`LightOptions`](@ref) used for meteo validation.
- `check_boundaries`: check physical ranges for used meteo values.
"""
function check_simulation(sim::LightSimulation)
    _merge_reports(check_scene(sim.scene), check_models(sim.scene, sim.models))
end

function check_simulation(
    scene::PlantGeom.SceneGeometry,
    meteo;
    models,
    options::LightOptions=LightOptions(),
    check_boundaries::Bool=options.check_meteo_boundaries,
)
    _merge_reports(
        check_scene(scene),
        check_models(scene, models),
        check_meteo(
            meteo;
            options=options,
            check_boundaries=check_boundaries,
        ),
    )
end

@inline _series_progress_enabled(io::IO=stderr) = io isa Base.TTY

function _format_progress_seconds(seconds::Float64)
    if !isfinite(seconds)
        return "?"
    elseif seconds < 60
        return string(round(seconds; digits=1), "s")
    else
        minutes = floor(Int, seconds ÷ 60)
        rem_seconds = seconds - 60 * minutes
        return string(minutes, "m", lpad(string(round(rem_seconds; digits=1)), 4, '0'), "s")
    end
end

function _report_series_progress!(
    io::IO,
    cache::LightSimulationCache,
    i::Int,
    n::Int,
    started_ns::UInt64,
    last_report_ns::Base.RefValue{UInt64};
    force::Bool=false,
)
    _series_progress_enabled(io) || return nothing
    now_ns = time_ns()
    min_interval_ns = 2_000_000_000
    min_step_delta = max(cld(n, 100), 1)
    !force && i < n && (now_ns - last_report_ns[] < min_interval_ns) && (i % min_step_delta != 0) && return nothing
    elapsed = (now_ns - started_ns) / 1.0e9
    rate = elapsed > 0 ? i / elapsed : 0.0
    remaining = rate > 0 ? (n - i) / rate : Inf
    pct = n > 0 ? 100 * i / n : 100.0
    mode_label =
        cache.mode === :full ? "full-cache" :
        cache.mode === :partial ? "partial-cache" :
        "topology-fallback"
    print(
        io,
        "\r[ArchimedLight] run_light_series ",
        i,
        "/",
        n,
        " (",
        round(pct; digits=1),
        "%, ",
        mode_label,
        ", elapsed=",
        _format_progress_seconds(elapsed),
        ", eta=",
        _format_progress_seconds(remaining),
        ")",
    )
    if i == n
        print(io, "\n")
    end
    flush(io)
    last_report_ns[] = now_ns
    return nothing
end

function _touch_cache_entry!(cache::LightSimulationCache, entry::TurtleLightCacheEntry)
    cache.tick += 1
    entry.last_used_tick = cache.tick
    return entry
end

@inline function _cache_can_store_bytes(cache::LightSimulationCache, required_bytes::Int)
    required_bytes >= 0 || return false
    return Int128(cache.resident_bytes) + required_bytes <= cache.memory_limit_bytes
end

function _evict_cache_entries!(cache::LightSimulationCache, required_bytes::Int; protect_key::Union{Nothing,UInt64}=nothing)
    cache.mode == :partial || return nothing
    while cache.resident_bytes + required_bytes > cache.memory_limit_bytes && !isempty(cache.entries)
        victim_key = nothing
        victim_tick = typemax(Int)
        for (key, entry) in cache.entries
            key == protect_key && continue
            if entry.last_used_tick < victim_tick
                victim_key = key
                victim_tick = entry.last_used_tick
            end
        end
        victim_key === nothing && break
        victim = cache.entries[victim_key]
        cache.resident_bytes = max(cache.resident_bytes - victim.resident_bytes, 0)
        delete!(cache.entries, victim_key)
    end
    return nothing
end

include("rastergpu_cache.jl")

function _build_turtle_cache_entry!(
    cache::LightSimulationCache,
    key::UInt64,
    turtle::TurtleGrid,
)
    prepared = cache.prepared
    prepared === nothing && error("Cannot build full-response cache entry without prepared interception data.")
    fixed_turtle = TurtleGrid(filter(s -> s.source != :sun, turtle.sectors))
    reserve_sun = !cache.options.all_in_turtle
    responses = if cache.rastergpu_data === nothing
        _build_sector_responses(
            prepared, cache.scene, cache.models, fixed_turtle, cache.options; reserve_sun,
        )
    else
        _rastergpu_sector_responses(cache.rastergpu_data, cache, fixed_turtle, reserve_sun)::SectorResponsesCache
    end
    n = _sector_count(responses)
    entry = TurtleLightCacheEntry(
        key,
        fixed_turtle,
        responses,
        reserve_sun ? zeros(Int, length(responses.node_ids)) : Int[],
        fill(nothing, n),
        fill(nothing, n),
        Dict{String,Vector{Union{Nothing,Vector{Float64}}}}(),
        zeros(Int, n),
        zeros(Int, n),
        fill(true, n),
        fill(true, n),
        Dict{String,Vector{Int}}(),
        Dict{String,Vector{Bool}}(),
        nothing,
        0,
        0,
    )
    _update_sun_response!(cache, entry, turtle)
    base_bytes = _turtle_cache_entry_retained_bytes(entry)
    entry.resident_bytes = base_bytes
    cache.mode == :partial && _evict_cache_entries!(cache, base_bytes)
    if !_cache_can_store_bytes(cache, base_bytes)
        # A built entry can exceed its pre-build estimate because it also owns
        # sparse active-index vectors, scattering topology, and container
        # storage. Finish this step with the transient response, then use the
        # uncached topology path later.
        cache.mode = :topology_fallback
        return _touch_cache_entry!(cache, entry)
    end
    cache.entries[key] = entry
    cache.resident_bytes += base_bytes
    return _touch_cache_entry!(cache, entry)
end

function _update_sun_response!(
    cache::LightSimulationCache,
    entry::TurtleLightCacheEntry,
    turtle::TurtleGrid,
)
    old_sun = findfirst(s -> s.source == :sun, entry.turtle.sectors)
    new_sun = findfirst(s -> s.source == :sun, turtle.sectors)
    unchanged = old_sun === nothing ? new_sun === nothing :
                new_sun !== nothing &&
                entry.turtle.sectors[old_sun].direction == turtle.sectors[new_sun].direction
    unchanged && return false

    responses = entry.responses_cache
    geometry = responses.prepared.geometry
    slot = _sector_count(responses)
    areas = @view responses.dense.projected_area_by_sector[:, slot]
    hits = _hits_all_sectors(responses)
    new_hits = zeros(Int, length(hits))
    visible_area = if new_sun === nothing
        zeros(Float64, length(areas))
    elseif cache.rastergpu_data !== nothing
        _rastergpu_sun_response!(
            new_hits, cache.rastergpu_data, turtle.sectors[new_sun].direction, cache.options,
        )::Vector{Float64}
    else
        projection = _prepared_direction_projection(
            responses.prepared, turtle.sectors[new_sun].direction, cache.options,
        )
        projected_area = _first_order_visible_area(responses.prepared, projection,
            turtle.sectors[new_sun].direction, cache.options,
            _prepared_opaque_ground_context(responses.prepared))
        _accumulate_projection_hits!(new_hits, projection, geometry)
        projected_area
    end
    # Finish projection before replacing the accepted direction, so a failed
    # projection cannot leave the previous response partially invalidated.
    @inbounds for i in eachindex(hits)
        hits[i] += new_hits[i] - entry.sun_hits[i]
        entry.sun_hits[i] = new_hits[i]
    end
    copyto!(areas, visible_area)
    # Only the moving direction's unit scattering responses become stale.
    entry.par_added_per_sector[slot] = nothing
    entry.nir_added_per_sector[slot] = nothing
    entry.par_iterations_per_sector[slot] = 0
    entry.nir_iterations_per_sector[slot] = 0
    entry.par_converged_per_sector[slot] = true
    entry.nir_converged_per_sector[slot] = true
    # The result exposes a mutable sector vector. Keep the cached grid
    # private so an edit to a past result cannot mask a moving sun. Fixed
    # sectors already belong to this entry. Only sunrise and sunset change
    # the number of sectors used by the memory accounting below.
    if old_sun === nothing || new_sun === nothing
        entry.turtle = TurtleGrid(copy(turtle.sectors))
    else
        entry.turtle.sectors[old_sun] = turtle.sectors[new_sun]
    end
    return true
end

function _get_turtle_cache_entry!(
    cache::LightSimulationCache,
    turtle::TurtleGrid,
)
    key = _turtle_cache_key(turtle, cache.options)
    if haskey(cache.entries, key)
        entry = cache.entries[key]
        old_turtle = entry.turtle
        old_par_sun = last(entry.par_added_per_sector)
        old_nir_sun = last(entry.nir_added_per_sector)
        if _update_sun_response!(cache, entry, turtle)
            # Invalidating a solar response releases its retained unit vectors.
            # Geometry/index storage has fixed capacity, but sunrise can grow
            # the turtle metadata from n sky sectors to n + 1 sectors. Measure
            # only those changes, rather than walking the fixed graph/cache on
            # every new sun position.
            # A caller's vector can have spare capacity. Measure the copy
            # owned by the entry, and skip the walk for an in-place sun move.
            current_turtle = entry.turtle
            turtle_delta = if current_turtle === old_turtle
                0
            elseif _uses_plain_cache_accounting(entry)
                sizeof(current_turtle.sectors) - sizeof(old_turtle.sectors) +
                _CACHE_TURTLE_SECTOR_BYTES * (length(current_turtle.sectors) - length(old_turtle.sectors))
            else
                Base.summarysize(current_turtle) - Base.summarysize(old_turtle)
            end
            released_bytes = (old_par_sun === nothing ? 0 : Base.summarysize(old_par_sun)) +
                             (old_nir_sun === nothing ? 0 : Base.summarysize(old_nir_sun))
            retained_bytes = entry.resident_bytes + turtle_delta - released_bytes
            additional_bytes = max(retained_bytes - entry.resident_bytes, 0)
            cache.mode == :partial &&
                _evict_cache_entries!(cache, additional_bytes; protect_key=entry.key)
            if _cache_can_store_bytes(cache, additional_bytes)
                cache.resident_bytes += retained_bytes - entry.resident_bytes
            else
                # Complete this step transiently if even the current direction
                # cannot fit. Never keep an entry above the hard memory cap.
                delete!(cache.entries, entry.key)
                cache.resident_bytes -= entry.resident_bytes
                cache.mode = :topology_fallback
            end
            entry.resident_bytes = retained_bytes
        end
        return _touch_cache_entry!(cache, entry)
    end
    return _build_turtle_cache_entry!(cache, key, turtle)
end

function _cached_scattering_graph!(
    cache::LightSimulationCache,
    entry::TurtleLightCacheEntry,
)
    graph = entry.scattering_graph
    graph !== nothing && return graph
    topology = entry.responses_cache.scattering_topology
    topology === nothing && error("Cached sector scattering requires a scattering topology.")
    previous_dense_static = topology.dense_static[]
    # The transfer graph depends on all-sector hit counts and static topology,
    # not on which unit sector provides the initial power.
    first = _combine_single_sector_response(entry.responses_cache, 1, "PAR", false)
    backend = _cached_scattering_backend(cache)
    graph = build_scattering_transfer_graph(topology, first, cache.options, backend)
    entry.scattering_graph = graph
    retained_bytes = _turtle_cache_entry_retained_bytes(entry)
    additional_bytes = max(retained_bytes - entry.resident_bytes, 0)
    cache.mode == :partial &&
        _evict_cache_entries!(cache, additional_bytes; protect_key=entry.key)
    entry_is_resident = get(cache.entries, entry.key, nothing) === entry
    if entry_is_resident && _cache_can_store_bytes(cache, additional_bytes)
        cache.resident_bytes += retained_bytes - entry.resident_bytes
        entry.resident_bytes = retained_bytes
    else
        # Use the freshly built graph for this call without retaining it when
        # doing so would exceed the cache's hard memory cap.
        entry.scattering_graph = nothing
        topology.dense_static[] = previous_dense_static
    end
    return graph
end

function _scattering_device_cache_snapshot(graph::ScatteringTransferGraph)
    previous_dense = graph.dense[]
    dense = _dense_scattering_graph(graph)
    return (
        graph=graph,
        previous_dense=previous_dense,
        dense=dense,
        static_cache=copy(dense.static.device_cache),
        graph_cache=copy(dense.device_cache),
    )
end

function _restore_scattering_device_caches!(snapshot)
    empty!(snapshot.dense.static.device_cache)
    merge!(snapshot.dense.static.device_cache, snapshot.static_cache)
    empty!(snapshot.dense.device_cache)
    merge!(snapshot.dense.device_cache, snapshot.graph_cache)
    snapshot.graph.dense[] = snapshot.previous_dense
    return nothing
end

# A failing solver may already have uploaded buffers. Roll them back so a
# retry cannot mistake them for storage charged by an earlier successful solve.
function _solve_with_device_snapshot(solve, graph::ScatteringTransferGraph)
    snapshot = _scattering_device_cache_snapshot(graph)
    try
        return solve(), snapshot
    catch
        _restore_scattering_device_caches!(snapshot)
        rethrow()
    end
end

function _scattering_retained_bytes(entry::TurtleLightCacheEntry, snapshot, response)
    # The two device dictionaries only grow by get! during a solve. Recount
    # shared storage on the first upload of a band or a lazy graph build.
    dense = snapshot.dense
    if entry.scattering_graph !== snapshot.graph ||
       snapshot.previous_dense === nothing ||
       length(dense.static.device_cache) != length(snapshot.static_cache) ||
       length(dense.device_cache) != length(snapshot.graph_cache)
        return _turtle_cache_entry_retained_bytes(entry)
    end
    # Sector slots and their metadata are preallocated. Only a fresh PAR/NIR
    # vector survives the solve, matching the deduction when the sun moves.
    response === nothing && return entry.resident_bytes
    isempty(response) && return _turtle_cache_entry_retained_bytes(entry)
    return entry.resident_bytes + Base.summarysize(response)
end

function _commit_cached_entry_growth!(
    cache::LightSimulationCache,
    entry::TurtleLightCacheEntry,
    device_snapshot,
    response::Union{Nothing,Vector{Float64}}=nothing,
)
    retained_bytes = _scattering_retained_bytes(entry, device_snapshot, response)
    additional_bytes = max(retained_bytes - entry.resident_bytes, 0)
    retained_bytes <= cache.memory_limit_bytes && cache.mode == :partial &&
        _evict_cache_entries!(cache, additional_bytes; protect_key=entry.key)
    entry_is_resident = get(cache.entries, entry.key, nothing) === entry
    if entry_is_resident && _cache_can_store_bytes(cache, additional_bytes)
        cache.resident_bytes += retained_bytes - entry.resident_bytes
        entry.resident_bytes = retained_bytes
        return true
    end
    _restore_scattering_device_caches!(device_snapshot)
    return false
end

function _sector_band_cache_vectors!(
    entry::TurtleLightCacheEntry,
    band_u::String,
)
    if band_u == "PAR"
        return entry.par_added_per_sector, entry.par_iterations_per_sector, entry.par_converged_per_sector
    elseif band_u == "NIR"
        return entry.nir_added_per_sector, entry.nir_iterations_per_sector, entry.nir_converged_per_sector
    else
        return nothing, nothing, nothing
    end
end

function _fill_sector_band_initial_matrix!(
    initial_power_by_sector::Matrix{Float64},
    responses::SectorResponsesCache,
    sector_indices::Vector{Int},
    band_u::String,
)
    emitter =
        band_u == "NIR" ? _emitter_incident_power_nir(responses) : _emitter_incident_power_par(responses)
    emitter_active =
        band_u == "NIR" ? _emitter_incident_power_nir_active(responses) :
        _emitter_incident_power_par_active(responses)
    @inbounds for row in axes(initial_power_by_sector, 1)
        for j in emitter_active
            initial_power_by_sector[row, j] = emitter[j]
        end
        sector_idx = sector_indices[row]
        for j in _sector_active_indices(responses, sector_idx)
            pa = _sector_area_value(responses, sector_idx, j)
            initial_power_by_sector[row, j] += pa
        end
    end
    return initial_power_by_sector
end

function _sector_band_initial_vector(
    responses::SectorResponsesCache,
    sector_idx::Int,
    band_u::String,
)
    n_nodes = length(responses.node_ids)
    initial_power = zeros(Float64, n_nodes)
    emitter =
        band_u == "NIR" ? _emitter_incident_power_nir(responses) : _emitter_incident_power_par(responses)
    emitter_active =
        band_u == "NIR" ? _emitter_incident_power_nir_active(responses) :
        _emitter_incident_power_par_active(responses)
    @inbounds for j in emitter_active
        initial_power[j] = emitter[j]
    end
    @inbounds for j in _sector_active_indices(responses, sector_idx)
        initial_power[j] += _sector_area_value(responses, sector_idx, j)
    end
    return initial_power
end

function _solve_dense_sector(graph, responses, sector_idx, band, options, backend)
    initial = _sector_band_initial_vector(responses, sector_idx, band)
    return _compute_scattering_band_dense(
        graph, initial, options, backend;
        band,
        default_coeff=band == "NIR" ? graph.default_coeff_nir : graph.default_coeff_par,
        coeff_by_node=band == "NIR" ? graph.coeff_nir_by_node : graph.coeff_par_by_node,
    )
end

function _cache_device_sectors!(
    cache::LightSimulationCache,
    entry::TurtleLightCacheEntry,
    backend::RasterGPUScatteringBackend,
    par_indices,
    nir_indices,
)
    get(cache.entries, entry.key, nothing) === entry || return nothing
    missing = Tuple{Int,String}[]
    for (band, indices) in (("PAR", par_indices), ("NIR", nir_indices))
        target, _, _ = _sector_band_cache_vectors!(entry, band)
        for i in indices
            target[i] === nothing && push!(missing, (i, band))
        end
    end
    isempty(missing) && return nothing

    responses = entry.responses_cache
    n_nodes = length(responses.node_ids)
    iszero(n_nodes) && return nothing
    graph = _cached_scattering_graph!(cache, entry)
    graph.node_ids == responses.prepared.geometry.node_ids || return nothing

    # Reserve host answers for both bands before considering reusable device
    # storage. The accumulation loop handles any remaining misses just once.
    vector_bytes = Base.summarysize(zeros(Float64, n_nodes))
    capacity = max(0, cache.memory_limit_bytes - entry.resident_bytes) ÷ vector_bytes
    n_keep = min(length(missing), capacity)
    iszero(n_keep) && return nothing
    resize!(missing, n_keep)
    required_bytes = n_keep * vector_bytes
    cache.mode == :partial && _evict_cache_entries!(cache, required_bytes; protect_key=entry.key)
    _cache_can_store_bytes(cache, required_bytes) || return nothing

    # One upload serves every missing direction. Keep results local until
    # the last solve succeeds, so a failed batch leaves no partial answers.
    results, snapshot = _solve_with_device_snapshot(graph) do
        map(missing) do (i, band)
            _solve_dense_sector(graph, responses, i, band, cache.options, backend)
        end
    end
    for ((i, band), (dense, it, conv)) in zip(missing, results)
        target, iterations, converged = _sector_band_cache_vectors!(entry, band)
        target[i] = dense
        iterations[i] = it
        converged[i] = conv
    end
    # Once the independent Float64 vectors are charged, an oversized device
    # upload can be rolled back without discarding the answers it produced.
    entry.resident_bytes += required_bytes
    cache.resident_bytes += required_bytes
    _commit_cached_entry_growth!(cache, entry, snapshot)
    return nothing
end

function _ensure_sector_band_caches_batch!(
    cache::LightSimulationCache,
    entry::TurtleLightCacheEntry,
    sector_indices::Vector{Int},
    band_u::String,
)
    isempty(sector_indices) && return nothing
    target, iterations, converged = _sector_band_cache_vectors!(entry, band_u)
    missing = Int[]
    for sector_idx in sector_indices
        target[sector_idx] === nothing && push!(missing, sector_idx)
    end
    isempty(missing) && return nothing

    graph = _cached_scattering_graph!(cache, entry)
    n_nodes = length(entry.responses_cache.node_ids)
    required_bytes = length(missing) * Base.summarysize(zeros(Float64, n_nodes))
    cache.mode == :partial && _evict_cache_entries!(cache, required_bytes; protect_key=entry.key)
    entry_is_resident = get(cache.entries, entry.key, nothing) === entry
    (entry_is_resident && _cache_can_store_bytes(cache, required_bytes)) || return nothing

    initial = zeros(Float64, length(missing), n_nodes)
    _fill_sector_band_initial_matrix!(initial, entry.responses_cache, missing, band_u)
    coeff_by_node = band_u == "NIR" ? graph.coeff_nir_by_node : graph.coeff_par_by_node
    default_coeff = band_u == "NIR" ? graph.default_coeff_nir : graph.default_coeff_par
    added, batch_iterations, batch_converged = _propagate_scattering_band_matrix_dense(
        initial,
        graph,
        coeff_by_node,
        cache.options,
        default_coeff,
    )

    for (row, sector_idx) in pairs(missing)
        target[sector_idx] = collect(@view added[row, :])
        iterations[sector_idx] = batch_iterations[row]
        converged[sector_idx] = batch_converged[row]
    end
    entry.resident_bytes += required_bytes
    cache.resident_bytes += required_bytes
    return nothing
end

function _ensure_sector_band_cache!(
    cache::LightSimulationCache,
    entry::TurtleLightCacheEntry,
    sector_idx::Int,
    band::String,
)
    options = cache.options
    geometry = entry.responses_cache.prepared.geometry
    band_u = uppercase(band)
    target, iterations, converged = _sector_band_cache_vectors!(entry, band_u)
    existing = target === nothing ? nothing : target[sector_idx]
    existing !== nothing && return existing, iterations[sector_idx], converged[sector_idx]

    graph = _cached_scattering_graph!(cache, entry)
    backend = _cached_scattering_backend(cache)
    if (band_u == "PAR" || band_u == "NIR") && graph.node_ids == geometry.node_ids
        result, device_snapshot = _solve_with_device_snapshot(graph) do
            _solve_dense_sector(graph, entry.responses_cache, sector_idx, band_u, options, backend)
        end
        dense, it, conv = result
        target[sector_idx] = dense
        iterations[sector_idx] = it
        converged[sector_idx] = conv
        if !_commit_cached_entry_growth!(cache, entry, device_snapshot, dense)
            target[sector_idx] = nothing
            iterations[sector_idx] = 0
            converged[sector_idx] = true
        end
        return dense, it, conv
    end

    unit_fluxes =
        if band_u == "NIR"
            _unit_directional_fluxes(entry.turtle, sector_idx; nir=1.0)
        else
            _unit_directional_fluxes(entry.turtle, sector_idx; par=1.0)
        end
    # Cached unit responses must stay linear in the external sector flux.
    # Artificial-emitter scenes use a combined step-level scattering solve.
    first = _combine_sector_responses(
        entry.responses_cache,
        unit_fluxes;
        emitter_band_par=nothing,
        emitter_band_nir=nothing,
    )
    result, device_snapshot = _solve_with_device_snapshot(graph) do
        compute_scattering_band(
            graph,
            first,
            options;
            backend=backend,
            band=band_u,
        )
    end
    _commit_cached_entry_growth!(cache, entry, device_snapshot)
    dense = _dense_vector_from_node_values(result.added_power_per_node, geometry)
    # Custom wavebands are intentionally transient: their unbounded key space
    # cannot be retained while enforcing a hard cache-memory cap.
    return dense, result.iterations, result.converged
end

function _assemble_cached_scattering(
    cache::LightSimulationCache,
    entry::TurtleLightCacheEntry,
    fluxes::DirectionalFluxes,
    nir_scattering::Bool,
)
    options = cache.options
    options.scattering || return nothing

    # The iterative stopping rule is relative to the combined initial field.
    # With emitters, summing independently truncated sky-sector and emitter
    # solves can therefore differ from an uncached combined solve. Reuse the
    # cached geometry/topology, but solve scattering once on the complete
    # first-order field to preserve cache-on/cache-off parity.
    if entry.responses_cache.emitter_transfer !== nothing
        first = _combine_sector_responses(entry.responses_cache, fluxes)
        graph = _cached_scattering_graph!(cache, entry)
        result, device_snapshot = _solve_with_device_snapshot(graph) do
            _compute_scattering_with_flags(
                cache.scene,
                cache.models,
                entry.turtle,
                first,
                options;
                mode=cache.scattering_mode,
                backend=_cached_scattering_backend(cache),
                nir_scattering=nir_scattering,
                scattering_graph=graph,
            )
        end
        _commit_cached_entry_growth!(cache, entry, device_snapshot)
        return result
    end

    node_ids = entry.responses_cache.node_ids
    added_par = zeros(Float64, length(node_ids))
    added_nir = zeros(Float64, length(node_ids))
    iterations = 0
    converged = true
    par_sector_indices = Int[]
    nir_sector_indices = Int[]
    for i in eachindex(entry.turtle.sectors)
        pf = fluxes.par[i]
        pf != 0.0 && push!(par_sector_indices, i)
        if nir_scattering && fluxes.nir[i] != 0.0
            push!(nir_sector_indices, i)
        end
    end
    backend = _cached_scattering_backend(cache)
    if backend isa RasterGPUScatteringBackend
        _cache_device_sectors!(cache, entry, backend, par_sector_indices, nir_sector_indices)
    elseif backend isa RaycastScatteringBackend
        _ensure_sector_band_caches_batch!(cache, entry, par_sector_indices, "PAR")
        nir_scattering && _ensure_sector_band_caches_batch!(cache, entry, nir_sector_indices, "NIR")
    end
    for i in eachindex(entry.turtle.sectors)
        pf = fluxes.par[i]
        if pf != 0.0
            dense, it, conv = _ensure_sector_band_cache!(cache, entry, i, "PAR")
            _accumulate_scaled!(added_par, dense, pf)
            iterations = max(iterations, it)
            converged &= conv
        end
        if nir_scattering
            nf = fluxes.nir[i]
            if nf != 0.0
                dense, it, conv = _ensure_sector_band_cache!(cache, entry, i, "NIR")
                _accumulate_scaled!(added_nir, dense, nf)
                iterations = max(iterations, it)
                converged &= conv
            end
        end
    end
    return _scattering_result_from_dense(node_ids, added_par, added_nir, iterations, converged)
end

function _compute_extra_band_light_cached(
    cache::LightSimulationCache,
    entry::TurtleLightCacheEntry,
    meteo_row,
    sky::SkyState,
    turtle::TurtleGrid,
    resolved_step::ResolvedMeteoStep,
    reference::DirectionalFluxes,
    diffuse_sky,
)
    extras_irr = _extra_band_irradiance(resolved_step, meteo_row, cache.options)
    _include_emitter_extra_bands!(
        extras_irr,
        entry.responses_cache.prepared.emitter_power_per_band_per_node,
    )
    extra_0_q = Dict{String,Dict{Int,Float64}}()
    extra_q = Dict{String,Dict{Int,Float64}}()
    extra_emitter_escaped_power = Dict{String,Dict{Int,Float64}}()
    isempty(extras_irr) &&
        return extra_0_q, extra_q, extras_irr, extra_emitter_escaped_power

    node_ids = entry.responses_cache.node_ids
    ids = [s.id for s in turtle.sectors]
    n = length(ids)
    for (band, total_irr) in extras_irr
        flux_band = _single_band_flux(
            total_irr,
            meteo_row,
            sky,
            turtle,
            cache.options;
            resolved_step, reference, diffuse_sky,
        )
        first_band = _combine_sector_responses(
            entry.responses_cache,
            DirectionalFluxes(ids, flux_band, zeros(Float64, n));
            emitter_band_par=band,
            emitter_band_nir=nothing,
        )
        order0 = Dict{Int,Float64}(nid => v for (nid, v) in first_band.incident_power.par)
        added =
            if cache.options.scattering
                emitter_power = get(
                    entry.responses_cache.prepared.emitter_power_per_band_per_node,
                    uppercase(band),
                    Dict{Int,Float64}(),
                )
                if any(!iszero, values(emitter_power))
                    graph = _cached_scattering_graph!(cache, entry)
                    band_result, device_snapshot = _solve_with_device_snapshot(graph) do
                        compute_scattering_band(
                            graph,
                            first_band,
                            cache.options;
                            mode=cache.scattering_mode,
                            backend=_cached_scattering_backend(cache),
                            band=band,
                        )
                    end
                    _commit_cached_entry_growth!(cache, entry, device_snapshot)
                    band_result.added_power_per_node
                else
                    dense = zeros(Float64, length(node_ids))
                    iterations = 0
                    converged = true
                    for i in eachindex(flux_band)
                        f = flux_band[i]
                        f == 0.0 && continue
                        unit_dense, it, conv = _ensure_sector_band_cache!(cache, entry, i, band)
                        _accumulate_scaled!(dense, unit_dense, f)
                        iterations = max(iterations, it)
                        converged &= conv
                    end
                    _float_dict_from_dense(node_ids, dense)
                end
            else
                Dict{Int,Float64}()
            end
        total = Dict{Int,Float64}()
        for nid in union(keys(order0), keys(added))
            total[nid] = get(order0, nid, 0.0) + get(added, nid, 0.0)
        end
        extra_0_q[band] = order0
        extra_q[band] = total
        extra_emitter_escaped_power[band] =
            Dict{Int,Float64}(first_band.emitter_escaped_power.par)
    end
    return extra_0_q, extra_q, extras_irr, extra_emitter_escaped_power
end

# Keep backend-dependent device-array types out of the step orchestrator's
# inference graph. The numerical kernels still specialize on their backend.
struct _LightStepInterception
    first::FirstOrderResult
    prepared::Union{Nothing,PreparedInterceptionData}
    responses_cache::Union{Nothing,SectorResponsesCache}
    scattering_topology::Union{Nothing,ScatteringTopologyCache}
    rastergpu_data::Any
    sky_sum::Union{Nothing,Vector{Float64}}
end

@noinline function _uncached_step_interception(
    cache::LightSimulationCache,
    ib::InterceptionBackend,
    turtle::TurtleGrid,
    fluxes::DirectionalFluxes,
    extra_irr::Dict{String,Float64},
    directional=nothing,
)
    scene, models, options = cache.scene, cache.models, cache.options
    prepared = cache.prepared
    responses_cache = nothing
    scattering_topology = nothing
    rastergpu_data = nothing
    sky_sum = nothing
    if ib isa RasterCPUBackend && options.scattering && isempty(extra_irr)
        prepared === nothing && (prepared = _prepare_interception_data(scene, models, options; include_budget_maps=true))
        sky_sum = options.include_sky_fraction ? zeros(Float64, length(prepared.geometry.node_ids)) : nothing
        first, scattering_topology =
            _stream_first_order_with_scattering_topology(prepared, scene, models, turtle, fluxes, options, directional; sky_sum)
    elseif ib isa RasterCPUBackend && (options.scattering || !isempty(extra_irr))
        prepared === nothing && (prepared = _prepare_interception_data(scene, models, options; include_budget_maps=true))
        responses_cache = _build_sector_responses(prepared, scene, models, turtle, options)
        first = _combine_sector_responses(responses_cache, fluxes)
    elseif ib isa RasterGPUBackend
        prepared === nothing && (prepared = _prepare_interception_data(
            scene,
            models,
            options;
            include_budget_maps=true,
        ))
        needs_edges = _rastergpu_needs_edges(options, cache.scattering_backend)
        rastergpu_data = cache.rastergpu_data === nothing ?
                         _rastergpu_scene_data(prepared, ib.config; needs_edges) :
                         cache.rastergpu_data
        # Additional shortwave bands share visibility and transfer links.
        # Keep reduced responses only for this step, even with no radiation
        # cache. An emitter can supply a band absent from the meteo record.
        if !isempty(prepared.emitter_nodes)
            _include_emitter_extra_bands!(extra_irr, prepared.emitter_power_per_band_per_node)
        end
        if !isempty(extra_irr)
            responses_cache = _rastergpu_sector_responses(rastergpu_data, cache, turtle, false)
            first = _combine_sector_responses(responses_cache, fluxes)
            return _LightStepInterception(first, prepared, responses_cache, nothing, rastergpu_data, nothing)
        end
        counts = needs_edges ? _RasterGPUScatteringCounts(rastergpu_data) : nothing
        sky_sum = options.include_sky_fraction ? zeros(Float64, length(prepared.geometry.node_ids)) : nothing
        first = _compute_first_order_rastergpu(rastergpu_data, turtle, fluxes, options;
            directional, scattering_counts=counts, sky_sum)
        if counts !== nothing
            scattering_topology = _build_scattering_topology_cache(
                scene, models, prepared, _edge_counts_from_packed(counts.edges),
                counts.weighted_hits, Dict{Int,Float64}(),
            )
        end
    elseif ib isa RasterCPUBackend
        # The simulation already prepared the CPU scene. Reuse it for both
        # variants so requesting directions changes only the accumulation.
        sky_sum = options.include_sky_fraction ? zeros(Float64, length(prepared.geometry.node_ids)) : nothing
        first = _compute_first_order(prepared, turtle, fluxes, options; directional, sky_sum)
    else
        first = compute_first_order(scene, models, turtle, fluxes, options; backend=ib)
    end
    return _LightStepInterception(
        first, prepared, responses_cache, scattering_topology, rastergpu_data, sky_sum,
    )
end

# Assemble outputs behind a separate compilation boundary so backend selection
# does not specialize the budget and metadata code on every device-array type.
@noinline function _finish_light_step(
    cache::LightSimulationCache,
    sky::SkyState,
    turtle::TurtleGrid,
    fluxes::DirectionalFluxes,
    first::FirstOrderResult,
    scat::Union{Nothing,ScatteringResult},
    prepared::Union{Nothing,PreparedInterceptionData},
    responses_cache::Union{Nothing,SectorResponsesCache},
    extra_0_q::Dict{String,Dict{Int,Float64}},
    extra_q::Dict{String,Dict{Int,Float64}},
    extra_irr::Dict{String,Float64},
    extra_emitter_escaped_power::Dict{String,Dict{Int,Float64}},
    step_duration_seconds::Real,
    directional=nothing,
    sky_sum=nothing,
)
    scene, models, options = cache.scene, cache.models, cache.options
    budget = integrate_light(
        scene,
        models,
        first,
        scat,
        options;
        step_duration_seconds=step_duration_seconds,
        extra_initial_energy_per_band=extra_0_q,
        extra_energy_per_band=extra_q,
        extra_emitter_escaped_power_per_band=extra_emitter_escaped_power,
        component_area_per_node=prepared === nothing ? nothing : prepared.component_area_per_node,
        absorption_par_per_node=prepared === nothing ? nothing : prepared.absorption_par_per_node,
        absorption_nir_per_node=prepared === nothing ? nothing : prepared.absorption_nir_per_node,
    )
    sky_fraction = if sky_sum !== nothing
        _sky_fraction_by_node(scene, prepared.geometry.node_ids, sky_sum)
    elseif options.include_sky_fraction
        _compute_sky_fraction(scene, models, turtle, options; prepared, responses_cache)
    end
    vectors, powers = _finish_directions(directional, responses_cache, turtle, fluxes)
    return LightStepResult(
        sky,
        turtle,
        fluxes,
        _materialize_first_order_result(first),
        scat,
        budget,
        extra_irr,
        sky_fraction,
        cache.render_geometry,
        cache.node_metadata,
        cache.component_metadata,
        vectors,
        powers,
    )
end

function _run_light_step_cached(
    cache::LightSimulationCache,
    meteo_row;
    diffuse_sky=nothing,
    light_vector_nodes=nothing,
    use_full_response::Bool=(cache.mode != :topology_fallback),
    check_boundaries::Bool=cache.options.check_meteo_boundaries,
    resolved_step::Union{Nothing,ResolvedMeteoStep}=nothing,
)
    scene = cache.scene
    models = cache.models
    options = cache.options
    ib = cache.resolved_interception_backend
    directional = _directional_par(cache, light_vector_nodes)
    nir_interception = _nir_interception_enabled_local(options)
    nir_scattering = _nir_scattering_enabled_local(options) && nir_interception
    resolved =
        resolved_step === nothing ?
        _resolved_meteo_step_or_error(
            meteo_row,
            options;
            check_boundaries=check_boundaries,
        ) : resolved_step
    sky = compute_sky(
        meteo_row,
        options;
        check_boundaries=check_boundaries,
        resolved_step=resolved,
    )
    nir_interception || (sky = _disable_nir_sky_local(sky))
    turtle = build_turtle(options, sky)
    fluxes = compute_directional_fluxes(
        meteo_row,
        sky,
        turtle,
        options;
        diffuse_sky,
        check_boundaries=check_boundaries,
        resolved_step=resolved,
    )

    prepared = cache.prepared
    responses_cache = nothing
    scattering_topology = nothing
    rastergpu_data = nothing
    sky_sum = nothing
    extra_irr = _extra_band_irradiance(resolved, meteo_row, options)
    first = nothing
    scat = nothing
    if use_full_response && cache.mode != :topology_fallback
        entry = _get_turtle_cache_entry!(cache, turtle)
        responses_cache = entry.responses_cache
        first = _combine_sector_responses(responses_cache, fluxes)
        scat = _assemble_cached_scattering(cache, entry, fluxes, nir_scattering)
        extra_0_q, extra_q, extra_irr, extra_emitter_escaped_power =
            Base.inferencebarrier(_compute_extra_band_light_cached)(
                cache,
                entry,
                meteo_row,
                sky,
                turtle,
                resolved,
                fluxes,
                diffuse_sky,
            )::_ExtraBandLightResult
    else
        # Infer this orchestration with a fixed host result, then specialize the
        # backend work at runtime. Keep expensive abstract device-array subtype
        # comparisons out of the orchestrator on Julia 1.12 with CUDA loaded.
        interception = Base.inferencebarrier(_uncached_step_interception)(
            cache, ib, turtle, fluxes, extra_irr, directional,
        )::_LightStepInterception
        first = interception.first
        prepared = interception.prepared
        responses_cache = interception.responses_cache
        scattering_topology = interception.scattering_topology
        rastergpu_data = interception.rastergpu_data
        sky_sum = interception.sky_sum
        scat = Base.inferencebarrier(_compute_scattering_with_flags)(
            scene,
            models,
            turtle,
            first,
            options;
            mode=cache.scattering_mode,
            backend=_step_scattering_backend(ib, cache.scattering_backend),
            nir_scattering=nir_scattering,
            responses_cache=responses_cache,
            scattering_topology=scattering_topology,
            rastergpu_data=rastergpu_data,
        )::Union{Nothing,ScatteringResult}
        extra_0_q, extra_q, extra_irr, extra_emitter_escaped_power =
            Base.inferencebarrier(_compute_extra_band_light)(
                scene,
                models,
                meteo_row,
                sky,
                turtle,
                options;
                interception_backend=ib,
                scattering_mode=cache.scattering_mode,
                scattering_backend=_step_scattering_backend(ib, cache.scattering_backend),
                responses_cache=responses_cache,
                prepared=prepared,
                resolved_step=resolved,
                reference=fluxes,
                diffuse_sky,
            )::_ExtraBandLightResult
    end
    nir_interception || (first = _disable_nir_first_order_local(first))
    return _finish_light_step(
        cache, sky, turtle, fluxes, first, scat, prepared, responses_cache,
        extra_0_q, extra_q, extra_irr, extra_emitter_escaped_power,
        resolved.duration_seconds,
        directional,
        sky_sum,
    )
end

function _run_light_sky_cached(
    cache::LightSimulationCache,
    sky::SkyState;
    step_duration_seconds::Real,
    diffuse_sky=nothing,
    light_vector_nodes=nothing,
    use_full_response::Bool=(cache.mode != :topology_fallback),
)
    options = cache.options
    _nir_interception_enabled_local(options) || (sky = _disable_nir_sky_local(sky))
    turtle = build_turtle(options, sky)
    fluxes = compute_directional_fluxes(sky, turtle, options; diffuse_sky)
    return _run_light_turtle_cached(
        cache,
        sky,
        turtle,
        fluxes;
        step_duration_seconds,
        light_vector_nodes,
        use_full_response,
    )
end

# One light step from a turtle and its directional fluxes, shared by
# native SkyState inputs and skies supplied by package extensions.
# Without a meteo row, `sky` only labels the result: the extra-band pass gives
# every extra band zero irradiance and so never reads it.
function _run_light_turtle_cached(
    cache::LightSimulationCache,
    sky::SkyState,
    turtle::TurtleGrid,
    fluxes::DirectionalFluxes;
    step_duration_seconds::Real,
    light_vector_nodes=nothing,
    use_full_response::Bool=(cache.mode != :topology_fallback),
)
    scene = cache.scene
    models = cache.models
    options = cache.options
    ib = cache.resolved_interception_backend
    directional = _directional_par(cache, light_vector_nodes)
    nir_interception = _nir_interception_enabled_local(options)
    nir_scattering = _nir_scattering_enabled_local(options) && nir_interception

    prepared = cache.prepared
    responses_cache = nothing
    scattering_topology = nothing
    rastergpu_data = nothing
    sky_sum = nothing
    first = nothing
    scat = nothing
    extra_irr = Dict{String,Float64}()
    extra_0_q = Dict{String,Dict{Int,Float64}}()
    extra_q = Dict{String,Dict{Int,Float64}}()
    if use_full_response && cache.mode != :topology_fallback
        entry = _get_turtle_cache_entry!(cache, turtle)
        responses_cache = entry.responses_cache
        first = _combine_sector_responses(responses_cache, fluxes)
        scat = _assemble_cached_scattering(cache, entry, fluxes, nir_scattering)
    else
        interception = Base.inferencebarrier(_uncached_step_interception)(
            cache, ib, turtle, fluxes, extra_irr, directional,
        )::_LightStepInterception
        first = interception.first
        prepared = interception.prepared
        responses_cache = interception.responses_cache
        scattering_topology = interception.scattering_topology
        rastergpu_data = interception.rastergpu_data
        sky_sum = interception.sky_sum
        scat = Base.inferencebarrier(_compute_scattering_with_flags)(
            scene,
            models,
            turtle,
            first,
            options;
            mode=cache.scattering_mode,
            backend=_step_scattering_backend(ib, cache.scattering_backend),
            nir_scattering=nir_scattering,
            responses_cache=responses_cache,
            scattering_topology=scattering_topology,
            rastergpu_data=rastergpu_data,
        )::Union{Nothing,ScatteringResult}
    end
    extra_0_q, extra_q, extra_irr, extra_emitter_escaped_power =
        Base.inferencebarrier(_compute_extra_band_light)(
            scene,
            models,
            nothing,
            sky,
            turtle,
            options;
            interception_backend=ib,
            scattering_mode=cache.scattering_mode,
            scattering_backend=_step_scattering_backend(ib, cache.scattering_backend),
            responses_cache=responses_cache,
            prepared=prepared,
        )::_ExtraBandLightResult
    nir_interception || (first = _disable_nir_first_order_local(first))
    return _finish_light_step(
        cache, sky, turtle, fluxes, first, scat, prepared, responses_cache,
        extra_0_q, extra_q, extra_irr, extra_emitter_escaped_power,
        Float64(step_duration_seconds),
        directional,
        sky_sum,
    )
end

function _use_full_response_for_sim(sim::LightSimulation, cache::LightSimulationCache)
    sim.options.cache_radiation && cache.mode != :topology_fallback
end

function _is_meteo_series_input(x)
    x isa PlantMeteo.TimeStepTable && return true
    if x isa AbstractVector
        (isempty(x) && eltype(x) <: NamedTuple) && return true
        (!isempty(x) && all(row -> row isa NamedTuple, x)) && return true
        Tables.istable(typeof(x)) && return true
        return false
    end
    if x isa NamedTuple
        return !isempty(x) && all(column -> column isa AbstractVector, values(x))
    end
    Tables.istable(typeof(x)) && return true
    return false
end

function _run_light_series_resolved(
    cache::LightSimulationCache,
    rows_eff::PlantMeteo.TimeStepTable,
    resolved_steps::Vector{ResolvedMeteoStep};
    diffuse_sky=nothing,
    light_vector_nodes=nothing,
    use_full_response::Bool=(cache.mode != :topology_fallback),
    check_boundaries::Bool=cache.options.check_meteo_boundaries,
)
    length(rows_eff) == length(resolved_steps) ||
        error("Internal meteo/resolved-step length mismatch.")
    out = Vector{LightStepResult}(undef, length(rows_eff))
    io = stderr
    started_ns = time_ns()
    last_report_ns = Ref(started_ns)
    if !isempty(rows_eff)
        _report_series_progress!(
            io,
            cache,
            0,
            length(rows_eff),
            started_ns,
            last_report_ns;
            force=true,
        )
    end
    for (i, row) in enumerate(rows_eff)
        out[i] = _run_light_step_cached(
            cache,
            row;
            diffuse_sky,
            light_vector_nodes,
            use_full_response=use_full_response,
            check_boundaries=check_boundaries,
            resolved_step=resolved_steps[i],
        )
        _report_series_progress!(
            io,
            cache,
            i,
            length(rows_eff),
            started_ns,
            last_report_ns;
            force=(i == length(rows_eff)),
        )
    end
    return out
end

function _run_light_series_sim(
    sim::LightSimulation,
    meteo;
    light_vector_nodes=nothing,
    check_boundaries::Bool=sim.options.check_meteo_boundaries,
)
    meteo_local = meteo isa PlantMeteo.TimeStepTable ? meteo : _as_plantmeteo_table(meteo)
    rows_eff, resolved_steps = _prepare_meteo_for_series(
        meteo_local,
        sim.options;
        check_boundaries=check_boundaries,
        return_resolved=true,
    )
    cache = _ensure_light_cache!(sim)
    return _run_light_series_resolved(
        cache,
        rows_eff,
        resolved_steps;
        diffuse_sky=sim.diffuse_sky,
        light_vector_nodes,
        use_full_response=_use_full_response_for_sim(sim, cache),
        check_boundaries=check_boundaries,
    )
end

"""
    run_light(sim, meteo_or_row; light_vector_nodes=nothing, check_boundaries=sim.options.check_meteo_boundaries)

Run one light step for a meteo row, or a full series for a meteo table.

Arguments:

- `sim`: [`LightSimulation`](@ref) containing the scene, models, options, and
  lazy cache.
- `meteo_or_row`: either a single meteo row for one step, or a
  `PlantMeteo.TimeStepTable`/Tables.jl-compatible table for a series.

Keywords:

- `check_boundaries`: check physical ranges for used meteo values. Derivability
  and conflicting-input checks are always performed.
- `light_vector_nodes` selects receivers for the PAR-weighted mean direction
  towards the visible sky and sun on either raster backend. Use a tuple of
  organ types such as `(:Bud,)`, a collection of geometry node IDs or `:all`.
  By default the solver skips this calculation. All organs still contribute
  to the light balance. See [`LightStepResult`](@ref) for the returned maps.
"""
function run_light(
    sim::LightSimulation,
    meteo_or_row;
    light_vector_nodes=nothing,
    check_boundaries::Bool=sim.options.check_meteo_boundaries,
)
    if _is_meteo_series_input(meteo_or_row)
        return _run_light_series_sim(
            sim,
            meteo_or_row;
            light_vector_nodes,
            check_boundaries=check_boundaries,
        )
    end
    resolved = _resolved_meteo_step_or_error(
        meteo_or_row,
        sim.options;
        check_boundaries=check_boundaries,
    )
    cache = _ensure_light_cache!(sim)
    return _run_light_step_cached(
        cache,
        meteo_or_row;
        diffuse_sky=sim.diffuse_sky,
        light_vector_nodes,
        use_full_response=_use_full_response_for_sim(sim, cache),
        check_boundaries=check_boundaries,
        resolved_step=resolved,
    )
end

"""
    run_light(sim, sky::SkyState; step_duration_seconds, light_vector_nodes=nothing)

Run one light step from an already computed sky state. The step duration is
required because there is no meteo row from which to infer it.

Arguments:

- `sim`: [`LightSimulation`](@ref) containing the scene, models, options, and
  lazy cache.
- `sky`: precomputed [`SkyState`](@ref) used for one light step.

Keywords:

- `step_duration_seconds`: duration of the step in seconds. This is required
  for energy integration.
- `light_vector_nodes` uses the same receiver selection as the meteo method.
"""
function run_light(sim::LightSimulation, sky::SkyState; step_duration_seconds=nothing, light_vector_nodes=nothing)
    if step_duration_seconds === nothing
        error("run_light(sim, sky::SkyState) requires `step_duration_seconds`, for example `run_light(sim, sky; step_duration_seconds=1800.0)`.")
    end
    cache = _ensure_light_cache!(sim)
    return _run_light_sky_cached(
        cache,
        sky;
        diffuse_sky=sim.diffuse_sky,
        light_vector_nodes,
        step_duration_seconds=step_duration_seconds,
        use_full_response=_use_full_response_for_sim(sim, cache),
    )
end

# The sector layout and cache ownership rules stay private to ArchimedLight.
function _run_light_prescribed(
    sim::LightSimulation,
    turtle::TurtleGrid,
    fluxes::DirectionalFluxes;
    step_duration_seconds=nothing,
    light_vector_nodes=nothing,
)
    step_duration_seconds === nothing && throw(ArgumentError(
        "A discretized sky requires `step_duration_seconds`, for example " *
        "`run_light(sim, sky; step_duration_seconds=1800.0)`.",
    ))
    duration = _duration_seconds_strict(
        step_duration_seconds;
        field_name="step_duration_seconds",
    )
    cache = _ensure_light_cache!(sim)
    turtle, fluxes = _checked_turtle_and_fluxes(turtle, fluxes, cache.options)
    return _run_light_turtle_cached(
        cache,
        _sky_state_summary(turtle, fluxes, cache.options),
        turtle,
        fluxes;
        step_duration_seconds=duration,
        light_vector_nodes,
        use_full_response=_use_full_response_for_sim(sim, cache),
    )
end

# Validate a turtle and its fluxes supplied by an extension, and return copies laid out
# as `build_turtle` and `compute_directional_fluxes` lay out their own.
#
# The radiation cache relies on this layout without checking it: it matches
# fluxes to sector responses by position, keeps the sun's response in a slot
# after the fixed sectors (reserved only when `all_in_turtle` is false), and
# reuses the fixed geometry. Copy directions to immutable vectors so that the
# result and the private cache can safely share individual sectors.
function _checked_turtle_and_fluxes(
    turtle::TurtleGrid,
    fluxes::DirectionalFluxes,
    options::LightOptions,
)
    sectors = turtle.sectors
    n = length(sectors)
    n > 0 || throw(ArgumentError("The turtle has no sectors."))
    (length(fluxes.sector_ids) == n && length(fluxes.par) == n && length(fluxes.nir) == n) ||
        throw(ArgumentError(
            "The fluxes have $(length(fluxes.sector_ids)) sector ids, " *
            "$(length(fluxes.par)) PAR values and $(length(fluxes.nir)) NIR values, " *
            "but the turtle has $n sectors.",
        ))
    checked = Vector{TurtleSector}(undef, n)
    n_sky = 0
    sky_weight = 0.0
    for (i, sector) in enumerate(sectors)
        sector.id == i || throw(ArgumentError(
            "Turtle sector $i has id $(sector.id): sector ids must be 1, 2, ..., n in order.",
        ))
        fluxes.sector_ids[i] == i || throw(ArgumentError(
            "`fluxes.sector_ids[$i]` is $(fluxes.sector_ids[i]), but the turtle sector " *
            "at that position has id $i.",
        ))
        if sector.source == :sky
            n_sky += 1
            sky_weight += sector.weight
        elseif sector.source == :sun
            i == n || throw(ArgumentError(
                "The sun sector must be the last turtle sector; found it at position $i of $n.",
            ))
            options.all_in_turtle && throw(ArgumentError(
                "The turtle has a sun sector, but the options set `all_in_turtle=true`. " *
                "Either set `all_in_turtle=false`, or put the direct beam into the fluxes " *
                "of the sky sectors and drop the sun sector.",
            ))
        else
            throw(ArgumentError(
                "Turtle sector $i has source $(repr(sector.source)); expected :sky or :sun.",
            ))
        end
        (length(sector.direction) == 3 && all(c -> c isa Real, sector.direction)) ||
            throw(ArgumentError(
                "Turtle sector $i has direction $(repr(sector.direction)); expected three " *
                "real components.",
            ))
        direction = StaticArrays.SVector{3,Float64}(sector.direction)
        (all(isfinite, direction) && abs(norm(direction) - 1.0) <= 1e-6 && direction[3] > 0.0) ||
            throw(ArgumentError(
                "Turtle sector $i has direction $(Tuple(direction)); directions must be " *
                "ground-to-sky unit vectors with a positive vertical component.",
            ))
        (isfinite(sector.weight) && sector.weight >= 0.0) || throw(ArgumentError(
            "Turtle sector $i has weight $(sector.weight); weights must be finite and " *
            "non-negative.",
        ))
        (isfinite(fluxes.par[i]) && fluxes.par[i] >= 0.0 &&
         isfinite(fluxes.nir[i]) && fluxes.nir[i] >= 0.0) || throw(ArgumentError(
            "Sector $i has fluxes PAR = $(fluxes.par[i]) and NIR = $(fluxes.nir[i]); " *
            "fluxes must be finite and non-negative.",
        ))
        checked[i] = TurtleSector(i, direction, sector.weight, sector.source)
    end
    n_sky > 0 || throw(ArgumentError(
        "The turtle has no sky sectors. Scattering and the radiation cache use the sky " *
        "sectors as fixed directions, so at least one is needed, even if its flux is zero.",
    ))
    abs(sky_weight - 1.0) <= 1e-6 || throw(ArgumentError(
        "The weights of the sky sectors add up to $sky_weight. They are shares of the " *
        "hemisphere's solid angle and must add up to 1.",
    ))
    nir = _nir_interception_enabled_local(options) ? copy(fluxes.nir) : zeros(Float64, n)
    return TurtleGrid(checked), DirectionalFluxes(collect(1:n), copy(fluxes.par), nir)
end

function _sky_series_durations(skies::AbstractVector{<:SkyState}, step_duration_seconds)
    if step_duration_seconds === nothing
        error(
            "run_light(sim, skies::AbstractVector{<:SkyState}) requires `step_duration_seconds`; " *
            "pass one duration for every state or a vector with length $(length(skies)).",
        )
    elseif step_duration_seconds isa Real
        duration = _duration_seconds_strict(
            step_duration_seconds;
            field_name="step_duration_seconds",
        )
        return fill(duration, length(skies))
    elseif step_duration_seconds isa AbstractVector
        length(step_duration_seconds) == length(skies) || throw(
            ArgumentError(
                "`step_duration_seconds` has length $(length(step_duration_seconds)), " *
                "but the SkyState vector has length $(length(skies)).",
            ),
        )
        durations = Vector{Float64}(undef, length(step_duration_seconds))
        for (i, duration) in enumerate(step_duration_seconds)
            duration isa Real || throw(
                ArgumentError(
                    "`step_duration_seconds[$i]` must be a real number of seconds, " *
                    "got $(typeof(duration)).",
                ),
            )
            durations[i] = _duration_seconds_strict(
                duration;
                field_name="step_duration_seconds[$i]",
            )
        end
        return durations
    end
    throw(
        ArgumentError(
            "`step_duration_seconds` must be a real number or a vector of real numbers, " *
            "got $(typeof(step_duration_seconds)).",
        ),
    )
end

"""
    run_light(sim, skies::AbstractVector{<:SkyState}; step_duration_seconds, light_vector_nodes=nothing)

Run a series of already computed sky states. The step duration is required
because sky states do not contain timing metadata.

`step_duration_seconds` may be either one positive duration shared by every
state or a vector of positive durations with the same length as `skies`. The
results are returned as a `Vector{LightStepResult}` in input order, while the
simulation's prepared scene and radiation cache are reused across the series.

# Examples

```julia
series = run_light(sim, skies; step_duration_seconds=1800.0)
series = run_light(sim, skies; step_duration_seconds=[900.0, 1800.0, 900.0])
```
"""
function run_light(
    sim::LightSimulation,
    skies::AbstractVector{<:SkyState};
    step_duration_seconds=nothing,
    light_vector_nodes=nothing,
)
    durations = _sky_series_durations(skies, step_duration_seconds)
    cache = _ensure_light_cache!(sim)
    use_full_response = _use_full_response_for_sim(sim, cache)
    out = Vector{LightStepResult}(undef, length(skies))
    io = stderr
    started_ns = time_ns()
    last_report_ns = Ref(started_ns)
    if !isempty(skies)
        _report_series_progress!(
            io,
            cache,
            0,
            length(skies),
            started_ns,
            last_report_ns;
            force=true,
        )
    end
    for (i, (sky, duration)) in enumerate(zip(skies, durations))
        out[i] = _run_light_sky_cached(
            cache,
            sky;
            diffuse_sky=sim.diffuse_sky,
            light_vector_nodes,
            step_duration_seconds=duration,
            use_full_response=use_full_response,
        )
        _report_series_progress!(
            io,
            cache,
            i,
            length(skies),
            started_ns,
            last_report_ns;
            force=(i == length(skies)),
        )
    end
    return out
end

"""
    run_light_step(scene, models, meteo_row, options; interception_backend=:raster_cpu, scattering_mode=:raycast, scattering_backend=nothing)::LightStepResult

Run a complete light computation for one meteo row:
`compute_sky -> build_turtle -> compute_directional_fluxes -> compute_first_order -> compute_scattering -> integrate_light`.
Set `LightOptions(include_sky_fraction=true)` to store the per-node sky-view
fraction needed by downstream MTG attachment or coupled energy-balance models.
When using `read_config`, this option is enabled by requesting `sky_fraction`
in `component_variables` or `opf_variables`.
"""
function run_light_step(
    scene::PlantGeom.SceneGeometry,
    models::LightModels,
    meteo_row,
    options::LightOptions;
    interception_backend=:raster_cpu,
    scattering_mode::Symbol=:raycast,
    scattering_backend::Union{Nothing,ScatteringBackend}=nothing,
    light_vector_nodes=nothing,
    check_boundaries::Bool=options.check_meteo_boundaries,
)
    resolved = _resolved_meteo_step_or_error(
        meteo_row,
        options;
        check_boundaries=check_boundaries,
    )
    cache = prepare_light_cache(
        scene,
        models,
        options;
        interception_backend=interception_backend,
        scattering_mode=scattering_mode,
        scattering_backend=scattering_backend,
        memory_limit_bytes=0,
    )
    return _run_light_step_cached(
        cache,
        meteo_row;
        light_vector_nodes,
        use_full_response=false,
        check_boundaries=check_boundaries,
        resolved_step=resolved,
    )
end

function run_light_step(
    cache::LightSimulationCache,
    meteo_row;
    light_vector_nodes=nothing,
    check_boundaries::Bool=cache.options.check_meteo_boundaries,
)
    resolved = _resolved_meteo_step_or_error(
        meteo_row,
        cache.options;
        check_boundaries=check_boundaries,
    )
    return _run_light_step_cached(
        cache,
        meteo_row;
        light_vector_nodes,
        check_boundaries=check_boundaries,
        resolved_step=resolved,
    )
end

"""
    run_light_series(scene, models, meteo, options; interception_backend=:raster_cpu, scattering_mode=:raycast, scattering_backend=nothing)::Vector{LightStepResult}

Run the complete light pipeline for all rows in a `PlantMeteo.TimeStepTable`, with optional directional
response reuse when `LightOptions(cache_radiation=true)` is enabled.
Set `LightOptions(include_sky_fraction=true)` to store `sky_fraction` in each step.
When using `read_config`, this option is enabled by requesting `sky_fraction`
in `component_variables` or `opf_variables`.
"""
function run_light_series(
    scene::PlantGeom.SceneGeometry,
    models::LightModels,
    meteo::PlantMeteo.TimeStepTable,
    options::LightOptions;
    interception_backend=:raster_cpu,
    scattering_mode::Symbol=:raycast,
    scattering_backend::Union{Nothing,ScatteringBackend}=nothing,
    light_vector_nodes=nothing,
    check_boundaries::Bool=options.check_meteo_boundaries,
)
    rows_eff, resolved_steps = _prepare_meteo_for_series(
        meteo,
        options;
        check_boundaries=check_boundaries,
        return_resolved=true,
    )
    if _can_use_series_radiation_cache(_resolve_interception_backend(interception_backend, scene, options)) && options.cache_radiation
        cache = prepare_light_cache(
            scene,
            models,
            options;
            interception_backend=interception_backend,
            scattering_mode=scattering_mode,
            scattering_backend=scattering_backend,
        )
        return _run_light_series_resolved(
            cache,
            rows_eff,
            resolved_steps;
            light_vector_nodes,
            check_boundaries=check_boundaries,
        )
    end

    cache = prepare_light_cache(
        scene,
        models,
        options;
        interception_backend=interception_backend,
        scattering_mode=scattering_mode,
        scattering_backend=scattering_backend,
        memory_limit_bytes=0,
    )
    return _run_light_series_resolved(
        cache,
        rows_eff,
        resolved_steps;
        light_vector_nodes,
        check_boundaries=check_boundaries,
    )
end

function run_light_series(
    cache::LightSimulationCache,
    meteo::PlantMeteo.TimeStepTable;
    light_vector_nodes=nothing,
    check_boundaries::Bool=cache.options.check_meteo_boundaries,
)
    rows_eff, resolved_steps = _prepare_meteo_for_series(
        meteo,
        cache.options;
        check_boundaries=check_boundaries,
        return_resolved=true,
    )
    return _run_light_series_resolved(
        cache,
        rows_eff,
        resolved_steps;
        light_vector_nodes,
        check_boundaries=check_boundaries,
    )
end

function run_light_series(
    cache::LightSimulationCache,
    meteo;
    light_vector_nodes=nothing,
    check_boundaries::Bool=cache.options.check_meteo_boundaries,
)
    Tables.istable(typeof(meteo)) || error("Unsupported meteo input: expected PlantMeteo.TimeStepTable or a Tables.jl-compatible table.")
    meteo isa PlantMeteo.TimeStepTable &&
        return run_light_series(cache, meteo; light_vector_nodes, check_boundaries=check_boundaries)
    return run_light_series(
        cache,
        _as_plantmeteo_table(meteo);
        light_vector_nodes,
        check_boundaries=check_boundaries,
    )
end

function run_light_series(
    scene::PlantGeom.SceneGeometry,
    models::LightModels,
    meteo,
    options::LightOptions;
    interception_backend=:raster_cpu,
    scattering_mode::Symbol=:raycast,
    scattering_backend::Union{Nothing,ScatteringBackend}=nothing,
    light_vector_nodes=nothing,
    check_boundaries::Bool=options.check_meteo_boundaries,
)
    Tables.istable(typeof(meteo)) || error("Unsupported meteo input: expected PlantMeteo.TimeStepTable or a Tables.jl-compatible table.")
    meteo isa PlantMeteo.TimeStepTable &&
        return run_light_series(
            scene,
            models,
            meteo,
            options;
            light_vector_nodes,
            interception_backend=interception_backend,
            scattering_mode=scattering_mode,
            scattering_backend=scattering_backend,
            check_boundaries=check_boundaries,
        )
    run_light_series(
        scene,
        models,
        _as_plantmeteo_table(meteo),
        options;
        light_vector_nodes,
        interception_backend=interception_backend,
        scattering_mode=scattering_mode,
        scattering_backend=scattering_backend,
        check_boundaries=check_boundaries,
    )
end
