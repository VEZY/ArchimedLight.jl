"""
    CompiledComponentAggregation(metadata)

Precompute the stable component-to-owner mapping used to aggregate one
[`LightStepResult`](@ref) from radiative scene components to botanical
`PlantGeom.SourceOwnerKey`s.

Component energy quantities (`*_q`) are summed. Component flux densities
(`*_f`) are averaged with `radiative_area` as weight. The mapping is valid only
for results sharing the exact [`LightComponentMetadata`](@ref) snapshot used at
construction; rebuild it after [`update_scene!`](@ref).
"""
struct CompiledComponentAggregation
    metadata::LightComponentMetadata
    owner_keys::_ReadOnlyVector{PlantGeom.SourceOwnerKey,Vector{PlantGeom.SourceOwnerKey}}
    component_to_owner::_ReadOnlyVector{Int,Vector{Int}}
    owner_radiative_area::_ReadOnlyVector{Float64,Vector{Float64}}

    function CompiledComponentAggregation(
        metadata::LightComponentMetadata,
        owner_keys::Vector{PlantGeom.SourceOwnerKey},
        component_to_owner::Vector{Int},
        owner_radiative_area::Vector{Float64},
    )
        ncomponents = length(metadata.node_id)
        nowners = length(owner_keys)
        length(component_to_owner) == ncomponents || throw(DimensionMismatch(
            "component_to_owner has length $(length(component_to_owner)); " *
            "expected $ncomponents.",
        ))
        length(owner_radiative_area) == nowners || throw(DimensionMismatch(
            "owner_radiative_area has length $(length(owner_radiative_area)); " *
            "expected $nowners.",
        ))
        length(unique(owner_keys)) == nowners || throw(ArgumentError(
            "Compiled component owner keys must be unique.",
        ))

        recomputed_area = zeros(Float64, nowners)
        @inbounds for component in eachindex(component_to_owner)
            destination = component_to_owner[component]
            1 <= destination <= nowners || throw(ArgumentError(
                "Component $component maps to invalid owner position $destination; " *
                "expected a position in 1:$nowners.",
            ))
            owner_keys[destination] == metadata.source_owner[component] || throw(ArgumentError(
                "Component $component does not map to its declared source owner.",
            ))
            recomputed_area[destination] += metadata.radiative_area[component]
        end
        recomputed_area == owner_radiative_area || throw(ArgumentError(
            "owner_radiative_area is inconsistent with component ownership and areas.",
        ))
        new(
            metadata,
            _ReadOnlyVector(copy(owner_keys)),
            _ReadOnlyVector(copy(component_to_owner)),
            _ReadOnlyVector(copy(owner_radiative_area)),
        )
    end
end

function CompiledComponentAggregation(metadata::LightComponentMetadata)
    owner_keys = unique(copy(metadata.source_owner))
    sort!(owner_keys; by=key -> (key.source_instance_id, key.source_node_id))
    owner_position = Dict(key => i for (i, key) in pairs(owner_keys))
    component_to_owner = Vector{Int}(undef, length(metadata.source_owner))
    owner_area = zeros(Float64, length(owner_keys))

    for i in eachindex(metadata.source_owner)
        position = owner_position[metadata.source_owner[i]]
        area = metadata.radiative_area[i]
        @inbounds component_to_owner[i] = position
        @inbounds owner_area[position] += area
    end
    for (i, area) in pairs(owner_area)
        isfinite(area) && area > 0.0 || throw(ArgumentError(
            "Source owner $(owner_keys[i]) has zero or invalid total radiative area $area; " *
            "area-weighted flux aggregation is undefined.",
        ))
    end

    return CompiledComponentAggregation(
        metadata,
        owner_keys,
        component_to_owner,
        owner_area,
    )
end

CompiledComponentAggregation(step::LightStepResult) =
    CompiledComponentAggregation(_component_metadata(step))

@inline function _component_metadata(step::LightStepResult)
    metadata = step.component_metadata
    metadata === nothing && throw(ArgumentError(
        "This LightStepResult has no retained component ownership metadata. " *
        "Use a result returned by `run_light` with a current PlantGeom scene.",
    ))
    return metadata
end

function _new_light_metric_columns(n::Int)
    return (
        Ri_PAR_0_f=zeros(Float64, n),
        Ri_NIR_0_f=zeros(Float64, n),
        Ri_PAR_f=zeros(Float64, n),
        Ri_NIR_f=zeros(Float64, n),
        Ri_PAR_0_q=zeros(Float64, n),
        Ri_NIR_0_q=zeros(Float64, n),
        Ri_PAR_q=zeros(Float64, n),
        Ri_NIR_q=zeros(Float64, n),
        Ra_PAR_0_f=zeros(Float64, n),
        Ra_NIR_0_f=zeros(Float64, n),
        Ra_PAR_f=zeros(Float64, n),
        Ra_NIR_f=zeros(Float64, n),
        Ra_PAR_0_q=zeros(Float64, n),
        Ra_NIR_0_q=zeros(Float64, n),
        Ra_PAR_q=zeros(Float64, n),
        Ra_NIR_q=zeros(Float64, n),
        Ra_SW_f=zeros(Float64, n),
        aPPFD=zeros(Float64, n),
    )
end

@inline function _validated_par_energy_to_photon(value::Real)
    factor = Float64(value)
    isfinite(factor) && factor > 0.0 || throw(ArgumentError(
        "par_energy_to_photon must be a finite positive conversion factor; got $value.",
    ))
    return factor
end

@inline function _require_light_metric_column(table, ::Val{name}, n::Int) where {name}
    hasproperty(table, name) || throw(ArgumentError(
        "The component-values buffer is missing declared column `$name`.",
    ))
    column = getproperty(table, name)
    column isa Vector{Float64} || throw(ArgumentError(
        "The component-values buffer column `$name` must be a Vector{Float64} " *
        "returned by `component_values`; " *
        "got $(typeof(column)).",
    ))
    length(column) == n || throw(DimensionMismatch(
        "The component-values buffer column `$name` has length $(length(column)); expected $n.",
    ))
    return column
end


function _validate_light_metric_buffer(table, n::Int)
    # Keep this explicit so the normal refill path is fully inferred and does
    # not allocate a dynamic collection of column names on every light step.
    _require_light_metric_column(table, Val(:Ri_PAR_0_f), n)
    _require_light_metric_column(table, Val(:Ri_NIR_0_f), n)
    _require_light_metric_column(table, Val(:Ri_PAR_f), n)
    _require_light_metric_column(table, Val(:Ri_NIR_f), n)
    _require_light_metric_column(table, Val(:Ri_PAR_0_q), n)
    _require_light_metric_column(table, Val(:Ri_NIR_0_q), n)
    _require_light_metric_column(table, Val(:Ri_PAR_q), n)
    _require_light_metric_column(table, Val(:Ri_NIR_q), n)
    _require_light_metric_column(table, Val(:Ra_PAR_0_f), n)
    _require_light_metric_column(table, Val(:Ra_NIR_0_f), n)
    _require_light_metric_column(table, Val(:Ra_PAR_f), n)
    _require_light_metric_column(table, Val(:Ra_NIR_f), n)
    _require_light_metric_column(table, Val(:Ra_PAR_0_q), n)
    _require_light_metric_column(table, Val(:Ra_NIR_0_q), n)
    _require_light_metric_column(table, Val(:Ra_PAR_q), n)
    _require_light_metric_column(table, Val(:Ra_NIR_q), n)
    _require_light_metric_column(table, Val(:Ra_SW_f), n)
    _require_light_metric_column(table, Val(:aPPFD), n)
    return table
end

@inline function _light_budget_maps(step::LightStepResult)
    budget = step.budget
    return (
        Ri_PAR_0_f=budget.incident_flux.initial.par,
        Ri_NIR_0_f=budget.incident_flux.initial.nir,
        Ri_PAR_f=budget.incident_flux.total.par,
        Ri_NIR_f=budget.incident_flux.total.nir,
        Ri_PAR_0_q=budget.incident_energy.initial.par,
        Ri_NIR_0_q=budget.incident_energy.initial.nir,
        Ri_PAR_q=budget.incident_energy.total.par,
        Ri_NIR_q=budget.incident_energy.total.nir,
        Ra_PAR_0_f=budget.absorbed_flux.initial.par,
        Ra_NIR_0_f=budget.absorbed_flux.initial.nir,
        Ra_PAR_f=budget.absorbed_flux.total.par,
        Ra_NIR_f=budget.absorbed_flux.total.nir,
        Ra_PAR_0_q=budget.absorbed_energy.initial.par,
        Ra_NIR_0_q=budget.absorbed_energy.initial.nir,
        Ra_PAR_q=budget.absorbed_energy.total.par,
        Ra_NIR_q=budget.absorbed_energy.total.nir,
    )
end

@inline function _copy_component_metric!(destination, source, node_ids)
    @inbounds for i in eachindex(node_ids)
        destination[i] = get(source, node_ids[i], 0.0)
    end
    return destination
end

function _fill_component_metric_columns!(columns, step::LightStepResult, metadata)
    maps = _light_budget_maps(step)
    ids = metadata.node_id
    _copy_component_metric!(columns.Ri_PAR_0_f, maps.Ri_PAR_0_f, ids)
    _copy_component_metric!(columns.Ri_NIR_0_f, maps.Ri_NIR_0_f, ids)
    _copy_component_metric!(columns.Ri_PAR_f, maps.Ri_PAR_f, ids)
    _copy_component_metric!(columns.Ri_NIR_f, maps.Ri_NIR_f, ids)
    _copy_component_metric!(columns.Ri_PAR_0_q, maps.Ri_PAR_0_q, ids)
    _copy_component_metric!(columns.Ri_NIR_0_q, maps.Ri_NIR_0_q, ids)
    _copy_component_metric!(columns.Ri_PAR_q, maps.Ri_PAR_q, ids)
    _copy_component_metric!(columns.Ri_NIR_q, maps.Ri_NIR_q, ids)
    _copy_component_metric!(columns.Ra_PAR_0_f, maps.Ra_PAR_0_f, ids)
    _copy_component_metric!(columns.Ra_NIR_0_f, maps.Ra_NIR_0_f, ids)
    _copy_component_metric!(columns.Ra_PAR_f, maps.Ra_PAR_f, ids)
    _copy_component_metric!(columns.Ra_NIR_f, maps.Ra_NIR_f, ids)
    _copy_component_metric!(columns.Ra_PAR_0_q, maps.Ra_PAR_0_q, ids)
    _copy_component_metric!(columns.Ra_NIR_0_q, maps.Ra_NIR_0_q, ids)
    _copy_component_metric!(columns.Ra_PAR_q, maps.Ra_PAR_q, ids)
    _copy_component_metric!(columns.Ra_NIR_q, maps.Ra_NIR_q, ids)
    return columns
end

@inline function _sum_owner_metric!(destination, source, node_ids, component_to_owner)
    fill!(destination, 0.0)
    @inbounds for i in eachindex(node_ids)
        destination[component_to_owner[i]] += get(source, node_ids[i], 0.0)
    end
    return destination
end

@inline function _mean_owner_metric!(
    destination,
    source,
    node_ids,
    component_to_owner,
    component_area,
    owner_area,
)
    fill!(destination, 0.0)
    @inbounds for i in eachindex(node_ids)
        destination[component_to_owner[i]] += get(source, node_ids[i], 0.0) * component_area[i]
    end
    @inbounds for i in eachindex(destination)
        destination[i] /= owner_area[i]
    end
    return destination
end

function _fill_aggregated_metric_columns!(
    columns,
    step::LightStepResult,
    metadata::LightComponentMetadata,
    component_to_destination,
    destination_area,
)
    maps = _light_budget_maps(step)
    ids = metadata.node_id
    positions = component_to_destination

    # Energy variables are extensive and therefore sum over components.
    _sum_owner_metric!(columns.Ri_PAR_0_q, maps.Ri_PAR_0_q, ids, positions)
    _sum_owner_metric!(columns.Ri_NIR_0_q, maps.Ri_NIR_0_q, ids, positions)
    _sum_owner_metric!(columns.Ri_PAR_q, maps.Ri_PAR_q, ids, positions)
    _sum_owner_metric!(columns.Ri_NIR_q, maps.Ri_NIR_q, ids, positions)
    _sum_owner_metric!(columns.Ra_PAR_0_q, maps.Ra_PAR_0_q, ids, positions)
    _sum_owner_metric!(columns.Ra_NIR_0_q, maps.Ra_NIR_0_q, ids, positions)
    _sum_owner_metric!(columns.Ra_PAR_q, maps.Ra_PAR_q, ids, positions)
    _sum_owner_metric!(columns.Ra_NIR_q, maps.Ra_NIR_q, ids, positions)

    # Flux densities are intensive and use the exact radiative denominator
    # employed by the light solver for each component.
    area = metadata.radiative_area
    _mean_owner_metric!(columns.Ri_PAR_0_f, maps.Ri_PAR_0_f, ids, positions, area, destination_area)
    _mean_owner_metric!(columns.Ri_NIR_0_f, maps.Ri_NIR_0_f, ids, positions, area, destination_area)
    _mean_owner_metric!(columns.Ri_PAR_f, maps.Ri_PAR_f, ids, positions, area, destination_area)
    _mean_owner_metric!(columns.Ri_NIR_f, maps.Ri_NIR_f, ids, positions, area, destination_area)
    _mean_owner_metric!(columns.Ra_PAR_0_f, maps.Ra_PAR_0_f, ids, positions, area, destination_area)
    _mean_owner_metric!(columns.Ra_NIR_0_f, maps.Ra_NIR_0_f, ids, positions, area, destination_area)
    _mean_owner_metric!(columns.Ra_PAR_f, maps.Ra_PAR_f, ids, positions, area, destination_area)
    _mean_owner_metric!(columns.Ra_NIR_f, maps.Ra_NIR_f, ids, positions, area, destination_area)
    return columns
end

function _fill_owner_metric_columns!(columns, step::LightStepResult, aggregation)
    return _fill_aggregated_metric_columns!(
        columns,
        step,
        aggregation.metadata,
        aggregation.component_to_owner,
        aggregation.owner_radiative_area,
    )
end

function _derive_light_coupling_columns!(columns, par_energy_to_photon::Float64)
    @inbounds for i in eachindex(columns.Ra_SW_f)
        columns.Ra_SW_f[i] = columns.Ra_PAR_f[i] + columns.Ra_NIR_f[i]
        columns.aPPFD[i] = columns.Ra_PAR_f[i] * par_energy_to_photon
    end
    return columns
end

const _SELECTABLE_LIGHT_METRICS = (
    keys(_new_light_metric_columns(0))..., :area, :sky_fraction, :light_vector,
)
const _ENERGY_METRICS = filter(name -> endswith(String(name), "_q"), _SELECTABLE_LIGHT_METRICS)

function _validate_metric_names(names)
    names isa Tuple && !isempty(names) && allunique(names) &&
        all(name -> name isa Symbol && name in _SELECTABLE_LIGHT_METRICS, names) || throw(ArgumentError(
            "Expected a nonempty tuple of unique light metrics, got $(repr(names)).",
        ))
end

function _validate_type_outputs(outputs)
    outputs isa NamedTuple && !isempty(outputs) || throw(ArgumentError(
        "Use a named tuple of metrics per type, e.g. outputs=(Leaf=(:aPPFD,),).",
    ))
    foreach(_validate_metric_names, outputs)
    return outputs
end

function _new_selected_metric_columns(names::Tuple, n::Int)
    _validate_metric_names(names)
    return NamedTuple{names}(map(names) do name
        name === :light_vector ? Vector{_LightVector}(undef, n) : Vector{Float64}(undef, n)
    end)
end

@inline function _selected_light_vector(step, id)
    vectors = step.light_vector
    (vectors !== nothing && haskey(vectors, id)) || throw(ArgumentError(
        "No light vector for component $id. Request it with light_vector_nodes in run_light.",
    ))
    value = vectors[id]
    all(isfinite, value) || throw(ArgumentError("Invalid light vector for component $id."))
    return value
end

@inline function _selected_sky_fraction(sky, id)
    value = sky === nothing ? NaN : get(sky, id, NaN)
    isfinite(value) && value >= 0.0 || throw(ArgumentError(
        "Missing or invalid sky_fraction for component $id. Set include_sky_fraction=true.",
    ))
    return value
end

# A vector is a first moment divided by sky PAR power. Sum its numerator
# and denominator separately across components. Darkness has no direction.
function _fill_owner_vectors!(dest, step, ids, positions, scratch)
    power = scratch === nothing ? zeros(length(dest)) : fill!(scratch, 0.0)
    fill!(dest, zero(_LightVector))
    for i in eachindex(ids)
        id = ids[i]
        j = positions[i]
        vector = _selected_light_vector(step, id)
        weight = _light_vector_power(step, id)
        isfinite(weight) && weight >= 0.0 || throw(ArgumentError(
            "Invalid directional PAR power for component $id.",
        ))
        power[j] += weight
        dest[j] += weight * vector
    end
    for j in eachindex(dest)
        power[j] > 0 && (dest[j] /= power[j])
    end
end

@inline function _selected_component_metric(step, maps, sky, id, name, conversion)
    name === :sky_fraction && return _selected_sky_fraction(sky, id)
    name === :light_vector && return _selected_light_vector(step, id)
    name === :aPPFD && return get(maps.Ra_PAR_f, id, 0.0) * conversion
    name === :Ra_SW_f && return get(maps.Ra_PAR_f, id, 0.0) + get(maps.Ra_NIR_f, id, 0.0)
    return get(getproperty(maps, name), id, 0.0)
end

# Share the selected-column path with the PlantSimEngine extension. Nothing
# in this path runs for the original all-column table or its refill method.
function _fill_selected_metric_columns!(
    columns::NamedTuple{names}, step::LightStepResult, ids, positions, areas, owner_area,
    conversion::Float64, scratch=nothing,
) where {names}
    maps = _light_budget_maps(step)
    ntuple(Val(length(names))) do i
        name = names[i]
        dest = getfield(columns, i)
        if name === :area
            copyto!(dest, owner_area)
        elseif positions === nothing
            for j in eachindex(ids)
                dest[j] = _selected_component_metric(
                    step, maps, step.sky_fraction, ids[j], name, conversion,
                )
            end
        elseif name === :light_vector
            _fill_owner_vectors!(dest, step, ids, positions, scratch)
        elseif name === :sky_fraction
            for id in ids
                _selected_sky_fraction(step.sky_fraction, id)
            end
            _mean_owner_metric!(dest, step.sky_fraction, ids, positions, areas, owner_area)
        elseif name === :aPPFD || name === :Ra_SW_f
            _mean_owner_metric!(dest, maps.Ra_PAR_f, ids, positions, areas, owner_area)
            if name === :aPPFD
                dest .*= conversion
            else
                nir = scratch === nothing ? similar(dest) : scratch
                _mean_owner_metric!(nir, maps.Ra_NIR_f, ids, positions, areas, owner_area)
                dest .+= nir
            end
        elseif name in _ENERGY_METRICS
            _sum_owner_metric!(dest, getproperty(maps, name), ids, positions)
        else
            _mean_owner_metric!(dest, getproperty(maps, name), ids, positions, areas, owner_area)
        end
        nothing
    end
    return columns
end

function _component_tables_by_type(step, metadata, outputs, conversion, aggregation)
    _validate_type_outputs(outputs)
    nodes = step.node_metadata
    nodes === nothing && throw(ArgumentError(
        "Selecting by organ type requires store_node_metadata=true.",
    ))
    # Node metadata may also contain zero-area geometry omitted from the
    # radiative metadata, so join by node ID rather than row number.
    by_id = metadata.node_id == nodes.node_id ? nothing : Dict(zip(nodes.node_id, nodes.type))
    groups = map(_ -> Int[], outputs)
    by_type = Dict(String(name) => groups[name] for name in keys(groups))
    for (i, id) in pairs(metadata.node_id)
        type = by_id === nothing ? nodes.type[i] : by_id[id]
        rows = get(by_type, type, nothing)
        rows === nothing || push!(rows, i)
    end
    return map(groups, outputs) do rows, names
        ids = metadata.node_id[rows]
        areas = metadata.radiative_area[rows]
        if aggregation === nothing
            positions = nothing
            owner_area = areas
            identity = (node_id=_ReadOnlyVector(ids), source_owner=_ReadOnlyVector(metadata.source_owner[rows]))
        else
            global_indices = aggregation.component_to_owner[rows]
            selected = sort!(unique(global_indices))
            local_index = Dict(idx => j for (j, idx) in pairs(selected))
            positions = [local_index[idx] for idx in global_indices]
            owner_area = zeros(length(selected))
            for j in eachindex(positions)
                owner_area[positions[j]] += areas[j]
            end
            owner_area == aggregation.owner_radiative_area[selected] || throw(ArgumentError(
                "A source owner spans several component types. Select level=:component instead.",
            ))
            identity = (source_owner=_ReadOnlyVector(aggregation.owner_keys[selected]),)
        end
        columns = _new_selected_metric_columns(names, length(owner_area))
        _fill_selected_metric_columns!(columns, step, ids, positions, areas, owner_area, conversion)
        merge(identity, (radiative_mesh_area=_ReadOnlyVector(owner_area),), columns)
    end
end

"""
    component_values(step; level=:component, par_energy_to_photon=4.57, outputs=nothing)
    component_values(step, aggregation; par_energy_to_photon=4.57, outputs=nothing)

Return a typed Tables.jl-compatible column table for one light step.

At `level=:component`, rows are the filtered geometric components and carry
`node_id`, `source_owner`, `radiative_mesh_area`, all initial and total PAR/NIR
incident and absorbed flux/energy variables, `Ra_SW_f`, and `aPPFD`.

At `level=:source_owner`, components sharing a botanical owner are coalesced.
Energy quantities (`*_q`) are summed and flux densities (`*_f`) are weighted by
radiative area. Pass a reusable [`CompiledComponentAggregation`](@ref) as the
second argument to avoid recompiling this identity mapping.

`par_energy_to_photon` converts absorbed PAR energy flux (W m⁻²) to absorbed
PPFD (μmol m⁻² s⁻¹). The default `4.57` is the conventional broadband PAR
factor; supply a spectrum-specific value when available.

Use `outputs=(Leaf=(:aPPFD,), Bud=(:Ri_PAR_0_f, :light_vector))` to return
one table per requested display type, accessed as `tables.Leaf` and
`tables.Bud`. Each table retains the identity and radiative area columns.
Unrequested types still intercept light. Selecting types requires retained
node metadata. Request vectors at simulation time with
`light_vector_nodes=(:Bud,)`. Owner vectors use first-order sky PAR power
weights. An owner that spans multiple types must be read at component level.
"""
function component_values(
    step::LightStepResult;
    level::Symbol=:component,
    par_energy_to_photon::Real=4.57,
    outputs=nothing,
)
    metadata = _component_metadata(step)
    conversion = _validated_par_energy_to_photon(par_energy_to_photon)
    if level === :component
        outputs === nothing || return _component_tables_by_type(step, metadata, outputs, conversion, nothing)
        columns = _new_light_metric_columns(length(metadata.node_id))
        _fill_component_metric_columns!(columns, step, metadata)
        _derive_light_coupling_columns!(columns, conversion)
        return merge(
            (
                node_id=metadata.node_id,
                source_owner=metadata.source_owner,
                radiative_mesh_area=metadata.radiative_area,
            ),
            columns,
        )
    elseif level === :source_owner
        return component_values(
            step,
            CompiledComponentAggregation(metadata);
            par_energy_to_photon=par_energy_to_photon,
            outputs=outputs,
        )
    end
    throw(ArgumentError("level must be :component or :source_owner; got $(repr(level))."))
end

function component_values(
    step::LightStepResult,
    aggregation::CompiledComponentAggregation;
    par_energy_to_photon::Real=4.57,
    outputs=nothing,
)
    metadata = _component_metadata(step)
    metadata === aggregation.metadata || throw(ArgumentError(
        "The compiled component aggregation belongs to another scene generation. " *
        "Rebuild it from this result's component metadata.",
    ))
    if outputs !== nothing
        conversion = _validated_par_energy_to_photon(par_energy_to_photon)
        return _component_tables_by_type(step, metadata, outputs, conversion, aggregation)
    end
    table = merge(
        (
            source_owner=aggregation.owner_keys,
            radiative_mesh_area=aggregation.owner_radiative_area,
        ),
        _new_light_metric_columns(length(aggregation.owner_keys)),
    )
    return component_values!(
        table,
        step,
        aggregation;
        par_energy_to_photon=par_energy_to_photon,
    )
end

"""
    component_values!(table, step, aggregation; par_energy_to_photon=4.57)

Refill a preallocated source-owner table returned by
[`component_values`](@ref). The identity and result columns are reused in
place, so scene-level coupling code can compile the owner mapping once and
avoid allocating a result table at every light step.

`table.source_owner` and `table.radiative_mesh_area` must be the exact columns
owned by `aggregation`; this prevents a buffer from another scene generation
from being reused accidentally.
"""
function component_values!(
    table,
    step::LightStepResult,
    aggregation::CompiledComponentAggregation;
    par_energy_to_photon::Real=4.57,
)
    metadata = _component_metadata(step)
    metadata === aggregation.metadata || throw(ArgumentError(
        "The compiled component aggregation belongs to another scene generation. " *
        "Rebuild it from this result's component metadata.",
    ))
    factor = _validated_par_energy_to_photon(par_energy_to_photon)
    table.source_owner === aggregation.owner_keys || throw(ArgumentError(
        "The result buffer belongs to another component aggregation.",
    ))
    table.radiative_mesh_area === aggregation.owner_radiative_area || throw(ArgumentError(
        "The result buffer radiative-area column belongs to another component aggregation.",
    ))
    _validate_light_metric_buffer(table, length(aggregation.owner_keys))
    _fill_owner_metric_columns!(table, step, aggregation)
    _derive_light_coupling_columns!(table, factor)
    return table
end

# Build only the CSV identity columns when a historical result has no snapshot.
# The index is local to this export (or reused from prepared geometry); MTG nodes
# are visited once, never looked up during sorting or row construction.
function _component_output_metadata(scene, models, node_ids, geometry=nothing)
    ids = collect(node_ids)
    node_index = geometry === nothing ? Dict(nid => i for (i, nid) in pairs(ids)) : geometry.node_index
    n = length(ids)
    object_ids = fill(-1, n)
    item_ids = ones(Int, n)
    groups = geometry === nothing ? fill("", n) : copy(geometry.node_group_by_index)
    types = geometry === nothing ? fill("", n) : copy(geometry.node_type_by_index)
    object_cache = Dict{Int,Any}()
    if scene.mtg !== nothing
        MultiScaleTreeGraph.traverse!(scene.mtg) do node
            i = get(node_index, Int(MultiScaleTreeGraph.node_id(node)), 0)
            i == 0 && return
            value = _node_metadata_object_value!(object_cache, node)
            object_ids[i] = _as_int_or_default(value, -1)
            item_ids[i] = _as_int_or_default(value, 1)
            if geometry === nothing
                groups[i] = string(_inherited_attr(node, (:group, :functional_group), ""))
                types[i] = _mtg_node_type(node)
            end
        end
    end
    source_ids = [_scene_source_topology_id(scene, nid, nid) for nid in ids]
    component_ids = [_scene_source_topology_id(scene, nid, nid + 1) for nid in ids]
    # Older constructors may not retain filtered render geometry. Apply the same
    # ignore rules without rebuilding all interception vertices and faces.
    ignored = _ignored_group_types(models)
    keep = filter(eachindex(ids)) do i
        group = _normalize_group_name_local(groups[i])
        !haskey(ignored, group) || !(strip(types[i]) in ignored[group])
    end
    pavement = sort!([i for i in keep if groups[i] == "pavement"]; by=i -> ids[i])
    for (pavement_index, i) in enumerate(pavement)
        item_ids[i] = -1
        component_ids[i] = pavement_index + 1
    end
    display_types = [_node_metadata_display_type(models, groups[i], types[i]) for i in keep]
    return (
        node_id=ids[keep], source_topology_id=source_ids[keep],
        object_id=object_ids[keep], item_id=item_ids[keep],
        component_id=component_ids[keep], group=groups[keep], type=display_types,
    )
end

_component_output_order(metadata) = sortperm(eachindex(metadata.node_id); by=i -> (
    metadata.item_id[i], metadata.component_id[i], metadata.node_id[i],
))

function _component_output_node_ids(scene::PlantGeom.SceneGeometry, models::LightModels, options::LightOptions)
    metadata = _component_output_metadata(scene, models, unique(scene.face2node))
    return metadata.node_id[_component_output_order(metadata)]
end

function _component_output_metadata(sim::LightSimulation, step::LightStepResult)
    step.node_metadata !== nothing && return step.node_metadata
    cache = sim.cache
    if cache !== nothing && cache.scene === sim.scene &&
       step.render_geometry === cache.render_geometry && cache.prepared !== nothing
        geometry = cache.prepared.geometry
        return _component_output_metadata(sim.scene, sim.models, geometry.node_ids, geometry)
    end
    face2node = step.render_geometry === nothing ? sim.scene.face2node : step.render_geometry.face2node
    return _component_output_metadata(sim.scene, sim.models, unique(face2node))
end

function _component_sky_fraction_per_node(
    scene::PlantGeom.SceneGeometry,
    models::LightModels,
    step::LightStepResult,
    options::LightOptions,
    _node_ids=nothing;
    prepared=nothing,
)
    step.sky_fraction !== nothing && return step.sky_fraction

    return _compute_sky_fraction(scene, models, step.turtle, options; prepared)
end

function _component_export_sky_fraction(sim::LightSimulation, step::LightStepResult)
    step.sky_fraction !== nothing && return step.sky_fraction
    cache = sim.cache
    prepared = nothing
    if cache !== nothing && cache.scene === sim.scene && step.render_geometry === cache.render_geometry
        prepared = cache.prepared
        entry = get(cache.entries, _turtle_cache_key(step.turtle, sim.options), nothing)
        if entry !== nothing
            responses = entry.responses_cache
            if responses.sky_visible_sum !== nothing ||
               (!_sky_has_transmitting_geometry(responses.prepared) &&
                !any(_is_opaque_interception, responses.prepared.node_interception_by_index))
                return _sky_fraction_from_sector_responses(sim.scene, responses, step.turtle)
            end
        end
    end
    return _component_sky_fraction_per_node(sim.scene, sim.models, step, sim.options; prepared)
end

function _component_display_type(scene::PlantGeom.SceneGeometry, models::LightModels, nid::Int)
    _scene_display_type(scene, models, nid)
end

function _selected_csv_metrics!(row, step, sky, nid, names, selection)
    maps = _light_budget_maps(step)
    for metric in selection.metrics
        metric === :area && continue # Already present in the geometry columns.
        value = metric in names ?
            _selected_component_metric(step, maps, sky, nid, metric, selection.conversion) :
            missing
        if metric === :light_vector
            for (j, label) in enumerate(("light_vector_x", "light_vector_y", "light_vector_z"))
                row[label] = value === missing ? missing : value[j]
            end
        else
            row[String(metric)] = value
        end
    end
end

# A requested type can be absent, for example before buds have formed.
function _csv_needs_sky(selection, metadata)
    selection === nothing && return true
    :sky_fraction in selection.metrics || return false
    return any(t -> :sky_fraction in get(selection.by_type, t, ()), metadata.type)
end

function _component_rows_for_step(
    sim::LightSimulation,
    step::LightStepResult,
    step_number::Int,
    metadata,
    order;
    include_scattering_columns::Bool,
    selection=nothing,
    sky_fraction=_csv_needs_sky(selection, metadata) ? _component_export_sky_fraction(sim, step) : nothing,
)
    scene = sim.scene
    rows = OrderedDict{String,Any}[]
    for i in order
        if selection !== nothing
            names = get(selection.by_type, metadata.type[i], nothing)
            names === nothing && continue
        end
        nid = metadata.node_id[i]
        barycenter = _scene_barycenter(scene, nid, (NaN, NaN, NaN))
        row = OrderedDict{String,Any}(
            "step_number" => step_number,
            "node_id" => nid,
            "source_topology_id" => metadata.source_topology_id[i],
            "object_id" => metadata.object_id[i],
            "item_id" => metadata.item_id[i],
            "component_id" => metadata.component_id[i],
            # Empty labels denote absent metadata and must be exported as missing.
            "group" => isempty(metadata.group[i]) ? missing : metadata.group[i],
            "type" => isempty(metadata.type[i]) ? missing : metadata.type[i],
            "area" => _scene_area(scene, nid, 0.0),
            "barycentre_z" => barycenter[3],
        )
        if selection !== nothing
            _selected_csv_metrics!(row, step, sky_fraction, nid, names, selection)
            push!(rows, row)
            continue
        end
        row["sky_fraction"] = get(sky_fraction, nid, 0.0)
        row["Ri_PAR_0_f"] = get(step.budget.incident_flux.initial.par, nid, 0.0)
        row["Ri_NIR_0_f"] = get(step.budget.incident_flux.initial.nir, nid, 0.0)
        row["Ri_PAR_0_q"] = get(step.budget.incident_energy.initial.par, nid, 0.0)
        row["Ri_NIR_0_q"] = get(step.budget.incident_energy.initial.nir, nid, 0.0)
        row["Ra_PAR_0_q"] = get(step.budget.absorbed_energy.initial.par, nid, 0.0)
        row["Ra_NIR_0_q"] = get(step.budget.absorbed_energy.initial.nir, nid, 0.0)
        if include_scattering_columns
            row["Ri_PAR_f"] = get(step.budget.incident_flux.total.par, nid, 0.0)
            row["Ri_NIR_f"] = get(step.budget.incident_flux.total.nir, nid, 0.0)
            row["Ri_PAR_q"] = get(step.budget.incident_energy.total.par, nid, 0.0)
            row["Ri_NIR_q"] = get(step.budget.incident_energy.total.nir, nid, 0.0)
            row["Ra_PAR_q"] = get(step.budget.absorbed_energy.total.par, nid, 0.0)
            row["Ra_NIR_q"] = get(step.budget.absorbed_energy.total.nir, nid, 0.0)
        end
        push!(rows, row)
    end
    return rows
end

_component_steps(step::LightStepResult) = LightStepResult[step]
_component_steps(series) = collect(series)

"""
    write_component_values(path, sim, series; step_index_base=1, outputs=nothing, par_energy_to_photon=4.57)

Write an ARCHIMED-style `component_values.csv` file from already-computed
[`LightStepResult`](@ref) values.

`series` may be a single `LightStepResult` or a collection of them. The function
serializes the supplied results only; it does not run the simulation. Step
numbers are 1-based by default. Use `step_index_base=0` only for historical
harness compatibility.

Identity columns reuse the result's retained node metadata when available.
`sim` must supply the scene, models, and options used to compute these results:
area and barycentre still come from that scene. If an exported row needs an
unstored sky fraction, it is reconstructed once per fixed sky grid. To export after `update_scene!`, keep the
original scene context (for example, in another `LightSimulation`).

Arguments:

- `path`: destination CSV file path.
- `sim`: [`LightSimulation`](@ref) that supplies scene, model, and option
  context for component rows.
- `series`: one [`LightStepResult`](@ref) or a collection of results to
  serialize.

Keywords:

- `step_index_base`: first step number written to the CSV. The default is `1`.
- `outputs` accepts the same per-type metric tuples as [`component_values`](@ref).
  The CSV retains identity and geometry columns and includes only selected
  types. A metric not requested for a row's type is left blank. The three
  components of `light_vector` use the suffixes `_x`, `_y`, `_z`.
- `par_energy_to_photon` sets the conversion factor when selecting `aPPFD`.
"""
function write_component_values(
    path::AbstractString,
    sim::LightSimulation,
    series;
    step_index_base::Integer=1,
    outputs=nothing,
    par_energy_to_photon::Real=4.57,
)
    steps = _component_steps(series)
    all(step -> step isa LightStepResult, steps) ||
        throw(ArgumentError("series must be a LightStepResult or a collection of LightStepResult values"))

    selection = if outputs !== nothing
        _validate_type_outputs(outputs)
        (
            by_type=Dict(String(name) => outputs[name] for name in keys(outputs)),
            metrics=unique(Symbol[m for names in outputs for m in names]),
            conversion=_validated_par_energy_to_photon(par_energy_to_photon),
        )
    end
    parent = dirname(String(path))
    if !isempty(parent) && parent != "."
        mkpath(parent)
    end

    include_scattering_columns = any(step -> step.scattering !== nothing, steps)

    rows = OrderedDict{String,Any}[]
    contexts = IdDict{Any,Any}()
    reconstructed_sky = nothing
    for (i, step) in enumerate(steps)
        # Results from one prepared scene share the snapshot (or render geometry
        # when metadata storage is disabled). Prepare identity/order once per set.
        key = something(step.node_metadata, step.render_geometry, sim.scene)
        metadata, order, needs_sky = get!(contexts, key) do
            metadata = _component_output_metadata(sim, step)
            (metadata, _component_output_order(metadata), _csv_needs_sky(selection, metadata))
        end
        sky_fraction = step.sky_fraction
        if needs_sky && sky_fraction === nothing
            reconstructed_sky === nothing && (reconstructed_sky = Dict{UInt64,Dict{Int,Float64}}())
            # The writer uses a single scene context and the explicit sun does
            # not affect the sky-view factor.
            sky_fraction = get!(reconstructed_sky, _turtle_cache_key(step.turtle, sim.options)) do
                _component_export_sky_fraction(sim, step)
            end
        end
        append!(
            rows,
            _component_rows_for_step(
                sim,
                step,
                Int(step_index_base) + i - 1,
                metadata,
                order;
                include_scattering_columns=include_scattering_columns,
                selection=selection,
                sky_fraction=sky_fraction,
            ),
        )
    end
    selection !== nothing && isempty(rows) && throw(ArgumentError(
        "No scene components matched the requested output types.",
    ))
    CSV.write(path, rows; delim=';')
    return path
end
