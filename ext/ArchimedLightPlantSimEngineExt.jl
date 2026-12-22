module ArchimedLightPlantSimEngineExt

using ArchimedLight
import PlantGeom
import PlantSimEngine

PlantSimEngine.@process "light_interception" verbose = false

# Radiation is normalized by the represented organ surface, shared with
# leaf physiology when the mesh defines the reference leaf area.
const _SURFACE_PAR_PHOTON_FLUX_CONTRACT = PlantSimEngine.VariableContract(
    unit=:micromol_photon,
    basis=:surface_area,
    temporal=:second,
    aggregation=:rate,
    extent=:intensive,
)

const _SURFACE_IRRADIANCE_CONTRACT = PlantSimEngine.VariableContract(
    unit=:joule,
    basis=:surface_area,
    temporal=:second,
    aggregation=:rate,
    extent=:intensive,
)

const _AREA_CONTRACT = PlantSimEngine.VariableContract(
    unit=:square_metre,
    basis=:organ,
    temporal=nothing,
    aggregation=:total,
    extent=:extensive,
)

const _COUPLING_OUTPUT_NAMES = (
    :Ri_PAR_f,
    :Ri_NIR_f,
    :Ra_PAR_f,
    :Ra_NIR_f,
    :Ra_SW_f,
    :aPPFD,
    :area,
    :sky_fraction,
)

const _FULL_OUTPUT_NAMES = (
    :Ri_PAR_0_f,
    :Ri_NIR_0_f,
    :Ri_PAR_f,
    :Ri_NIR_f,
    :Ri_PAR_0_q,
    :Ri_NIR_0_q,
    :Ri_PAR_q,
    :Ri_NIR_q,
    :Ra_PAR_0_f,
    :Ra_NIR_0_f,
    :Ra_PAR_f,
    :Ra_NIR_f,
    :Ra_PAR_0_q,
    :Ra_NIR_0_q,
    :Ra_PAR_q,
    :Ra_NIR_q,
    :Ra_SW_f,
    :aPPFD,
    :area,
    :sky_fraction,
)

@inline _output_names(::Val{:coupling}) = _COUPLING_OUTPUT_NAMES
@inline _output_names(::Val{:full}) = _FULL_OUTPUT_NAMES

function _output_schema(names::Tuple)
    ArchimedLight._validate_metric_names(names)
    return Val(names)
end

Base.@constprop :aggressive function _output_schema(schema::Symbol)
    schema === :coupling && return Val(:coupling)
    schema === :full && return Val(:full)
    throw(ArgumentError(
        "Expected :coupling, :full or a tuple of output names, got $(repr(schema)).",
    ))
end

const _COUPLING_OUTPUTS = (
    Ri_PAR_f=PlantSimEngine.Distributed(PlantSimEngine.Default(0.0)),
    Ri_NIR_f=PlantSimEngine.Distributed(PlantSimEngine.Default(0.0)),
    Ra_PAR_f=PlantSimEngine.Distributed(PlantSimEngine.Default(0.0)),
    Ra_NIR_f=PlantSimEngine.Distributed(PlantSimEngine.Default(0.0)),
    Ra_SW_f=PlantSimEngine.Distributed(PlantSimEngine.Default(0.0)),
    aPPFD=PlantSimEngine.Distributed(PlantSimEngine.Default(0.0)),
    area=PlantSimEngine.Distributed(PlantSimEngine.Default(0.0)),
    sky_fraction=PlantSimEngine.Distributed(PlantSimEngine.Default(0.0)),
)

const _FULL_OUTPUTS = (
    Ri_PAR_0_f=PlantSimEngine.Distributed(PlantSimEngine.Default(0.0)),
    Ri_NIR_0_f=PlantSimEngine.Distributed(PlantSimEngine.Default(0.0)),
    Ri_PAR_f=PlantSimEngine.Distributed(PlantSimEngine.Default(0.0)),
    Ri_NIR_f=PlantSimEngine.Distributed(PlantSimEngine.Default(0.0)),
    Ri_PAR_0_q=PlantSimEngine.Distributed(PlantSimEngine.Default(0.0)),
    Ri_NIR_0_q=PlantSimEngine.Distributed(PlantSimEngine.Default(0.0)),
    Ri_PAR_q=PlantSimEngine.Distributed(PlantSimEngine.Default(0.0)),
    Ri_NIR_q=PlantSimEngine.Distributed(PlantSimEngine.Default(0.0)),
    Ra_PAR_0_f=PlantSimEngine.Distributed(PlantSimEngine.Default(0.0)),
    Ra_NIR_0_f=PlantSimEngine.Distributed(PlantSimEngine.Default(0.0)),
    Ra_PAR_f=PlantSimEngine.Distributed(PlantSimEngine.Default(0.0)),
    Ra_NIR_f=PlantSimEngine.Distributed(PlantSimEngine.Default(0.0)),
    Ra_PAR_0_q=PlantSimEngine.Distributed(PlantSimEngine.Default(0.0)),
    Ra_NIR_0_q=PlantSimEngine.Distributed(PlantSimEngine.Default(0.0)),
    Ra_PAR_q=PlantSimEngine.Distributed(PlantSimEngine.Default(0.0)),
    Ra_NIR_q=PlantSimEngine.Distributed(PlantSimEngine.Default(0.0)),
    Ra_SW_f=PlantSimEngine.Distributed(PlantSimEngine.Default(0.0)),
    aPPFD=PlantSimEngine.Distributed(PlantSimEngine.Default(0.0)),
    area=PlantSimEngine.Distributed(PlantSimEngine.Default(0.0)),
    sky_fraction=PlantSimEngine.Distributed(PlantSimEngine.Default(0.0)),
)

@inline _output_declarations(::Val{:coupling}) = _COUPLING_OUTPUTS
@inline _output_declarations(::Val{:full}) = _FULL_OUTPUTS

function _output_declarations(::Val{Names}) where {Names}
    return NamedTuple{Names}(map(Names) do name
        name === :light_vector ?
            PlantSimEngine.Distributed(PlantSimEngine.Default(zero(ArchimedLight._LightVector))) :
            getproperty(_FULL_OUTPUTS, name)
    end)
end

Base.@constprop :aggressive function ArchimedLight.archimed_light_outputs(
    schema::Union{Symbol,Tuple}=:coupling,
)
    return _output_declarations(_output_schema(schema))
end

const _LightOutputColumns = NamedTuple{
    _FULL_OUTPUT_NAMES,
    NTuple{length(_FULL_OUTPUT_NAMES),Vector{Float64}},
}

struct _TargetMapping
    target_ids::Vector{PlantSimEngine.ObjectId}
    metadata::ArchimedLight.LightComponentMetadata
    component_to_target::Vector{Int}
    target_radiative_area::Vector{Float64}
end

struct _PreparedDistributedLight{Mappings,Columns}
    scene::PlantGeom.SceneGeometry
    scene_revision::Int
    result_metadata::ArchimedLight.LightComponentMetadata
    owner_map::AbstractDict{
        PlantGeom.SourceOwnerKey,
        PlantSimEngine.ObjectId,
    }
    runtime_model::WeakRef
    execution_id::PlantSimEngine.ObjectId
    model_revision::Int
    environment_revision::Int
    mappings::Mappings
    columns::Columns
    power_scratch::Union{Nothing,Vector{Float64}}
    shortwave_scratch::Union{Nothing,Vector{Float64}}
end

mutable struct _ArchimedLightModel{S,SP,SR,OR,Schema,Cache} <:
               AbstractLight_InterceptionModel
    simulation::S
    scene_provider::SP
    source_roots::SR
    object_resolver::OR
    par_energy_to_photon::Float64
    runtime_cache::Union{Nothing,Cache}
end

function ArchimedLight.ArchimedLightModel(
    simulation::ArchimedLight.LightSimulation;
    output_schema::Union{Symbol,Tuple}=:coupling,
    scene_provider=nothing,
    source_roots=nothing,
    object_resolver=nothing,
    par_energy_to_photon::Real=4.57,
)
    schema = _output_schema(output_schema)
    source_roots !== nothing && object_resolver !== nothing && throw(ArgumentError(
        "`source_roots` and `object_resolver` are mutually exclusive.",
    ))
    factor = ArchimedLight._validated_par_energy_to_photon(par_energy_to_photon)
    return _archimed_light_model(
        simulation,
        scene_provider,
        source_roots,
        object_resolver,
        factor,
        schema,
    )
end

function _archimed_light_model(
    simulation::S,
    scene_provider::SP,
    source_roots::SR,
    object_resolver::OR,
    factor::Float64,
    ::Val{Schema},
) where {S,SP,SR,OR,Schema}
    cache_type = if Schema isa Tuple
        mappings = NamedTuple{Schema,NTuple{length(Schema),_TargetMapping}}
        columns = typeof(ArchimedLight._new_selected_metric_columns(Schema, 0))
        _PreparedDistributedLight{mappings,columns}
    else
        _PreparedDistributedLight{_TargetMapping,_LightOutputColumns}
    end
    return _ArchimedLightModel{
        S,
        SP,
        SR,
        OR,
        Schema,
        cache_type,
    }(
        simulation,
        scene_provider,
        source_roots,
        object_resolver,
        factor,
        nothing,
    )
end

PlantSimEngine.inputs_(::_ArchimedLightModel) = NamedTuple()
PlantSimEngine.outputs_(::_ArchimedLightModel{S,SP,SR,OR,Schema}) where {S,SP,SR,OR,Schema} =
    _output_declarations(Val(Schema))
PlantSimEngine.environment_inputs_(::_ArchimedLightModel) = (
    sun_azimuth_deg=0.0,
    sun_elevation_deg=0.0,
    Ri_PAR_f=0.0,
    Ri_NIR_f=0.0,
    direct_fraction=0.0,
)

# Only variables whose normalization boundary is unambiguous are contracted.
# The remaining diagnostic fields stay available in both output schemas but do
# not acquire a scientific contract by analogy.
const _COUPLING_CONTRACTS = (
    aPPFD=_SURFACE_PAR_PHOTON_FLUX_CONTRACT,
    Ra_SW_f=_SURFACE_IRRADIANCE_CONTRACT,
    area=_AREA_CONTRACT,
)

function PlantSimEngine.variable_contracts_(
    ::_ArchimedLightModel{S,SP,SR,OR,Schema},
) where {S,SP,SR,OR,Schema}
    Schema isa Tuple || return _COUPLING_CONTRACTS
    contracts = merge(_COUPLING_CONTRACTS, (
        light_vector=PlantSimEngine.VariableContract(
            unit=:dimensionless, basis=:organ, temporal=nothing,
            aggregation=:mean, extent=:intensive,
        ),
    ))
    return NamedTuple{filter(name -> name in Schema, keys(contracts))}(contracts)
end

@inline function _require_finite(name::Symbol, value)
    value isa Real || throw(ArgumentError(
        "ArchimedLight environment `$name` must be a real number; got $(typeof(value)).",
    ))
    result = Float64(value)
    isfinite(result) || throw(ArgumentError(
        "ArchimedLight environment `$name` must be finite; got $value.",
    ))
    return result
end

@inline function _require_closed_interval(name::Symbol, value, lower, upper)
    result = _require_finite(name, value)
    lower <= result <= upper || throw(ArgumentError(
        "ArchimedLight environment `$name` must be in [$lower, $upper]; got $value.",
    ))
    return result
end

@inline function _require_nonnegative(name::Symbol, value)
    result = _require_finite(name, value)
    result >= 0.0 || throw(ArgumentError(
        "ArchimedLight environment `$name` must be non-negative; got $value.",
    ))
    return result
end

function _validated_forcing(environment)
    hasproperty(environment, :duration) || throw(ArgumentError(
        "ArchimedLight requires PlantSimEngine's sampled environment `duration`.",
    ))
    azimuth = _require_finite(:sun_azimuth_deg, environment.sun_azimuth_deg)
    0.0 <= azimuth < 360.0 || throw(ArgumentError(
        "ArchimedLight environment `sun_azimuth_deg` must be in [0, 360); " *
        "got $(environment.sun_azimuth_deg).",
    ))
    elevation = _require_closed_interval(
        :sun_elevation_deg,
        environment.sun_elevation_deg,
        -90.0,
        90.0,
    )
    ri_par = _require_nonnegative(:Ri_PAR_f, environment.Ri_PAR_f)
    ri_nir = _require_nonnegative(:Ri_NIR_f, environment.Ri_NIR_f)
    direct = _require_closed_interval(
        :direct_fraction,
        environment.direct_fraction,
        0.0,
        1.0,
    )
    duration = try
        ArchimedLight._duration_seconds_strict(
            environment.duration;
            field_name="duration",
        )
    catch error
        error isa InterruptException && rethrow()
        throw(ArgumentError(
            "Invalid ArchimedLight environment `duration`: " *
            sprint(showerror, error),
        ))
    end
    sky = ArchimedLight.SkyState(
        azimuth,
        elevation,
        ri_par,
        ri_nir,
        direct,
        1.0 - direct,
    )
    return sky, duration
end

@inline _object_value(id::PlantSimEngine.ObjectId) = id.value

function _copy_target_ids(targets)
    ids = PlantSimEngine.object_ids(targets)
    copied = Vector{PlantSimEngine.ObjectId}(undef, length(ids))
    copyto!(copied, ids)
    return copied
end

function _validate_target_schema(targets, ::Val{Schema}) where {Schema}
    expected = _output_names(Val(Schema))
    actual = propertynames(targets.columns)
    actual == expected || throw(ArgumentError(
        "ArchimedLightModel(output_schema=$(repr(Schema))) requires the matching " *
        "distributed outputs declared by its model. Expected variables " *
        "$expected, got $actual.",
    ))
    return nothing
end

@inline function _targets(context, schema::Val{Schema}) where {Schema}
    # PSE's combined target view requires identical destination identities.
    # Explicit schemas can bind different outputs to different scales.
    if Schema isa Tuple
        views = ntuple(Val(length(Schema))) do i
            PlantSimEngine.output_targets(context, (Schema[i],))
        end
        return NamedTuple{Schema}(views)
    end
    targets = PlantSimEngine.output_targets(context, _output_names(schema))
    _validate_target_schema(targets, schema)
    return targets
end

function _source_root_entries(source_roots::Pair)
    return (source_roots,)
end

_source_root_entries(source_roots::Union{AbstractDict,NamedTuple,Base.Pairs}) =
    pairs(source_roots)
_source_root_entries(source_roots) = source_roots

_materialize_source_roots(source_roots) = collect(_source_root_entries(source_roots))

function _source_instance_ids(source_roots)
    ids = Set{Int}()
    for entry in _source_root_entries(source_roots)
        entry isa Pair || throw(ArgumentError(
            "`source_roots` must be a mapping or iterable of " *
            "`instance_id => exact_mtg_root` pairs.",
        ))
        raw_id = first(entry)
        raw_id isa Integer || throw(ArgumentError(
            "Source-root instance ids must be integers; got $(typeof(raw_id)).",
        ))
        id = Int(raw_id)
        id > 0 || throw(ArgumentError(
            "Source-root instance ids must be positive; got $id.",
        ))
        id in ids && throw(ArgumentError(
            "`source_roots` contains source instance $id more than once.",
        ))
        push!(ids, id)
    end
    return ids
end

function _resolve_source_roots(source_roots, context)
    source_roots === nothing && return nothing
    if applicable(source_roots, context)
        roots = source_roots(context)
        roots === nothing && throw(ArgumentError(
            "`source_roots(context)` returned `nothing`; expected a source-root mapping.",
        ))
        return _materialize_source_roots(roots)
    end
    return _materialize_source_roots(source_roots)
end

function _resolve_scene_from_provider(provider, context)
    provider === nothing && throw(ArgumentError(
        "PlantSimEngine topology/environment bindings changed without a coordinated " *
        "ArchimedLight scene refresh. Pass `scene_provider=context -> scene` to " *
        "ArchimedLightModel, or call `update_scene!` with the rebuilt scene before " *
        "continuing the simulation.",
    ))
    applicable(provider, context) || throw(ArgumentError(
        "`scene_provider` must be callable with the PlantSimEngine RunContext; " *
        "got $(typeof(provider)).",
    ))
    scene = provider(context)
    scene isa PlantGeom.SceneGeometry || throw(ArgumentError(
        "`scene_provider(context)` must return PlantGeom.SceneGeometry; " *
        "got $(typeof(scene)).",
    ))
    return scene
end

function _owner_keys_for_mapping(metadata, roots)
    owners = metadata.source_owner
    if roots === nothing
        return collect(owners)
    end
    instance_ids = _source_instance_ids(roots)
    selected = PlantGeom.SourceOwnerKey[]
    sizehint!(selected, length(owners))
    for owner in owners
        owner.source_instance_id in instance_ids && push!(selected, owner)
    end
    isempty(selected) && throw(ArgumentError(
        "No ArchimedLight component belongs to an instance declared by `source_roots`.",
    ))
    return selected
end

function _selected_component_mapping(metadata, owner_map, target_ids)
    target_index = Dict{PlantSimEngine.ObjectId,Int}(
        id => i for (i, id) in pairs(target_ids)
    )
    length(target_index) == length(target_ids) || throw(ArgumentError(
        "The ArchimedLight distributed-output selector resolved duplicate ObjectIds.",
    ))

    node_ids = Int[]
    owner_keys = PlantGeom.SourceOwnerKey[]
    component_areas = Float64[]
    component_to_target = Int[]
    sizehint!(node_ids, length(metadata.node_id))
    sizehint!(owner_keys, length(metadata.node_id))
    sizehint!(component_areas, length(metadata.node_id))
    sizehint!(component_to_target, length(metadata.node_id))
    target_area = zeros(Float64, length(target_ids))

    for i in eachindex(metadata.node_id)
        owner = metadata.source_owner[i]
        haskey(owner_map, owner) || continue
        object_id = owner_map[owner]
        target_position = get(target_index, object_id, 0)
        target_position == 0 && continue
        area = metadata.radiative_area[i]
        push!(node_ids, metadata.node_id[i])
        push!(owner_keys, owner)
        push!(component_areas, area)
        push!(component_to_target, target_position)
        @inbounds target_area[target_position] += area
    end

    missing_positions = findall(iszero, target_area)
    isempty(missing_positions) || throw(ArgumentError(
        "ArchimedLight cannot provide exact distributed-output coverage. " *
        "No selected radiative component maps to target ObjectId(s): " *
        join((_object_value(target_ids[i]) for i in missing_positions), ", ") * ".",
    ))
    selected_metadata = ArchimedLight.LightComponentMetadata(
        node_ids,
        owner_keys,
        component_areas,
    )
    return _TargetMapping(target_ids, selected_metadata, component_to_target, target_area)
end

function _new_output_columns(target_area)
    return merge(
        ArchimedLight._new_light_metric_columns(length(target_area)),
        (area=target_area, sky_fraction=zeros(Float64, length(target_area))),
    )
end

function _prepare_output_buffers(metadata, owner_map, targets)
    mapping = _selected_component_mapping(metadata, owner_map, _copy_target_ids(targets))
    return mapping, _new_output_columns(mapping.target_radiative_area), nothing, nothing
end

function _prepare_output_buffers(metadata, owner_map, targets::NamedTuple{Names}) where {Names}
    # Share a mapping between variables with the same ordered ObjectIds.
    # Only IDs are copied. The PSE views are borrowed for one invocation.
    by_ids = Dict{Vector{PlantSimEngine.ObjectId},_TargetMapping}()
    mappings = map(targets) do view
        ids = _copy_target_ids(view)
        get!(by_ids, ids) do
            _selected_component_mapping(metadata, owner_map, ids)
        end
    end
    columns = NamedTuple{Names}(map(Names) do name
        count = length(getproperty(mappings, name).target_ids)
        only(values(ArchimedLight._new_selected_metric_columns((name,), count)))
    end)
    power = :light_vector in Names ? zeros(length(columns.light_vector)) : nothing
    shortwave = :Ra_SW_f in Names ? similar(columns.Ra_SW_f) : nothing
    return mappings, columns, power, shortwave
end

function _prepare_distributed_light(
    model::_ArchimedLightModel,
    context,
    targets,
    scene,
    execution_id,
    model_revision::Int,
    environment_revision::Int,
)
    # The presets include sky visibility. Custom schemas can skip it entirely.
    needs_sky = !(targets isa NamedTuple) || hasproperty(targets, :sky_fraction)
    if needs_sky && !model.simulation.options.include_sky_fraction
        ArchimedLight.update_options!(
            model.simulation,
            ArchimedLight.LightOptions(model.simulation.options; include_sky_fraction=true),
        )
    end
    light_cache = ArchimedLight._ensure_light_cache!(model.simulation)
    metadata = light_cache.component_metadata
    metadata === nothing && throw(ArgumentError(
        "ArchimedLight cannot publish identity-keyed organ outputs because the " *
        "prepared scene has incomplete source-owner metadata.",
    ))

    roots = _resolve_source_roots(model.source_roots, context)
    owner_keys = _owner_keys_for_mapping(metadata, roots)
    owner_map = PlantGeom.compile_source_owner_map(
        scene,
        context;
        owner_keys=owner_keys,
        source_roots=roots,
        object_resolver=model.object_resolver,
    )
    mappings, columns, power, shortwave = _prepare_output_buffers(metadata, owner_map, targets)
    return _PreparedDistributedLight(
        scene,
        PlantGeom.scene_version(scene),
        metadata,
        owner_map,
        WeakRef(PlantSimEngine.runtime_model(context)),
        execution_id,
        model_revision,
        environment_revision,
        mappings,
        columns,
        power,
        shortwave,
    )
end

function _run_distributed_light!(
    model::_ArchimedLightModel{S,SP,SR,OR,Schema},
    ::Nothing,
    environment,
    context,
) where {S,SP,SR,OR,Schema}
    targets = _targets(context, Val(Schema))
    sky, duration = _validated_forcing(environment)
    runtime = PlantSimEngine.runtime_model(context)
    model_revision = PlantSimEngine.Advanced.model_revision(runtime)
    environment_revision = PlantSimEngine.Advanced.environment_revision(runtime)
    execution_id = context.object_id
    cache = _prepare_distributed_light(
        model,
        context,
        targets,
        model.simulation.scene,
        execution_id,
        model_revision,
        environment_revision,
    )
    model.runtime_cache = cache
    return _run_light_and_publish!(model, cache, targets, sky, duration)
end

function _prepared_distributed_light_cached!(
    model::_ArchimedLightModel,
    context,
    targets,
    cache::_PreparedDistributedLight,
    execution_id,
    model_revision::Int,
    environment_revision::Int,
)
    runtime = PlantSimEngine.runtime_model(context)
    if cache.runtime_model.value !== runtime
        throw(ArgumentError(
            "One ArchimedLightModel kernel instance cannot be shared by distinct " *
            "PlantSimEngine CompositeModels. Construct one kernel per Scene " *
            "application and runtime model.",
        ))
    end
    if cache.execution_id != execution_id
        throw(ArgumentError(
            "One ArchimedLightModel kernel instance cannot execute on multiple Scene " *
            "objects. It first ran on ObjectId $(_object_value(cache.execution_id)) " *
            "and is now being reused on $(_object_value(execution_id)). Construct one " *
            "kernel per Scene application.",
        ))
    end

    scene = model.simulation.scene
    coordinated_scene_change = false
    if scene !== cache.scene
        ArchimedLight.update_scene!(model.simulation, scene)
        coordinated_scene_change = true
    elseif PlantGeom.scene_version(scene) != cache.scene_revision
        # A topology-version bump does not prove that the merged radiative
        # geometry was rebuilt. Require the provider to return (or explicitly
        # affirm) the SceneGeometry prepared for this generation.
        scene = _resolve_scene_from_provider(model.scene_provider, context)
        ArchimedLight.update_scene!(model.simulation, scene)
        coordinated_scene_change = true
    end
    revisions_changed =
        model_revision != cache.model_revision ||
        environment_revision != cache.environment_revision
    if revisions_changed && !coordinated_scene_change
        scene = _resolve_scene_from_provider(model.scene_provider, context)
        # A provider may explicitly affirm that an unrelated runtime revision
        # did not change the scene. Preserve the expensive radiative cache in
        # that case while still rebuilding owner/target bindings below.
        if scene !== cache.scene ||
           PlantGeom.scene_version(scene) != cache.scene_revision
            ArchimedLight.update_scene!(model.simulation, scene)
        end
        coordinated_scene_change = true
    end

    if coordinated_scene_change
        cache = _prepare_distributed_light(
            model,
            context,
            targets,
            scene,
            execution_id,
            model_revision,
            environment_revision,
        )
        model.runtime_cache = cache
        return cache
    end

    # A direct update_models!/update_options! call invalidates ArchimedLight's
    # numerical cache without changing PSE or scene revisions.
    light_cache = ArchimedLight._ensure_light_cache!(model.simulation)
    metadata_changed = light_cache.component_metadata !== cache.result_metadata
    owner_map_current = PlantGeom.source_owner_map_iscurrent(cache.owner_map, scene, context)
    if metadata_changed || !owner_map_current
        if !owner_map_current &&
           model_revision == cache.model_revision &&
           PlantGeom.scene_version(scene) == cache.scene_revision
            throw(ArgumentError(
                "The cached ArchimedLight source-owner mapping became stale without " *
                "a coordinated scene or PlantSimEngine revision change.",
            ))
        end
        cache = _prepare_distributed_light(
            model,
            context,
            targets,
            scene,
            execution_id,
            model_revision,
            environment_revision,
        )
        model.runtime_cache = cache
    end
    return cache
end

@noinline function _refresh_distributed_light_and_run!(
    model::_ArchimedLightModel,
    cache::_PreparedDistributedLight,
    context,
    targets,
    sky,
    duration,
    execution_id,
    model_revision::Int,
    environment_revision::Int,
)
    refreshed = _prepared_distributed_light_cached!(
        model,
        context,
        targets,
        cache,
        execution_id,
        model_revision,
        environment_revision,
    )
    return _run_light_and_publish!(
        model,
        refreshed,
        targets,
        sky,
        duration,
    )
end

function _run_distributed_light!(
    model::_ArchimedLightModel{S,SP,SR,OR,Schema},
    cache::_PreparedDistributedLight,
    environment,
    context,
) where {S,SP,SR,OR,Schema}
    targets = _targets(context, Val(Schema))
    sky, duration = _validated_forcing(environment)
    runtime = PlantSimEngine.runtime_model(context)
    execution_id = context.object_id
    if cache.runtime_model.value !== runtime
        throw(ArgumentError(
            "One ArchimedLightModel kernel instance cannot be shared by distinct " *
            "PlantSimEngine CompositeModels. Construct one kernel per Scene " *
            "application and runtime model.",
        ))
    end
    if cache.execution_id != execution_id
        throw(ArgumentError(
            "One ArchimedLightModel kernel instance cannot execute on multiple Scene " *
            "objects. It first ran on ObjectId $(_object_value(cache.execution_id)) " *
            "and is now being reused on $(_object_value(execution_id)). Construct one " *
            "kernel per Scene application.",
        ))
    end

    model_revision = PlantSimEngine.Advanced.model_revision(runtime)
    environment_revision = PlantSimEngine.Advanced.environment_revision(runtime)
    scene = model.simulation.scene
    revision_changed =
        model_revision != cache.model_revision ||
        environment_revision != cache.environment_revision
    scene_changed =
        scene !== cache.scene ||
        PlantGeom.scene_version(scene) != cache.scene_revision
    if scene_changed || revision_changed
        return _refresh_distributed_light_and_run!(
            model,
            cache,
            context,
            targets,
            sky,
            duration,
            execution_id,
            model_revision,
            environment_revision,
        )
    end

    # Direct ArchimedLight model/option updates invalidate this cache without a
    # PlantSimEngine revision. Inspect the already prepared cache by identity;
    # `run_light` performs the ordinary lazy ensure below.
    light_cache = model.simulation.cache
    metadata_changed =
        light_cache === nothing ||
        light_cache.scene_face2node !== scene.face2node ||
        light_cache.component_metadata !== cache.result_metadata
    owner_map_current = PlantGeom.source_owner_map_iscurrent(
        cache.owner_map,
        scene,
        context,
    )
    if metadata_changed || !owner_map_current
        if !owner_map_current
            throw(ArgumentError(
                "The cached ArchimedLight source-owner mapping became stale without " *
                "a coordinated scene or PlantSimEngine revision change.",
            ))
        end
        return _refresh_distributed_light_and_run!(
            model,
            cache,
            context,
            targets,
            sky,
            duration,
            execution_id,
            model_revision,
            environment_revision,
        )
    end

    return _run_light_and_publish!(model, cache, targets, sky, duration)
end

function _publish_light_step!(
    model::_ArchimedLightModel,
    cache::_PreparedDistributedLight,
    targets,
    step,
)
    step.component_metadata === cache.result_metadata || throw(ArgumentError(
        "ArchimedLight returned a result from another scene generation; no organ " *
        "status was modified.",
    ))
    if cache.mappings isa NamedTuple
        return _publish_selected!(model, cache, targets, step)
    end
    mapping = cache.mappings
    sky_fraction = step.sky_fraction
    sky_fraction === nothing && throw(ArgumentError(
        "ArchimedLight did not compute the required `sky_fraction` output; " *
        "no organ status was modified.",
    ))
    # Validate exact selected-component coverage before publishing any outputs.
    for node_id in mapping.metadata.node_id
        haskey(sky_fraction, node_id) || throw(ArgumentError(
            "ArchimedLight sky_fraction is missing component $node_id; " *
            "no organ status was modified.",
        ))
        value = sky_fraction[node_id]
        isfinite(value) && value >= 0.0 || throw(ArgumentError(
            "ArchimedLight sky_fraction must be finite and non-negative; " *
            "got $value for component $node_id. No organ status was modified.",
        ))
    end
    ArchimedLight._mean_owner_metric!(
        cache.columns.sky_fraction,
        sky_fraction,
        mapping.metadata.node_id,
        mapping.component_to_target,
        mapping.metadata.radiative_area,
        mapping.target_radiative_area,
    )
    ArchimedLight._fill_aggregated_metric_columns!(
        cache.columns,
        step,
        mapping.metadata,
        mapping.component_to_target,
        mapping.target_radiative_area,
    )
    ArchimedLight._derive_light_coupling_columns!(
        cache.columns,
        model.par_energy_to_photon,
    )
    PlantSimEngine.assign_outputs!(targets, mapping.target_ids, cache.columns)
    return nothing
end

@inline function _check_output_conversions(destination, column)
    # A caller may preallocate organ status with a different numeric type.
    # For default status fields this check disappears at compile time.
    T = eltype(destination)
    eltype(column) <: T && return nothing
    for value in column
        convert(T, value)
    end
    return nothing
end

function _check_output_conversions(destination::PlantSimEngine.Advanced.ObjectRefVector, column)
    # Mixed destination types are stored as individual typed references.
    for (reference, value) in zip(parent(destination), column)
        convert(eltype(reference), value)
    end
    return nothing
end

function _publish_selected!(model, cache, targets::NamedTuple{Names}, step) where {Names}
    # Validate and aggregate all selected components into private buffers
    # before publishing the first value. Each variable has its own identity
    # order, even when multiple destination sets happen to have equal length.
    ntuple(Val(length(Names))) do i
        name = Names[i]
        mapping = cache.mappings[i]
        scratch = name === :light_vector ? cache.power_scratch :
                  name === :Ra_SW_f ? cache.shortwave_scratch : nothing
        ArchimedLight._fill_selected_metric_columns!(
            NamedTuple{(name,)}((cache.columns[i],)),
            step,
            mapping.metadata.node_id,
            mapping.component_to_target,
            mapping.metadata.radiative_area,
            mapping.target_radiative_area,
            model.par_energy_to_photon,
            scratch,
        )
        _check_output_conversions(only(values(targets[i].columns)), cache.columns[i])
        nothing
    end
    ntuple(Val(length(Names))) do i
        PlantSimEngine.assign_outputs!(
            targets[i],
            cache.mappings[i].target_ids,
            NamedTuple{(Names[i],)}((cache.columns[i],)),
        )
        nothing
    end
    return nothing
end

function _run_light_and_publish!(
    model::_ArchimedLightModel,
    cache::_PreparedDistributedLight,
    targets,
    sky,
    duration,
)
    # All forcing, identity mapping, and exact target coverage checks occur
    # before the numerical solver. Status publication remains the final step.
    step = if hasproperty(cache.mappings, :light_vector)
        ArchimedLight.run_light(
            model.simulation, sky;
            step_duration_seconds=duration,
            light_vector_nodes=cache.mappings.light_vector.metadata.node_id,
        )
    else
        ArchimedLight.run_light(model.simulation, sky; step_duration_seconds=duration)
    end
    _publish_light_step!(model, cache, targets, step)
    return nothing
end

function PlantSimEngine.run!(
    model::_ArchimedLightModel{S,SP,SR,OR,Schema},
    status,
    environment,
    constants,
    context,
) where {S,SP,SR,OR,Schema}
    return _run_distributed_light!(
        model,
        model.runtime_cache,
        environment,
        context,
    )
end

end
