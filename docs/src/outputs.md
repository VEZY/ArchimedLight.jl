# Outputs

Triangle simulations expose light results in three increasingly concrete forms:

1. in memory as `LightBudget`
2. attached back onto MTG nodes as ARCHIMED-style attributes
3. written to disk when you export the enriched scene

This page documents those three layers and the ARCHIMED-style CSV outputs.
Voxel results use the same metric selectors through
`light_metric_values(scene, result, selector)`; see
[From Triangles To Voxels](triangles_to_voxels.md) and the
[voxel workflow](voxel_interception.md) for their array and table outputs.

## 1. In-Memory Outputs: `LightBudget`

The core output of `run_light` for one meteo row is shown below. This example
uses 1 cm pixels, requests sky visibility and records the direction of
incoming light on coffee metamers.

```@example outputs
using ArchimedLight

repo_root = normpath(joinpath(dirname(pathof(ArchimedLight)), ".."))
config = joinpath(repo_root, "example_2", "config.yml")
sim, meteo = read_simulation(config)
update_options!(sim, LightOptions(sim.options; pixel_size=0.01, include_sky_fraction=true))
row = first(meteo)
step = run_light(sim, row; light_vector_nodes=(:Metamer,))
budget = step.budget;
```

The main grouped fields are:

- `budget.incident_flux`
- `budget.incident_energy`
- `budget.absorbed_flux`
- `budget.absorbed_energy`

Each one is then split into:

- `initial`: first-order interception only
- `total`: first-order plus scattering

and by waveband, for example:

- `par`
- `nir`

Typical accesses:

```@example outputs
budget.incident_flux.initial.par;
budget.incident_flux.total.par;
budget.absorbed_energy.total.nir;
```

Each leaf of that structure is a dictionary keyed by node id.

For artificial emitters, `step.first_order.emitter_escaped_power.par` and
`.nir` report emitted power which left the represented scene without a
geometric hit. These dictionaries are keyed by emitting source node. Together
with emitter-contributed incident power, they provide the explicit
received-plus-escaped power closure (in `W`) described in
[Artificial Light Emitters](theory_scattering.md#artificial-light-emitters).
Virtual sensors are non-consuming observations: their reported incident power
is not subtracted from the ray and is excluded from this physical
received-plus-escaped closure. A sensor may therefore report the same ray that
is subsequently received by a physical component or escapes the scene.
`first_order.incident_power` combines artificial emitters with sky and sun
sources. To verify the closure from public fields, external sky/sun input must
be zero and incident power must be summed over physical (non-sensor) receivers;
sensor entries are observations, not consumed power. The emitter transfer is
accounted separately before it is merged into total incident power.
`emitter_escaped_power` exposes instantaneous PAR and NIR power. The integrated
step budget exposes every emitted band, including custom bands, through
`step.budget.emitter_escaped_energy_per_band[band]`. For PAR and NIR this is the
corresponding escaped power multiplied by the step duration in seconds.

### Longwave sky-view factor

`step.sky_fraction` gives the dimensionless geometric view of an isotropic upper
hemisphere for each triangle-mesh component, on the two-face convention used by
Monteith. For each sky sector, ArchimedLight multiplies the visible horizontal
projected area by `2 * sector.weight * sector.direction[3]`. It sums those areas
and divides by the component's true one-sided mesh area. The explicit sun is
excluded. Scene surfaces are opaque for this calculation and virtual sensors
retain their non-blocking behavior. Shortwave forcing, scattering, material
transmission and emitter power do not enter the calculation.

ArchimedLight keeps the raw solid-angle weights and bounds the final fraction
to `[0, 1]` after dividing by the component area. This leaves projected areas
and shortwave PAR and NIR budgets unchanged. With a single zenith sector, for
example, the raw estimate for an exposed horizontal leaf is 2 with exact
projected areas. The reported `sky_fraction` is 1.

A value of 1 can therefore hide a coarse sky grid or a pixel that covers more
area than the leaf. Check convergence with smaller pixels and more sky
directions. [The Area-Ratio Correction](@ref) applies to both interception
and sky view, even when shortwave forcing is zero. It can reduce the weight
of an oversized pixel, but cannot recover a leaf missed in other directions.

Set `LightOptions(include_sky_fraction=true)` to retain the values. YAML
`component_variables.sky_fraction: true` and `opf_variables.sky_fraction: true`
enable the same option. The PlantSimEngine adapter requests the field for its
organ outputs. On the [GPU raster backend](gpu_backends.md), the device
counts visible pixels during the sky projections and the host combines the
reduced areas with the sector weights. Leaving the option disabled skips
this calculation and its dedicated device buffer.

If `write_component_values` needs the column and the result lacks it, the
exporter reuses compatible cached visibility or reconstructs it from the
geometry on the CPU. Enable the option before simulation to avoid a late
projection. Voxel results do not provide this field.

## 2. Query Values By Scene Metadata

`light_metric_values` combines a light result with its scene metadata and
returns a Tables.jl-compatible column table:

```@example outputs
coffee_leaves = light_metric_values(
    sim,
    step,
    :absorbed_par_energy;
    species="coffee",
    object_id=1,
    symbol=:Leaf,
)

propertynames(coffee_leaves)
```

The table includes the timestep, runtime and source node identifiers, object
and output grouping identifiers, group/type, MTG symbol and scale, and the
selected `value`. A series produces the same columns in long form:

```@example outputs
coffee_series = light_metric_values(
    sim,
    [step],
    :Ra_PAR_q;
    species="coffee",
)

unique(coffee_series.step_number)
```

All filters combine. `group` and `species` are aliases, `object_id` identifies
one placed scene object, `source_topology_id` identifies its source component,
and `node_ids` accepts one runtime node id or a collection. `symbol`, `scale`,
`type`, exact `attributes`, and a custom `where` node predicate provide
progressively more specific selection.

Selections can be reused:

```@example outputs
leaf_ids = light_node_ids(sim; species="coffee", symbol=:Leaf)
leaf_par = light_metric_values(sim, step, :Ra_PAR_q; node_ids=leaf_ids)
leaf_nir = light_metric_values(sim, step, :Ra_NIR_q; node_ids=leaf_ids)
length(leaf_par.value) == length(leaf_nir.value)
```

Use `reduce=sum` for a total. For example, these compute the whole-scene
absorbed PAR and the plant-only total after excluding paving:

```@example outputs
scene_absorbed_par = light_metric_values(
    sim,
    step,
    :absorbed_par_energy;
    reduce=sum,
)

plant_ids = setdiff(
    light_node_ids(sim),
    light_node_ids(sim; group="pavement"),
)
plant_absorbed_par = light_metric_values(
    sim,
    step,
    :absorbed_par_energy;
    node_ids=plant_ids,
    reduce=sum,
)

scene_absorbed_par >= plant_absorbed_par
```

Adding `by`, such as `by=:object_id` or `by=(:group, :type)`, returns a grouped
table. For a series, `step_number` is retained automatically. `sink=DataFrame`
can materialize detailed or grouped results when DataFrames.jl is loaded.

Summing per-component energy (`*_energy` or historical `*_q`) gives an energy
total. Flux values are normalized independently by each component's area, so
their direct sum generally is not a meaningful scene-scale flux.

### Choose columns by organ type

In the coffee scene, keep absorbed photon flux density on leaves and
first-order incident PAR irradiance and light direction on metamers. Use
the display names from `unique(step.node_metadata.type)` as the keys of a
named tuple. All other components still participate in the light calculation.

```@example outputs
selection = (Leaf=(:aPPFD,), Metamer=(:Ri_PAR_0_f, :light_vector))
tables = component_values(step; outputs=selection)
(leaf=propertynames(tables.Leaf), metamer=propertynames(tables.Metamer))
```

Each table keeps its component identities and `radiative_mesh_area`.
Leave `store_node_metadata=true` to select by type. For one row per botanical
owner, pass `level=:source_owner` when each owner has a single component type.
The tables retain components with positive radiative area. The scene CSV
also preserves zero-area geometry, including 17 metamers in this example.

Both CPU and GPU raster backends record directions only when requested during
`run_light`. Here `light_vector_nodes=(:Metamer,)` selects the receivers.
Each `light_vector` points toward the visible sun and sky in scene coordinates.
It averages unit directions weighted by direct and diffuse sky PAR power,
excluding scattering and artificial emitters. Its length approaches one for a
single light source and is zero in darkness. Use `Ri_PAR_0_f` for irradiance
in W m⁻². For model coupling, see [PlantSimEngine](plantsimengine.md).

### Voxel Individuals, Organs And Ground

Voxel results use the same selectors, `reduce`, `by` and `sink` conventions.
The default `domain=:vegetation` returns one row per voxel. Filtering by
`individual_id` or `organ`, or grouping by either, selects the retained
individual/organ contributions instead:

```julia
leaf_apar = light_metric_values(voxel_scene, voxel_result, :Ra_PAR_q;
    individual_id=12, organ=:leaf, reduce=sum)
individual_budget = light_metric_values(voxel_scene, voxel_series, :Ra_PAR_q;
    reduce=sum, by=(:individual_id, :organ))
soil_budget = light_metric_values(voxel_scene, voxel_series, :Ra_PAR_q;
    domain=:ground, reduce=sum, by=:material_id)
```

These call shapes require an attributed JSONL result for individual/organ
queries. IDs retain their input type: positive integers are stored as `Int`,
and text IDs as `String`. Each scene uses one ID type; filters must match it.
`individual_id=(nothing,)` selects unattributed vegetation. Spatial voxel
filters can further restrict these rows.
Ground rows instead expose `patch_id`, `material_id` and `surface_area`.

Triangle queries include every geometric component, including ground. A voxel
query includes only its selected domain: add vegetation and ground **energy**
totals explicitly when a whole-scene absorption total is needed. Ground fluxes
use soil surface area, while vegetation fluxes use plant area. The
[tree tutorial](voxel_tree_tutorial.md#Query-Vegetation-And-Ground) gives a
complete runnable example.

### Dynamic scenes

Each result retains a lightweight node metadata snapshot by default. All steps
computed without changing the scene share the same snapshot. After
`update_scene!`, the next result receives a new snapshot, allowing one series
to contain several runtime node-id layouts safely:

```julia
steps = LightStepResult[]
for (new_scene, row) in zip(scenes, meteo)
    update_scene!(sim, new_scene)
    push!(steps, run_light(sim, row))
end

second_coffee_leaf = light_metric_values(
    sim,
    steps,
    :absorbed_par_energy;
    species="coffee",
    object_id=2,
    source_topology_id=42,
)
```

The stable component identity is normally `(object_id, source_topology_id)`;
runtime `node_id` remains local to one scene version. To retain additional
scalar identifiers, construct options with
`node_metadata_attributes=(:organ_id, ...)` and filter with
`attributes=(organ_id=...,)`. Set `store_node_metadata=false` when results are
queried immediately and minimum retained memory is more important.

## 3. Attached Outputs: ARCHIMED Attribute Names

The convenience layer for visual inspection is `attach_light_step!`:

```@example outputs
attach_light_step!(
    sim.scene,
    step;
    fields=[:incident_par_flux, :incident_par_energy, :absorbed_par_energy],
);
```

The default mappings are:

| Field selector | Attached attribute |
| --- | --- |
| `:area` | `area` |
| `:incident_par_initial_flux` | `Ri_PAR_0_f` |
| `:incident_nir_initial_flux` | `Ri_NIR_0_f` |
| `:incident_par_flux` | `Ri_PAR_f` |
| `:incident_nir_flux` | `Ri_NIR_f` |
| `:incident_par_initial_energy` | `Ri_PAR_0_q` |
| `:incident_nir_initial_energy` | `Ri_NIR_0_q` |
| `:incident_par_energy` | `Ri_PAR_q` |
| `:incident_nir_energy` | `Ri_NIR_q` |
| `:absorbed_par_initial_flux` | `Ra_PAR_0_f` |
| `:absorbed_nir_initial_flux` | `Ra_NIR_0_f` |
| `:absorbed_par_flux` | `Ra_PAR_f` |
| `:absorbed_nir_flux` | `Ra_NIR_f` |
| `:absorbed_shortwave_flux` | `Ra_SW_f` (`Ra_PAR_f + Ra_NIR_f`) |
| `:absorbed_par_initial_energy` | `Ra_PAR_0_q` |
| `:absorbed_nir_initial_energy` | `Ra_NIR_0_q` |
| `:absorbed_par_energy` | `Ra_PAR_q` |
| `:absorbed_nir_energy` | `Ra_NIR_q` |
| `:sky_fraction` | `sky_fraction` |

The meaning follows the historical ARCHIMED naming:

- `area`: prepared object surface area in `m^2`
- `Ri`: intercepted radiation
- `Ra`: absorbed radiation
- `_0_`: first-order only
- no `_0_`: after scattering has been added
- `_f`: irradiance-like quantity in `W m^-2`
- `_q`: energy per component and per step in `J`

Shortwave radiation is the sum of its PAR and NIR wavebands. In particular,
`Ra_SW_f` is **not** an alias for `Ra_NIR_f`. The typed component and
source-owner tables derive it as

```math
Ra\_SW\_f = Ra\_PAR\_f + Ra\_NIR\_f.
```

The table also derives `aPPFD` from absorbed PAR using the requested
PAR-energy-to-photon conversion factor:

```@example outputs
owner_light = component_values(step; level=:source_owner)
all(isapprox.(
    owner_light.Ra_SW_f,
    owner_light.Ra_PAR_f .+ owner_light.Ra_NIR_f,
))
```

If a downstream package reads attributes attached to the scene, attach the PAR
and NIR values under distinct names. Request `:absorbed_shortwave_flux` to
attach their sum as `Ra_SW_f`. The historical
`Dict(:absorbed_nir_flux => :Ra_SW_f)` mapping remains accepted and now
produces the same PAR+NIR sum, with a deprecation warning.

## 4. Disk Outputs: Exported Scenes

Once results are attached, you can export the enriched scene:

```@example outputs
scene_path = joinpath(mktempdir(), "scene_with_light.opf")
write_scene(scene_path, sim.scene)
isfile(scene_path)
```

Supported export formats are:

- `.ops`
- `.opf`
- `.gwa`

The export path determines the format.

This is currently the main disk output mechanism of `ArchimedLight.jl`: attach node attributes, then write the scene back out.

## Example Output Images

![Scene before colouring](assets/example_simpleplant_scene.png)

![Scene coloured by intercepted PAR](assets/example_simpleplant_scene_ri_par_q.png)

## ARCHIMED-Style CSV Tables

The public writer produces `component_values.csv`. Historical fixture datasets
and internal regression tools may also contain files such as:

- `component_values.csv`
- `scene_values.csv`
- `summary.csv`

The example writes a fresh `component_values.csv` on demand, while the regression
and release harnesses under `test/` keep their own isolated reference data.

### `component_values.csv`

Component-scale outputs, typically one row per scene node and step.
Common columns are:

- `step_number`
- `object_id`
- `source_topology_id`
- `group`
- `type`
- `area`
- `Ri_*`
- `Ra_*`

You can write this table from already-computed results:

```@example outputs
series = run_light(sim, meteo)
component_path = joinpath(mktempdir(), "component_values.csv")
write_component_values(component_path, sim, series)
isfile(component_path)
```

`step_index_base=0` is available for compatibility with historical harness
outputs.

Pass the same `selection` to export the leaf and metamer rows from the
single step above. The CSV keeps identity and geometry columns. A metric
left out for one type has blank cells on its rows. The three vector columns
are `light_vector_x`, `light_vector_y` and `light_vector_z`.

```@example outputs
mktempdir() do dir
    path = joinpath(dir, "coffee.csv")
    write_component_values(path, sim, step; outputs=selection)
    readline(path)
end
```

### `scene_values.csv`

Scene-scale summary per meteo step.

### `summary.csv`

Grouped aggregation, usually by item, group, and type.

## Which Output Form Should You Use

- use `LightBudget` when staying inside Julia
- use `attach_light_step!` when you want visual inspection or downstream scene export
- use `component_values.csv` when you need a portable component-scale table
