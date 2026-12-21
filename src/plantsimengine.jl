"""
    ArchimedLightModel(simulation::LightSimulation; output_schema=:coupling, kwargs...)

Build the PlantSimEngine kernel that runs one ArchimedLight simulation at
scene scale and publishes identity-keyed results to declared organ targets.

This method is available when PlantSimEngine is loaded. Use a
`PlantSimEngine.ModelSpec` to choose the application target, distributed
destinations, cadence and ordering.

Use the `:coupling` or `:full` preset for a single set of destination organs.
To publish different variables on different organs, pass a tuple of output
names and bind each name to exactly one selector. For example, with a prepared
simulation and an `object_resolver` mapping scene owners to organ IDs,

```julia
kernel = ArchimedLightModel(
    simulation;
    output_schema=(:aPPFD, :Ri_PAR_0_f, :light_vector),
    object_resolver=object_resolver,
)
writer = ModelSpec(
    kernel; name=:archimed_light, on=One(scale=:Scene),
    outputs_to=(
        OutputTo(Many(scale=:Leaf, within=SceneScope()); vars=(:aPPFD,)),
        OutputTo(Many(scale=:Bud, within=SceneScope()); vars=(:Ri_PAR_0_f, :light_vector)),
    ),
)
```

The whole scene contributes to shading in one light calculation per step.
Only components mapped to the selected buds need directional accumulation.
Each selected organ must have radiative geometry in the scene. The adapter
enables `include_sky_fraction` when the schema requests `:sky_fraction`.
To share a variable between leaves and buds, bind it once using
`Many(scale=(:Leaf, :Bud), within=SceneScope())`.
See [`archimed_light_outputs`](@ref) for units and aggregation.
"""
function ArchimedLightModel end

"""
    archimed_light_outputs([schema=:coupling])

Return the `Distributed(Default(value))` declarations used by
`PlantSimEngine.outputs_` for an [`ArchimedLightModel`](@ref) output schema.
`:coupling` contains the variables normally consumed by organ-scale physiology.
`:full` additionally publishes all initial/total PAR/NIR flux and energy
metrics. A nonempty tuple selects any distinct names from the full schema
and optionally `:light_vector`.

Both presets publish `area` in m², the sum of the geometric mesh areas mapped
to each destination organ. This is the area used to normalize the published
radiation fluxes. The raster projection correction does not change it.
`aPPFD` and `Ra_SW_f` use the shared `:surface_area` contract basis, so they
connect directly to physiology using this same reference area.
The separate [`component_values`](@ref) table API names this quantity
`radiative_mesh_area`.

Both presets also publish dimensionless `sky_fraction`, the mesh-area-weighted
mean of `LightStepResult.sky_fraction` over each organ's components. This
preserves the solver's existing mean-visible-projected-area convention without
rescaling it. It remains available under zero incident radiation.

`light_vector` works with CPU and GPU raster backends. It is a dimensionless
`SVector{3,Float64}` pointing toward the visible sun and sky in scene
coordinates. It averages directions over the organ's components using
incident direct and diffuse sky PAR power as weights. Its norm reflects
directional concentration. It is zero when no sky PAR reaches the organ.

Bind a single destination set with `outputs_to=(OutputTo(selector),)`.
For several sets, use an explicit schema and group variable names in
`OutputTo(...; vars=...)`.

This method is provided when PlantSimEngine is loaded.
"""
function archimed_light_outputs end
