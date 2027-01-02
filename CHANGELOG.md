# Changelog

## Unreleased

### Added

- Use `zenith_areas(sim)` to find the horizontal area of each surface
  exposed to vertical rain. Triangle simulations retain first contact
  when projecting the zenith, even with `cache_radiation=false`.

## v0.5.0

### Added

- Compare first interception and repeated scattering with an independent
  Julia Monte Carlo tracer on seven periodic scenes. The validation scripts
  run in the test environment. They add no runtime dependency.

### Changed

- Triangle simulations now default to `area_ratio=false` in Julia and YAML.
  Set `area_ratio=true` in `LightOptions` or `area_ratio: true` in `config.yml`
  to restore the previous projected-area weighting. The correction can
  improve individual leaf estimates at the cost of the plot energy balance.

### Fixed

- Apply consistent rounding across periodic boundaries, count shared edges
  once and evaluate depth at the point used to test triangle coverage.
  Interception and scattering can change even with an explicit `area_ratio`.
- Bound the final `sky_fraction` to [0, 1]. The `area_ratio` setting affects
  both interception and sky view. Clamping the fraction leaves shortwave
  energy budgets unchanged.

## v0.4.3

### Changed

- Reuse CPU hit buffers across directions in finite scenes with full
  intersection stacks. Automatic storage allocates blocks of 16 adjacent
  pixels as needed and indexes individual occupied pixels on large grids.
  Standalone projections keep independent storage.
- Process independent sky sectors in parallel for eligible finite CPU scenes.
  Preserve the order of sector accumulation and the visibility of sensors.
  Other scenes continue to use the general projector.
- Grow GPU face buffers on demand for large eligible finite projections.
  Retry a direction before accumulating its result and preserve the configured
  hit and tile capacity limits.
- Resolve inherited scene attributes in one traversal when checking for
  existing ground and summarizing scene objects.

### Fixed

- Count retained scattering responses incrementally and prioritize PAR and
  NIR answers over reusable GPU buffers. Large fixed skies can now reuse
  responses that fit the cache even when a persistent device upload would
  exceed the memory budget. The default limit remains 512 MiB.

## v0.4.2

### Changed

- Reuse CPU sky projections for `sky_fraction` within a time step, even with
  `cache_radiation=false`. Transmitting surfaces and one-sided ground keep
  their distinct longwave visibility calculation.
- Reuse GPU scene data when a projected image needs more space. For finite
  scenes, size the pixel and tile buffers for the remaining sky directions
  at the first resize. This avoids rebuilding the scene for each larger
  projection.

### Fixed

- Separate disk pixel tables by `debug_drop_leading_hit` settings so that
  debug edits cannot affect normal projections. With `cache_pixel_table=true`
  existing disk tables are rebuilt on first use.

## v0.4.1

### Changed

- Support PlantSimEngine 0.16 alongside 0.15 in the optional extension, tests
  and coupling benchmarks.
- Support MultiScaleTreeGraph 0.17 alongside 0.16. To use 0.17, choose
  PlantGeom 0.21.2 or a compatible later release. If you also use the
  PlantSimEngine extension, choose PlantSimEngine 0.16.

### Fixed

- Run benchmarks on pull requests again. Compare the base and head commits
  with the same benchmark script. Publish results from forks separately
  and keep Dependabot results in the job summary.

## v0.4.0

### Added

- Choose a diffuse sky model from SkyDomes with the optional `sky_model`
  keyword on `LightSimulation` or `read_simulation`. Weather and `SkyState`
  inputs keep the same direct radiation, band totals and time integration.
- Select metrics by organ type for component tables and CSV exports. In
  PlantSimEngine, route different sets of variables to different organs
  using an explicit `ArchimedLightModel` output schema and `OutputTo`.
- Request `light_vector` on selected receivers in CPU and GPU raster simulations.
  The vector averages visible sun and sky directions weighted by incident
  PAR power. Existing simulations skip this calculation by default.
- Run one-sided `opaque` terrain and optional `sky_fraction` visibility on
  RasterGPU. The device checks each slope before aggregating by soil patch.
- Select a raster backend with `interception_backend=:auto` and inspect
  `requested_backend`, `resolved_backend` and `device` with `cache_summary(sim)`.
  On Metal, automatic selection also considers finite meshes starting at
  60,000 faces, subject to a projected grid and memory check. The CPU
  remains the default. Reuse coordinate buffers for each finite projection
  and skip the redundant upload of world coordinates.

### Changed

- `sky_fraction` represents isotropic longwave visibility of the upper
  hemisphere. It uses solid-angle weights and opaque occlusion, including
  at night. Recompute saved sky factors before comparing results across
  versions. Use `light_vector` for the direction of transmitted sky PAR.
- Supply durations or explicit interval bounds for irregular weather
  series. A regular, strictly increasing series of DateTime values still
  supports automatic duration inference.
- Light simulations refresh prepared geometry when the scene's face map
  is replaced. After editing a tree in place, rebuild the geometry and call
  `update_scene!` before simulating again.
- **Migration for CPU validation.** Replace `:raster_gpu` with `:ka_cpu`
  or pass `backend=KernelAbstractions.CPU()` explicitly. The `:raster_gpu`
  selector and GPU constructors without an explicit device now require a
  loaded, functional Metal or CUDA backend with atomic support. The default
  simulation still uses `:raster_cpu`.
- RasterGPU shares first-order projections across bands and scattering,
  and can reduce lamp contacts and scattering counts before transfer.
  With `cache_radiation=true`, the host reuses reduced sky responses from
  GPU projections and replaces only the solar response when the sun moves.
  Projection kernels share a parameter block to stay within Metal's argument
  limit on the top-hit path.
- Count visible pixels before applying the area correction on the GPU.
  Large illuminated surfaces retain their incident power at fine resolutions.
  First-order runs without scattering skip the transfer graph buffers.

### Fixed

- Respect `java_logged_turtle_dirs` in YAML configurations. SkyDomes rejects
  the legacy Java directions whether configured in Julia or YAML.
- Match the CPU pixel boundaries in the CUDA rasterizer. Round the
  projected displacement and the edge interpolation before adding their
  offsets. This keeps hit counts consistent at pixel boundaries.
- Break equal-depth ties in the original face order on the GPU, including
  meshes that interleave faces from different components. Count sky pixels
  as integers before scaling to retain contributions beyond 2^24 hits.

### Dependencies

- Support SkyDomes 1.1 as an optional dependency for diffuse sky models.
- Add optional extensions for Metal 1.10.3 or later in the 1.x series and
  CUDA 5 or 6. CPU simulations require neither vendor package.
- Support PlantGeom 0.21 alongside 0.20. Tests and documentation use the 0.21 series.

## v0.3.0

### Added

- Query attributed voxel light by individual and organ, and ground light by
  patch or soil material, using shared selectors, reducers, grouping and table
  sinks. Include initial absorbed PAR/NIR energy and flux in component tables.
- Configure voxel leaf, wood, unknown and ground defaults together with
  `models_for`, including partial per-individual/organ and soil-material
  overrides that inherit unspecified default parameters. Pass these models
  separately from calculation options to `run_light`.
- Unify voxel and triangle workflows around `read_scene`, `add_ground!`,
  `run_light`, `light_metric_values`, `component_values`, and `lightplot`.
  Add mutable `VoxelScene` containers retaining imported observations and
  explicit individual/organ models, plus a triangle-to-voxel migration guide.
- Construct flat voxel ground with `add_ground!`, using the scene extent by
  default and optional ground patch counts.
- Add a CPU voxel interception workflow with historical `.vox`
  I/O, open and periodic horizontal boundaries, reference and DDA traversals,
  first-order PAR/NIR Beer–Lambert interception, directional-response caching,
  meteorological step and series APIs, and a frozen Java compatibility oracle.
- Add explicit scalar or spatial voxel optical properties, deterministic
  matrix-free isotropic PAR/NIR multiple scattering, top/side/bottom energy
  accounting, an optional Lambertian ground, reusable internal transport paths,
  convergence diagnostics, energy-balance residuals, tests, documentation, and
  CPU setup-versus-warmed benchmarks.
- Add facet-based height-field and PLY triangle terrain, affine DTM import,
  spatial soil materials, terrain-aware transport, and energy diagnostics.
- Report cumulative incident, absorbed and reflected scattering energy per
  terrain patch, preserving aggregate soil budgets and older positional result
  constructors.
- Read merged AMAPVox/individual JSONL and JSONL.gz inputs with explicit
  missing-PAD diagnostics. Allocate PAD conservatively among individuals,
  foliage, wood, and unattributed vegetation in the `point_proxy` workflow.
  Bundle matching small `.vox`/`.jsonl.gz` tree inputs, a PLY terrain, and a
  dedicated voxel documentation section with runnable examples.
- Offer both live wheat and voxel/terrain demos on the documentation home page,
  with a shared presentation and lazy loading of the selected scene.

### Changed

- Define ground in triangle and voxel workflows with `opaque(par=..., nir=...)`,
  returning a common `TypeModel` with zero transmission and outward Lambertian
  reflection. Retain the existing two-sided approximation for `Translucent`
  components, independently of their first-order `transparency` setting.
- Derive voxel ground boundaries from `LightOptions.toricity`. Remove terrain
  `periodic` fields and constructor/importer keywords; validate terrain bounds
  and height-field seams when periodic transport is selected.
- Keep voxel scene import, terrain constructors and `add_ground!` strictly
  geometric. Configure all vegetation and soil optical properties through
  `models_for`, supplied to `run_light` or retained with `update_models!`.
- Replace the unreleased public `voxelplot`/`voxelplot!` helpers with
  `lightplot`/`lightplot!`. Use `colormap` and `colorrange` instead of
  `voxel_colormap` and `voxel_colorrange`; without light results, plots show
  PAD or individual/organ composition.

### Performance

- Avoid segment writes and attenuation passes for finite incident DDA rays
  that provably miss occupied voxels, preserving exact traversal terminals,
  terrain checks, periodic/reference fallbacks and public geometric paths.
- Reuse transport arrays across voxel scattering orders and alternate terrain
  reflection buffers within each band solve, preserving independent public
  results and the terrain-bounce residual.
- Reuse a fresh built-in terrain fingerprint across directional launch checks
  within each response batch or native row. Keep public cache validation and
  custom terrain dispatch, and streamline compact scattering accumulation.
- Index compact scattering paths by source and direction, with one sparse row
  lookup per emitter. Reuse DDA scratch during compact preparation while
  retaining independently owned cached paths and geometric diagnostics.
- Reuse prepared direction constants, terrain origin elevations and BVH scratch
  when building voxel scattering paths, and omit legacy flat-ground paths for
  concrete terrain. Use compact occupied-segment paths with cached stable
  Beer–Lambert fractions in the native pipeline and browser adapter; preserve
  geometric caches and their historical constructors for explicit callers.
- Prepare voxel DDA direction constants and built-in terrain ray normalization
  once per incident direction, and validate built-in terrain once per response
  rather than per ray. The native step and series APIs and the browser adapter
  share this path, preserving ray positions and numerical results.
- Cache exact terrain heights at fixed voxel-ray launch positions and reuse
  DDA and terrain traversal buffers, preserving ray sampling and energy
  accounting in native Julia and the browser adapter.
- Reuse indexed terrain-search stacks and clear DDA buffers in one operation
  in the WebAssembly compatibility layer, retaining native clearing performance.

### Fixed

- Avoid false voxel directional energy-balance failures at dense sampling by
  compensating the scalar incident and escape sums, preserving sampled paths.
- Keep clipped terrain source-point calculations type-stable without changing
  their geometry or equations.
- Respect raster-cell footprints for AAIGrid soil materials without changing
  the interpolated terrain surface or shifting material boundaries by half a
  cell.
- Include unresolved soil-to-soil reflection energy in voxel convergence
  diagnostics, including highly reflective concave terrain.
- Preserve georeferenced voxel and terrain geometry precision when plotting,
  with a common local rendering frame and `Axis3` as the default voxel axis.
- Stop inferring spherical leaf-angle distribution provenance in `.vox`
  exports: a PAD grid does not retain the input inversion's LAD metadata.
- Handle periodic voxel rays starting exactly on a boundary, ignore unused PLY
  vertices, honor `nir_interception=false` in low-level voxel calls, and read
  AMAPVox 2.4.2 coordinate headers and named PAD estimators with explicit
  handling of unknown PAD.
- Keep fixed diffuse directional responses and their scattering graph cached
  when the explicit sun moves with `cache_radiation=true` and
  `all_in_turtle=false`. Replace only the current solar response, including
  across day/night transitions, while respecting the cache memory limit.

## 0.2.0

### Breaking changes

- Require Julia 1.12 or later, with PlantGeom 0.20, MultiScaleTreeGraph 0.16,
  and PlantMeteo 0.9.
- Correct Lambertian scattering on the horizontal raster. Transfer links and
  source-hit totals now use sector solid angle and the direction's vertical
  component, with escaping rays retained in the normalization. This removes
  excess scattering into shallow directions (issue #55) and intentionally
  changes scattered-light results relative to v0.1.3 and historical Java
  outputs. The equal reflection/transmission assumption is retained.
- For users of development versions of the PlantSimEngine extension, rename
  the organ output `radiative_mesh_area` to `area` in both schemas. Update
  status access, output requests, and source selectors accordingly. Replace
  the previous mesh-to-leaf conversion applications with the shared
  `:surface_area` contracts described below. The separate `component_values`
  table retains its `radiative_mesh_area` column.

### Added

- Add experimental `RasterGPUBackend` interception and
  `RasterGPUScatteringBackend` scattering through KernelAbstractions, with
  toric boundaries, reusable device buffers, and configurable hit-stack and
  tile capacities. Overflow raises an error rather than truncating hits.
- Provide explicit Metal and CUDA setup examples and dedicated GPU parity
  test entry points. GPU runtime packages remain optional; the caller supplies
  the device backend. `RasterGPUBackend()` defaults to the
  KernelAbstractions CPU backend.
- Support automatic, dense atomic, and sparse host-reduced accumulation of
  scattering links, with a configurable memory limit for dense accumulation.
- Couple a scene-scale light calculation to PlantSimEngine 0.15 objects through
  the optional `ArchimedLightModel` extension. Select organ destinations with
  `OutputTo` and publish distributed light outputs by stable object identity,
  including when the scene changes.
- Provide a compact default `:coupling` output schema and a `:full` schema
  with additional initial/total PAR and NIR flux and energy diagnostics.
  Both schemas publish simulated `sky_fraction` automatically, including in
  darkness, without manual leaf initialization or an opt-in setting.
- Declare `aPPFD` and `Ra_SW_f` with the common `:surface_area` contract, and
  `area` with `unit=:square_metre`, `basis=:organ`. With compatible
  PlantBiophysics models, leaf meshes provide the shared reference area for
  direct coupling to FvCB and Monteith. `area` remains geometric mesh surface
  area; ground-area canopy fluxes still require LAI conversion before leaf
  physiology.
- Add `LightComponentMetadata`, `component_values`, `component_values!`, and
  `CompiledComponentAggregation` for component output collection and reusable
  aggregation keyed by source object identity.
- Run small one-plate and two-plate numeric and reference-image comparisons in
  the regular test suite. Add independent angular and surface Lambertian
  reference tests alongside the larger release validation suite.

### Changed

- Reuse prepared geometry and metadata during component CSV export and cached
  light calculations, and reduce costly compiler inference in GPU workflows.
- Make executable documentation examples lighter through coarser explicit
  demonstration grids and reuse of time-series results. Keep expensive media
  validation in a separate optional workflow.
- Refresh scattering fixture references for the corrected Lambertian
  computation while retaining strict numeric comparison tolerances.

### Fixed

- MTG attachment now guarantees that `Ra_SW_f` means absorbed PAR plus absorbed
  NIR. The historical `names=Dict(:absorbed_nir_flux => :Ra_SW_f)` call remains
  accepted and produces that corrected sum with a deprecation warning; the new
  `:absorbed_shortwave_flux` selector expresses the same request directly.
- Honor requested sky-fraction storage for `SkyState` simulations and publish
  it consistently through cached calculations and PlantSimEngine option
  refreshes.
- Preserve all components in regression comparisons when source keys repeat,
  report nonblocking drift accurately, and avoid overwriting the regression
  harness baseline-root method in tests.
