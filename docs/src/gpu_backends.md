```@meta
CurrentModule = ArchimedLight
```

# GPU Backends And Benchmarks

Use the experimental [`RasterGPUBackend`](@ref) to project triangle scenes
with KernelAbstractions. The default simulation runs on the CPU. GPU packages
are optional.

## Minimal Setup

Load Metal on Apple Silicon or replace `import Metal` with `import CUDA`
on an NVIDIA system. This example uses the bundled plant scene.

```julia
using ArchimedLight
import Metal

config = pkgdir(ArchimedLight, "example_1", "config.yml")
gpu = RasterGPUBackend(max_hits_per_pixel=128, tile_face_capacity=128)
sim, meteo = read_simulation(config; interception_backend=gpu)
step = run_light(sim, first(meteo))

info = cache_summary(sim)
@show info.requested_backend info.resolved_backend info.device
```

Check `info.device` after the first step, especially when comparing timings.
Before preparation, `resolved_backend` and `device` are both `nothing`.
The CPU reference keeps `device=nothing`. Portable kernel tests report
`KernelAbstractions.CPU()`.

## Backend Selection

Pass a selector to `interception_backend` in `LightSimulation` or
`read_simulation`.

| Selector | Behavior |
|:--|:--|
| `:raster_cpu` | Run the CPU reference implementation. This is the default. |
| `:raster_gpu` | Require a functional device with atomic support from a loaded Metal or CUDA package. Raise an error if neither qualifies. |
| `:ka_cpu` | Run the KernelAbstractions kernels on `KernelAbstractions.CPU()` for portable tests. |
| `:auto` | Consider a GPU at 100,000 faces for periodic scenes or Metal at 60,000 faces for finite scenes. Otherwise use the CPU reference. |

Automatic selection keeps the CPU for scattering, the on-disk pixel cache
(`cache_pixel_table`) and the `debug_drop_leading_hit` diagnostic. The latter
two settings apply only to the CPU rasterizer. Select `:raster_cpu` when
you need them. The radiation cache works with both rasterizers.

The finite threshold includes the cost of the first solve on a new mesh.
On an M3 Max at 2 mm with seven directions, the CPU was faster at 41,388
faces and Metal was faster at 59,948 faces on subsampled coffee plants.
The selector estimates a nominal grid size before it knows the sky
directions. It divides the mesh bounding-box diagonal by the pixel size,
rounds up, then adds three pixels. It keeps the CPU if that side exceeds
1,024 pixels, if the square would exceed five pixels per face or have
more than 16 faces per pixel, or if the estimated temporary storage
exceeds the available Metal budget.

Low sun angles can require a taller grid because the vertical pixel spacing
scales with the absolute vertical component of the ray direction. The GPU
checks the actual buffer sizes as the grid grows. If a direction exceeds
a memory or capacity limit, the simulation raises an error. For such skies,
choose the CPU explicitly or adjust the resolution or GPU limits.

Use `cache_summary(sim).device` after the first step to check the choice.
Rebuilding a simulation after a scene change reevaluates the choice.

`:auto` uses a size heuristic. It does not time the scene or guarantee a
speedup. When it selects a GPU, it allows 64 hits per pixel and 128 faces per
tile. To tune these limits or choose a particular device, pass a backend
object as in the example above. For an explicit device, set `backend` on
`RasterGPUBackend` to `KernelAbstractions.get_backend(array)` using an array
on the target device. Other backends such as AMDGPU and oneAPI require an
explicit device, atomic support and independent validation.

!!! compat "Migrating CPU validation runs"
    Replace the former CPU use of `:raster_gpu` with `:ka_cpu`. For code
    that constructs `RasterGPUBackend`, `RasterGPUBackendConfig` or
    `RasterGPUScatteringBackend` directly, pass `backend=KernelAbstractions.CPU()`.
    Omitting `backend` now requests a GPU from a loaded extension.

## Directional Light

Select receivers in the same way as for the CPU raster backend.

```julia
step = run_light(sim, first(meteo); light_vector_nodes=(:Leaf,))
tables = component_values(step; outputs=(Leaf=(:aPPFD, :light_vector),))
```

All components participate in shading. The KernelAbstractions kernels reduce
the visible pixels to projected areas per node. The same `Float64` routine on
the host then integrates the scalar budget and the optional PAR moment for
the requested receivers. It uses the original sky direction, including for
finite scenes whose raster coordinates change with each projection.
Requesting directions adds no device transfer, kernel launch or projection.
Leaving the option unset skips receiver selection and moment storage.

## Terrain And Sky Visibility

Two triangles in the same soil patch can face different directions.
Low sunlight can illuminate one slope while the other faces away.
With [opaque ground](theory_scattering.md), only the exposed side receives
and reflects light. The underside blocks the ray. Both raster backends
check the side of each triangle before summing by node, so a concave soil
patch can reflect light between its own slopes. Use nonvertical terrain
triangles with `opaque(par=..., nir=...)`. Their winding order is immaterial.

Set `include_sky_fraction=true` in `LightOptions` to collect the
[geometric sky view](outputs.md) during the GPU sky projections. Every
physical surface blocks the sky for this diagnostic. Virtual sensors let
the ray through. With the option off, the GPU skips the sky-view buffer
and its reduction.

## Reusing Projections

By default, scattering follows the interception device. It builds transfer
links during first-order projection. The explicit sun contributes only to
direct illumination. A separate scattering solve or an explicit
`scattering_backend=RaycastScatteringBackend()` can require its own projections.
Additional shortwave bands share visibility within a step.

`LightSimulation` reuses device buffers across steps. Finite scenes still
prepare rotated coordinates on the host for each new projection. With
`LightOptions(cache_radiation=true)`, both raster backends can also reuse
directional responses. The GPU computes visibility and the host keeps the
reduced per-node areas in `Float64`. Changing only the fluxes on a cached
grid needs no new first-order projection or device read. With
`all_in_turtle=false`, moving the sun replaces a single solar response and
preserves the fixed sky sectors.

Enable caching on the simulation from the first example, run one step,
and inspect how much work the next step can reuse.

```julia
update_options!(sim, LightOptions(sim.options; cache_radiation=true, all_in_turtle=true))
step = run_light(sim, first(meteo))
info = cache_summary(sim)
@show info.mode info.resident_bytes info.memory_limit_bytes
@show info.cached_sector_count info.cached_full_response_sector_count
```

With scattering enabled, the GPU computes the missing responses for the
illuminated sectors. ArchimedLight gives the resulting PAR and NIR vectors
on the host priority over keeping the uploaded graph on the device. If
the upload would exceed the cache budget, later steps can still reuse
the saved vectors when only the irradiance changes.

For example, one fixed grid with 16 illuminated sectors and both bands
can retain 32 scattering responses. Check `cached_full_response_sector_count`
for the actual count. A cache in `:full` mode can still have fewer responses
if the memory limit is tight or some sectors have received no light.

The `memory_limit_bytes` keyword of `LightSimulation` limits retained cache
data. Geometry, rasterization and temporary device buffers require additional
working memory. If the directional data cannot fit, `:topology_fallback`
allows the simulation to continue without retaining the responses.
After editing a tree, rebuild the geometry and call `update_scene!(sim, scene)`.

## Configuration

`max_hits_per_pixel` bounds the full visibility stack per pixel. Opaque
ground requires this stack even for first-order light. `tile_size` and
`tile_face_capacity` control face binning. For projections that need only
the uppermost hit, use `top_hit_tile_size` and `top_hit_tile_face_capacity`.
For large finite scenes, the GPU can allocate fewer layers than the
configured limit. Eligible first-order projections with one pixel per tile
start with up to 32 layers and grow on demand. The solver repeats the
affected direction before adding its contribution, so each ray counts once.
Exceeding a configured limit still raises an error. Check available memory
before increasing the reported capacity.

The `edge_accumulation` option controls how the scattering solver counts
links between nodes. It is independent of the interception selector.

- `:auto` compares storage requirements for dense and sparse counts.
- `:dense_atomic` requires a dense edge matrix within `dense_edge_limit_bytes`.
- `:sparse_host_reduce` sends packed keys and counts to the host for reduction.

For large dense matrices, the device can pack nonzero links before the
host reads them. If the packed list exceeds its buffer, the solver reads the
dense counts. For lamps the device counts contacts per emitter and receiver
when the table fits and saves space. Otherwise the host reads the hit stacks.

## Metal Environment

Metal 1.10.3 is the minimum compatible version in the optional package
extension and the dedicated GPU test environment. Both test environments
load this checkout through a relative package source. Run the focused suite
from the repository root.

```sh
julia --project=test/gpu -e 'using Pkg; Pkg.instantiate()'
ARCHIMEDLIGHT_TEST_METAL=required julia --project=test/gpu test/gpu/runtests.jl
```

The focused Metal suite checks the installed version and atomic capability,
then compares RasterGPU first-order interception, scattering, and complete light
steps against the CPU raster reference. Use `ARCHIMEDLIGHT_TEST_METAL=1` for an
optional local run or `required` when unavailable Metal hardware must fail
validation.

Metal.jl 1.10.3 reports KernelAbstractions atomic support only when the active
toolchain exposes MSL 4.1 or newer. The kernels use `:monotonic` ordering.
The strict suite fails before launching kernels if
`KernelAbstractions.supports_atomics(device)` is false.

## CUDA Validation

Run the NVIDIA regression from the repository root.

```sh
julia --project=test/gpu/cuda -e 'using Pkg; Pkg.instantiate()'
julia --project=test/gpu/cuda test/gpu/cuda-runtests.jl
```

On a cluster, run it on an allocated GPU compute node. The suite requires a
functional NVIDIA GPU and compares complete CPU and GPU light budgets for both
weather rows and explicit sky states, with and without toric boundaries. It also
checks that successive steps reuse the device cache. It uses normal Julia
compilation settings.

## Validation

The Metal and CUDA suites compare directional light, sky visibility,
one-sided ground, cache reuse with a moving sun, scattering and lamp contacts
against CPU results. The `validate` field alone performs no numerical
comparison. The normal test suite exercises the same kernel logic on
`KernelAbstractions.CPU()`.

```sh
julia --project=test test/runtests.jl
```

## Benchmarks

For a projection comparison, disable `cache_radiation` and `cache_pixel_table`
on both backends. For a time series, measure the first step, a repeated sky
and a moving sun separately with identical cache settings. Warm up each case
before timing and synchronize the device before stopping the timer.

Run the following scripts from the repository root.

```sh
julia --project=benchmark benchmark/backend_comparison.jl
julia --project=benchmark benchmark/rastergpu_first_order_reuse.jl
julia --project=benchmark benchmark/artifact_scene_matrix.jl
```

The comparison scripts accept environment variables for backend selection,
sample counts, workgroup size, hit capacity, raster tile sizes, edge
accumulation, and optional TSV output. Always record the resolved backend and
compare scientific totals with the CPU reference when evaluating a new device.

### Six light simulations on Apple Silicon in v0.4.3

Use the CPU for a single small plant on this machine. For two oil palms,
the GPU completed the 16-step series faster, including the first cache fill.
The table reports median seconds per series. Each series starts with an
empty radiation cache and uses geometry already in memory.

| Scene | Julia triangles | Scattering | ARCHIMED-φ Java | Julia CPU | Julia Metal |
|:--|--:|:--|--:|--:|--:|
| Single plant | 196 | Off | 0.00497 | 0.00149 | 0.00813 |
| Coffee tree | 118,926 | Off | 0.217 | 0.167 | 0.0603 |
| Two oil palms | 647,900 | Off | 3.51 | 1.99 | 0.679 |
| Single plant | 196 | On | 0.0262 | 0.00434 | 0.0391 |
| Coffee tree | 118,926 | On | 1.12 | 0.312 | 0.304 |
| Two oil palms | 647,900 | On | 92.00 | 7.97 | 5.33 |

Each scene used a periodic plot, 2 cm pixels, 16 sky sectors, the sun on
the fixed grid and 16 half-hour steps. The inputs come from the
`archimedlight-benchmark-scenes` artifact (`simple_plant`, `coffee`
and `elaeis_two_plants`). The benchmark assigns the same optical properties
to all surfaces, including soil, for a controlled workload. Julia 1.13.3 used four threads on an
Apple M3 Max with 36 GiB of unified memory. The Metal runs used one pixel
per tile and synchronized the device before stopping the timer. Both Julia
backends used the default 512 MiB cache. With scattering enabled, both
retained all 32 responses for the two palms.

The comparison uses the September 2020 Java distribution with OpenJDK 17,
one worker for the single plant and four for the larger scenes. Julia
used 7, 5 and 3 measured repetitions in order of increasing scene size.
Java used 10, 6 and 3, except for coffee with scattering. That
case showed substantial variation, so its Java figure pools 18 measurements
from three batches of six (medians of 3.19, 1.12 and 1.07 s). Warmup,
loading and file export are excluded.

!!! note "Interpreting the Java comparison"
    The engines differ in triangulation and scattering. Java drops 52,012
    zero-area triangles from the palm geometry. For the two palms, cumulative
    incident NIR agreed within 0.001% at first impact. With scattering,
    the Julia CPU total was 13.6% lower than Java's. Across all six cases,
    the largest relative difference between cumulative Julia CPU and Metal
    energy totals was 0.00002%. Use the Java column for historical timing context.
    See [Monte Carlo validation on periodic scenes](@ref) for an independent
    check of the scattering calculation and its sensitivity to angular resolution.
