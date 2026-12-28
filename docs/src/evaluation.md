# Evaluation

How does the scattering algorithm distribute light between objects? Explore four
simple scenes below, comparing **the current algorithm** with an **independent
Lambertian reference**. Rotate the geometry, change the quantity, and inspect the
power received or absorbed by each object.

!!! note "A numerical comparison"
    These are computed reference cases, not measurements. Both calculations
    retain uniform redistribution within each object and equal diffuse
    reflection and transmission. The comparison evaluates the redistribution
    algorithm under those assumptions; it does not establish that the assumptions
    describe a particular material.

## Explore the scenes

Both views share the same camera and color scale. Drag either view to rotate the
scene, or use the rotation sliders. All object values are **powers in watts**;
geometry is in **metres**. Divide an object's power by its listed area to obtain
its area-averaged irradiance in W/m².

```@raw html
<div id="scattering-evaluation">
  <p>The interactive comparison requires JavaScript. The scene descriptions,
  numerical comparison, and reference method are also provided below.</p>
</div>
```

Every scene starts with **100 W intercepted by object 1 and zero initial power
on the other objects**. This prescribed input isolates scattering. No sky,
solar beam, or artificial emitter is simulated, and the initial input is not a
computed shadow pattern.

| Scene | What it tests |
|:--|:--|
| Horizontal plate | Two aligned 1 m squares, 1 m apart. A source scatters 60% of its intercepted power; a black receiver absorbs what reaches it. |
| Tilted plate | A source tilted by 45° exchanges light with two black receivers, exposing differences in angular redistribution. |
| Occluding screen | A black vertical screen blocks part of the source-to-receiver view. Another receiver remains unobstructed. |
| Transmission and repeated exchanges | Upper and middle plates scatter 70% and 80%, respectively. A black lower plate collects light, including diffuse transmission through the middle plate. |

The quantity selector distinguishes the **initial input**, the **first scattering
exchange**, the **added received power from all exchanges**, the **total received
power** (initial plus all exchanges), and the **absorbed power**. Here “first
exchange” means one scattering event following the prescribed input; it is
separate from first-order interception of sunlight in a normal simulation.

## How the Lambertian reference is computed

The reference integrates light exchanged between pairs of small surface elements.
It uses the rectangles' geometry directly, with a separate visibility test. It
does not use ArchimedLight's pixels, ray counts, or directional grid.

### Constant radiance and projected area

A Lambertian surface has the same **radiance** in every outgoing direction.
However, its apparent area decreases when viewed obliquely. This projected area
introduces a cosine into the power exchanged with another surface. There is also
a cosine for the receiving surface's projected area.

The four scenes on this page use the `Translucent` approximation described
below. They retain their existing material definitions; `Opaque` ground uses
the separate one-sided law in [Scattering And Optical Assumptions](theory_scattering.md#Opaque-Ground).

Let object ``j`` have area ``A_j``, total received power ``P_j``, and scattering
coefficient ``c_j``. It scatters ``c_j P_j`` and absorbs the rest. To retain the
model's equal reflection/transmission assumption, half the scattered power
leaves each face. The uniform radiance of either face is therefore

```math
L_j = \frac{c_j P_j}{2\pi A_j}.
```

The factor two comes from that equal split between faces; it is an additional
model assumption, not a requirement of Lambert's law. In the transmitting scene,
the upper plate has reflectance and transmittance 0.35 each, and the middle plate
has 0.40 each. Transmission is diffuse: a directly connecting path stops at the
plate, whose intercepted power can then be redistributed from either face.
The separate `transparency` parameter is zero in all four scenes.

### Geometric transfer between objects

The fraction of object ``j``'s scattered power that reaches object ``i`` is

```math
F_{i\leftarrow j} =
\frac{1}{2\pi A_j}
\int_{A_j}\!\int_{A_i}
V(x,y)\,
\frac{|\cos\theta_j|\,|\cos\theta_i|}{r^2}
\,\mathrm{d}A_i\,\mathrm{d}A_j.
```

Here ``r`` is the distance between the two surface elements. The angles are
measured between their normals and the connecting line. Absolute cosines account
for the two sides of each thin plate. Visibility ``V`` is one when the segment
between the elements is unobstructed, and zero when another rectangle intersects
it. A transmitting plate also blocks this direct leg; its subsequent diffuse
transmission is handled as another exchange.

Each rectangle is divided into **96 × 96 equal cells**. The integrand is evaluated
at every pair of cell centres and multiplied by the two cell areas. These cells
improve the geometric integration; they do not create independently illuminated
patches. Each object's outgoing radiance remains uniform.

### Repeated exchanges and absorption

With initial powers ``P_0`` and ``C = \operatorname{diag}(c_1,\ldots,c_n)``, total
received powers satisfy

```math
P = P_0 + F C P,
\qquad
P = (I - F C)^{-1} P_0.
```

The implementation solves the linear system directly rather than explicitly
forming the inverse. This includes all scattering orders under the retained
object-uniform assumption. The first exchange is ``F C P_0``; all added received
power is ``P-P_0``; absorbed power on object ``i`` is ``(1-c_i)P_i``.

For each source, the fraction ``1-\sum_i F_{i\leftarrow j}`` of its scattered power
escapes the scene.
**Absorbed plus escaped power must equal the initial 100 W.** Summing total
received power is not an energy balance: the same energy can be received again
during successive exchanges.

## Checks and interpretation

The horizontal scene has an analytical check. For two aligned unit squares one
metre apart, the one-face view factor is approximately 0.19982490. Only half the
source's scattered power leaves the face toward the receiver, so its expected
received power is

```math
100 \times 0.60 \times \frac{0.19982490}{2}
\simeq 5.99475\ \mathrm{W}.
```

The numerical surface integral gives **5.99494 W**, while the current algorithm
gives **5.83788 W** at the recorded settings, a difference of about **2.62%** of
the reference receiver power. The corrected angular weighting retains finite
discretization errors; a closed energy budget alone does not establish an accurate
distribution between objects.

| Scene | Largest current/reference difference across objects (W) | Reference change when refining 48 → 96 cells per side (W) |
|:--|--:|--:|
| Horizontal plate | 0.1571 | 0.00059 |
| Tilted plate | 0.0273 | 0.00058 |
| Occluding screen | 0.0205 | 0.00069 |
| Transmission and repeated exchanges | 0.0430 | 0.00206 |

These differences use total received power; subtracting the identical initial
input gives the same differences in added received power. The refinement column
is a sensitivity check, not a certified error bound. The evaluation also checks
area reciprocity, nonnegative absorption and escape, and energy closure. A linear
system built from the current algorithm's transfer graph is checked against the
package's iterative scattering propagation, with a maximum discrepancy below
``10^{-8}`` W in these scenes.

Finite directional sampling, pixel size and raster alignment affect the current
algorithm. Agreement with this reference would verify its numerical treatment
of the stated assumptions. Validation against measurements would additionally
need known geometry, incoming radiation, and compatible material properties.
The interactive comparison does not evaluate sky forcing, first-order
interception, artificial emitters, GPU hardware, or spatial variations of
radiance within an object.

## Monte Carlo validation on periodic scenes

How much of the error comes from interception, and how much from repeated
scattering? We compared the CPU rasterizer with a continuous-direction ray
tracer written in Julia. Both use the same triangles and 16-sector illumination
and redistribute light uniformly over the receiving object at each bounce.

- **From the sky**, the tracer starts at uniform positions over the plot. This
  checks interception and all subsequent exchanges together.
- **With a shared first hit**, it starts from ArchimedLight's intercepted energy
  per object. This isolates the scattering calculation.

Each comparison uses five million trajectories per scene. The tracer samples
directions in proportion to the cosine of the outgoing angle to the surface
normal. It computes its own intersections, including periodic neighbours.
We check the tracer against analytical values for transfer between
aligned unit squares and for escape under uniform radiance.

### Angular resolution and cost

The four historical cases assign a NIR scattering coefficient of 0.90 to all
objects, including translucent ground. Three additional cases use opaque
ground with a coefficient of 0.30. The ground height and tiling change too.
These choices test numerical behaviour under different optical conditions.

The table reports signed relative errors in **total incident NIR with a shared
first hit**. Negative values mean ArchimedLight underestimates the reference.
The 16-direction case uses the historical benchmark's stopping ratio of 1%.
All other columns use 0.1%. We used 2 cm pixels and `area_ratio=false`
for the first hit and the scattering runs. All 84 combinations of scene,
angular grid and stopping ratio converged within their iteration limits.

| Scene | Ground | 16 | 46 | 64 rings | 64 Fibonacci | MC 95% half-width |
|:--|:--|--:|--:|--:|--:|--:|
| Single plant | Translucent | −0.41% | −0.12% | +0.09% | +0.004% | ±0.017% |
| Wheat | Translucent | −1.10% | −0.03% | −0.27% | −0.12% | ±0.040% |
| Coffee | Translucent | −2.35% | +1.47% | −0.35% | −0.09% | ±0.069% |
| Two palms | Translucent | −1.98% | +1.38% | +0.01% | −0.09% | ±0.057% |
| Single plant | Opaque | −0.30% | −0.09% | +0.06% | +0.004% | ±0.013% |
| Wheat | Opaque | −0.94% | −0.09% | −0.34% | −0.15% | ±0.031% |
| Coffee | Opaque | −2.52% | +1.62% | −0.49% | −0.10% | ±0.059% |

The half-widths describe Monte Carlo sampling uncertainty only. Total
incident NIR counts every visit to vegetation and ground. With the shared
first hit, the reference gives 6.67 GJ for the palm scene, compared with
6.54 GJ using 16 directions. The historical difference of 13.6% concerns
Java and Julia 0.4.3. Here the comparison uses the 0.5 rasterizer and
an independent Lambertian reference.

The 64-direction grids have different geometries. The experimental rings
sample four midpoints in the cosine of zenith and 16 azimuth midpoints per
ring. The built-in 64-sector grid uses Fibonacci directions. To isolate
scattering, the experiment keeps the same 16 illuminated sectors and adds
46 or 64 scattering-only directions. Changing `turtle_sectors` in a normal
run also changes illumination. The usual value is 46.

Times below cover all 16 half-hours on an Apple M3 Max with four Julia
threads. Each cell gives median seconds with an **empty / reused** cache
over three repetitions. The experiment excludes loading and compilation
but includes the extra projections needed to keep illumination fixed.

| Scene | 16 at 1% | 46 at 0.1% | 64 rings at 0.1% | 64 Fibonacci at 0.1% |
|:--|--:|--:|--:|--:|
| Coffee | 0.29 / 0.023 | 0.97 / 0.025 | 1.16 / 0.028 | 1.33 / 0.033 |
| Coffee, opaque ground | 0.89 / 0.025 | 3.16 / 0.024 | 3.95 / 0.032 | 4.50 / 0.026 |
| Two palms | 7.32 / 0.241 | 29.43 / 0.243 | 33.58 / 0.239 | 53.11 / 0.200 |

These runs allow 4 GiB of cache. The palm case retains about 467 MiB
with 16 directions, 1.56 GiB with the rings and 1.64 GiB with Fibonacci.
The default cache limit is at most 512 MiB. Check the memory budget
before assuming that responses can be reused.

### What changes the result?

The stopping ratio limits the last computed scattering order. It does not
control the error from pixels or directions. On the palms, tightening it
from 1% to 0.1% with the 64 rings changes the NIR error from −0.72% to
+0.01%. At 0.01% the error reaches +0.09%. The three thresholds took 18,
28 and 38 iterations respectively in the slowest sector. The tighter
thresholds used a cap of 100 to avoid stopping at the default 20.

A small error in the whole scene can conceal sizeable local discrepancies.
For the single plant over opaque ground, Fibonacci 64 at 0.1% gives a
total NIR error of −0.21% from the sky and −8.28% for vegetation alone.
With the same first hit, the vegetation error falls to +0.21%. This
points to a need for finer spatial sampling of the sparse canopy.

On coffee with translucent ground, the tracer intercepts 47.05% of the
incoming energy on vegetation at first contact. The rasterizer gives
46.86% at 2 cm and 47.02% at 1 cm. With projected-area weighting these
values are 45.85% and 46.74%. On the two palms at 2 cm, weighting brings
the first-hit share closer to the tracer but increases the discrepancy
between total intercepted and incoming energy from less than 0.000004%
to 0.025%. Choose the resolution and weighting based on the output of interest.

The periodic test with a horizontal leaf covering 75% of the ground
checks the boundary calculation independently. At both 32 and 128 pixels
per metre, the leaf spans an integer number of pixels. Translating its
shadow across the tile boundary preserves its coverage under oblique
light. In all twelve analytic cases, the largest error in total incident
energy per object is below 6 × 10⁻¹¹ J.

### Does pixel size matter for vegetation?

For the six smaller cases we repeated the entire calculation at 1 cm,
keeping the illumination, Fibonacci 64, `area_ratio=false` and the
0.1% threshold fixed. From the sky, the mean absolute relative error on
vegetation fell from 2.95% to 0.47% for NIR and from 1.78% to 0.55% for PAR.
The corresponding NIR error for the whole scene fell from 0.18% to 0.09%.
These are unweighted means across the six cases. The finer runs were
used only to check accuracy.

### Reproducing the study

The [validation scripts](https://github.com/VEZY/ArchimedLight.jl/tree/main/validation/monte_carlo)
include the Monte Carlo tracer and the full experiment. The
[recorded tables](https://github.com/VEZY/ArchimedLight.jl/tree/main/validation/monte_carlo/results)
also give PAR, added incidence, vegetation, soil, absorption, first
interception and Monte Carlo uncertainty. The regular tests check the
closed-form periodic case and the tracer on synthetic planes. The large
runs are optional. These numerical tests use prescribed geometry,
illumination and material coefficients.
Field validation requires independent measurements of those quantities.

## Automated regression tests

The normal test suite also compares all four scenes with this independent
surface-integral reference. It checks **each object's first exchange, added
received power, total received power, and absorbed power**. In particular, the
transmitting scene must return light to the upper plate and increase the lower
plate's received power through repeated exchanges.

For a practical test runtime, these checks use 1024 equal-solid-angle directions
and a 48 × 48 reference quadrature. They also check reference refinement from
24 × 24 cells, energy closure, area reciprocity, and the analytical horizontal
case. The scenes are translated vertically to centre their raster bounds; this
preserves their geometry and continuous reference values.

| Computation tested | Nominal pixel size | Allowed difference per object and quantity |
|:--|--:|:--|
| CPU raycast scattering | 10 mm | 0.01 W + 3% of the reference power |
| Native RasterGPU pipeline on a CPU backend | 40 mm | 0.02 W + 6% of the reference power |

These are numerical regression tolerances for the chosen grids, not measurement
uncertainties. The coarser GPU raster limits temporary buffer sizes. Both dense
and sparse GPU edge accumulation are exercised, with the sparse path checked on
the transmitting scene. Float32 device propagation is additionally checked
against the reference using the fine CPU graph. The GPU code executes through
`KernelAbstractions.CPU()`, so these tests run without a graphics card; they do
not validate hardware-specific fused kernels or a CUDA/Metal device.

The tests run by default and can also be selected from the repository's Julia
test environment:

```julia
using ArchimedLight, TestItemRunner
repo = normpath(joinpath(dirname(pathof(ArchimedLight)), ".."))
TestItemRunner.run_tests(repo; filter=ti -> :scattering_reference in ti.tags)
```

## Recorded settings and reproduction

The interactive app displays saved results, so changing a selector does not rerun
Julia. “Current algorithm” refers to the checkout used for this evaluation:
**commit `0eccf65`, computed on 29 September 2026 with Julia 1.13.1**. Regenerate
the results and update the recorded revision and comparison table when changing
the scattering implementation.

The CPU calculation uses **2304 equal-solid-angle directions** (24 midpoint bins
in the cosine of zenith angle, each with 96 azimuth bins), **nominal 10 mm pixels**,
`toricity=false`, and `area_ratio=false`. This custom direction grid is not the
default turtle grid. Raster bounds include escaping paths so that their source
hits remain in the normalization.

The evaluation driver is
[`validation/scattering_comparison/evaluate_current.jl`](https://github.com/VEZY/ArchimedLight.jl/blob/main/validation/scattering_comparison/evaluate_current.jl),
using the shared scene definitions in
[`run.jl`](https://github.com/VEZY/ArchimedLight.jl/blob/main/validation/scattering_comparison/run.jl),
with the independent integral and linear solver in
[`reference.jl`](https://github.com/VEZY/ArchimedLight.jl/blob/main/validation/scattering_comparison/reference.jl).
From a fresh Julia session using the repository's test environment:

```julia
using ArchimedLight
repo = normpath(joinpath(dirname(pathof(ArchimedLight)), ".."))
include(joinpath(repo, "validation", "scattering_comparison", "evaluate_current.jl"))
ScatteringCurrentEvaluation.run()
```

This writes `results-current.json`, including the source revision, source-file
hashes, numerical checks, and the two sets of object powers. The surface integrals
are computed offline; documentation builds only load the saved results.

Then regenerate the documentation data from the repository root:

```sh
julia --project scripts/build_evaluation_asset.jl
```

The documentation export selects only the current algorithm and Lambertian
reference. See [Scattering And Optical Assumptions](theory_scattering.md) for the
production workflow and [Outputs](outputs.md) for the corresponding simulation
quantities.
