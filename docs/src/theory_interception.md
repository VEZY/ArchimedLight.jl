# First-Order Interception

First-order interception is the light interception that occurs when rays of light hit objects in the scene. It is computed using a rasterization approach, by projecting the scene onto a 2D plane and counting the visible hits for each component (*i.e.* the projected area of the object that is visible from the source of light). The intercepted energy is computed from the visible projected area, the optical properties of the component, and the incoming irradiance.

By definition this step does not include any scattering, which is treated in a later step.

This is the `Mir` stage in the historical ARCHIMED software developed by Jean Dauzat (AMAP, CIRAD).

## Core Hypothesis

The canopy is treated as a set of surfaces, implemented as triangle meshes. Each leaf, stem, soil tile, or object contributes through its mesh faces.

## Why Projection Instead Of Full Ray Tracing

ARCHIMED’s efficiency comes from a very specific compromise. It:

- uses a finite number of incoming directions (*e.g.* 46 directions) instead of a continuous angular space
- assumes rays are parallel inside each direction, which makes projection easy and fast
- infers visibility from the ordered hits inside projected pixels (and scattering uses the same information)

This is much cheaper than general-purpose ray tracing, while remaining well matched to natural illumination by sun and sky.

## Pixel Tables

For each direction, periodic scenes (`toricity=true`) project onto the horizontal
plot tile, with cell widths fitted to that tile. Finite scenes (`toricity=false`)
project onto a plane perpendicular to the light direction, with a canvas fitted
to all scene geometry. Both use `pixel_size` as the requested ground resolution.

For finite scenes, the perpendicular raster pitches are `p` and `p * s_z`, where
`p = pixel_size` and `s_z` is the upward direction's vertical component. A pixel
therefore covers a square of side `p` when projected along the ray onto horizontal
ground; its orientation follows the light azimuth. Visible areas are converted
back to horizontal-equivalent areas before multiplication by horizontal
irradiance. The original component mesh area remains the denominator for output
fluxes.

The rasterizer tests one point per pixel. A triangle can overlap a pixel and
miss that point. On a shared edge, only one of the adjacent triangles owns
the sample. The same rounding rule applies on either side of the plot origin
so that translating a triangle by a full period preserves its coverage.
Depth is evaluated at the sampled point to determine which surface is in
front. This matters when an inclined leaf lies just above another surface.

Each pixel stores:

- the first visible hit
- and, when needed, the lower hits that matter for scattering or sensors

The pixel table is therefore both a visibility structure for first-order interception and a transfer structure reused later by scattering. This makes the model efficient, because it avoids recomputing visibility for each scattering iteration.

When only first-order interception is needed, ARCHIMED only keeps the upper
visible hit for each pixel, and discards lower surfaces that will not receive
direct light. This remains the compact upper-hit path when the surface has
non-zero `transparency`: the retained hit's intercepted area and power are
multiplied by `1 - transparency`, while the transmitted share is not assigned
to a lower hit. Transparency alone therefore does not switch the solver to a
full-stack projection.

When scattering, virtual sensors, or light emitters are active, the solver keeps
the full hit stack instead. A non-zero `transparency` keeps lower hits eligible
for interception. Each eligible surface contributes its own
`1 - transparency` share of the incident pixel flux; the current ARCHIMED
compatibility rule does not compound transmission from one transparent layer
into the next.

`transparency` describes this first-order rule, not diffuse transmission.
A `Translucent` component with zero transparency still redistributes scattered
energy equally between its two sides. `Opaque` ground instead blocks both
first-order and diffuse transmission and reflects into its outward hemisphere.

## The Area-Ratio Correction

By default, `area_ratio=false` gives every visible hit the area of one pixel.
Use this setting for a **plot energy budget**. In a periodic scene with a
continuous ground surface and zero transparency, each incoming ray has one
first receiver. Summing first-order energy over the physical receivers,
including the ground, then accounts for the incoming energy. Exclude virtual
sensors from this sum. In a finite scene, rays can enter or leave through the
sides.

For **interception by individual leaves**, try `area_ratio=true`. A small
or inclined leaf may project onto only a few pixels. Counting them at full
weight can overestimate or underestimate its projected area.

For each direction, the solver computes a factor for each component before
accounting for shade. One-sided opaque ground uses a separate factor for
each triangle.

```text
area ratio = projected mesh area / area of all projected hits
corrected visible area = area of visible hits × area ratio
```

The ratio is computed in the projection plane. Component flux densities
still use the original mesh surface area. The correction changes the
first-order power available for [scattering](theory_scattering.md).

**Example.** A horizontal leaf fits inside one pixel and covers a quarter
of its area above a flat ground surface. The pixel receives 1 W from directly
overhead. If the sample hits the leaf, the default assigns it 1 W. With
the correction, the leaf receives 0.25 W. The ground remains shaded at
that sample, so the remaining 0.75 W is missing from the first-order budget.
A ratio greater than one can produce the opposite error. If the sample
misses the leaf, both settings give the leaf zero.

**How large can the effect be?** The `simpleplant_16_toric` test scene
has a continuous ground surface and a 0.5 m × 0.5 m plot. During the first
30 minutes it receives 161.75 kJ of PAR. The table gives the percentage of
this energy intercepted at first order by the plant and ground together.

| Requested pixel size | `area_ratio=false` | `area_ratio=true` |
|:---------------------|-------------------:|------------------:|
| 40 cm (one pixel for the whole plot) | 100.00% | 1.92% |
| 2 cm | 100.00% | 99.77% |
| 5 mm | 100.00% | 99.96% |
| 2.5 mm | 100.00% | 100.01% |

The first row is an extreme sampling case. Even a perfectly closed budget
can assign energy to the wrong organ. The other rows illustrate why the
size and sign of the correction depend on the scene and resolution.

To check your choice, run the same scene with half the `pixel_size`. Compare
individual organs and the sum over the scene separately, using
`step.budget.incident_energy.initial.par` or
`step.budget.incident_energy.initial.nir`. The `total` outputs include
repeated interceptions after scattering.

## Toricity During Projection

When `toricity=true`, projected rays that exit the plot re-enter from the opposite side. The plot behaves like one repeating tile of an infinite canopy.

This is particularly useful for cropping systems with regular spatial patterns, such as annual row crops, orchards, or other repeated planting arrangements. Instead of simulating an entire field, only a single representative tile needs to be modeled while still capturing the light environment created by the surrounding canopy. This approximation works well when neighboring plants are sufficiently similar. However, if plant-to-plant phenotypic variability is large, explicitly representing each plant will generally produce more accurate results.

Toricity is one of the features that makes ARCHIMED well suited for large-scale agricultural simulations because it can approximate an effectively infinite canopy at a fraction of the computational cost, since only the geometry of a single tile needs to be simulated.

With `toricity=false`, each fitted perpendicular canvas covers the complete
scene. Elevated geometry is therefore sampled even when its projection onto
the horizontal ground would fall outside the plot. The physical soil and scene
bounds are not enlarged. Maintaining the same ground resolution can require
more pixels at shallow light elevations; changing the projection plane alone
does not guarantee fewer rays. The [configuration reference](reference_config.md)
explains the pixel-spacing contract.

## What The First-Order Stage Produces

For each node and waveband, the first-order stage accumulates:

- visible projected area
- hit counts
- intercepted power before scattering

After integration, those become the familiar exported variables:

- `Ri_PAR_0_f`: first-order intercepted PAR flux ($W \cdot m_{component}^{-2}$)
- `Ri_NIR_0_f`: first-order intercepted NIR flux ($W \cdot m_{component}^{-2}$)
- `Ri_PAR_0_q`: first-order intercepted PAR quantity ($J \cdot component^{-1} \cdot timestep^{-1}$)
- `Ri_NIR_0_q`: first-order intercepted NIR quantity ($J \cdot component^{-1} \cdot timestep^{-1}$)

## Practical Consequences

- smaller `pixel_size` improves geometric fidelity but increases runtime
- keep `area_ratio=false` for plot budgets and test `true` against finer resolution for individual organs
- disabling `scattering` still gives a complete and meaningful first-order light budget, but complex canopies may be significantly affected by scattering, so it is often better to keep it on
- scenes near plot borders are especially sensitive to `toricity`, make sure you understand the implications of this option before using it
