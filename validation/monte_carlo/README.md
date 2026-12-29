# Monte Carlo validation of periodic shortwave scattering

Run a small comparison from a Julia session in the instantiated `test`
environment, at the root of this checkout. Use four Julia threads for
comparison with the recorded solver timings. The tracer, analytical checks
and report use Julia and the packages already in the test environment.

```julia
using ArchimedLight
include(joinpath(pkgdir(ArchimedLight), "validation", "monte_carlo", "run.jl"))
out = MonteCarloValidation.evaluate(joinpath(tempdir(), "archimed-single"))
```

Choose a **new** output directory each time. The first call may download the
benchmark scene artifact. For the full study use a workstation with enough
memory for the palm mesh, projections and a 4 GiB cache budget.

```julia
out = MonteCarloValidation.evaluate(joinpath(tempdir(), "archimed-full"); full=true)
```

The geometry passes directly from the scene to a separate Julia triangle
hierarchy. CSV files and run metadata remain in `out`. The regular test suite
checks the tracer on synthetic planes and the solver against a periodic
analytical case. The large experiment runs on demand.

Each batch has its own seeded Xoshiro streams for the shared first hit, the
sky and the geometric controls. Results are stored in batch order. Changing
the number of threads leaves the sampled paths unchanged on the same Julia
version. To reproduce the recorded random sequence use the Julia version
listed in [settings.toml](results/settings.toml).

## What is compared?

All cases use 16 half-hours from `meteo.csv`, horizontal irradiance in the
same 16 sky sectors, periodic geometry and two spectral bands. The geometry
comes from the versioned `archimedlight-benchmark-scenes` artifact. The
historical experiment assigns all surfaces a scattering coefficient of 0.15
in PAR and 0.90 in NIR, including the translucent paving. This is a stress
test for multiple scattering. Three further cases use an opaque 8 × 8 ground
2 mm below the lowest vertex, with coefficients 0.10 and 0.30. This changes
the height, tiling and optics together. The coefficients are illustrative.

1. **First interception.** Launch independent rays from positions uniform
   over the tile. Select incoming directions in proportion to their
   integrated horizontal irradiance. Compare vegetation's share of the
   incident plot energy and check that all first hits sum to the incoming
   energy. Vary pixel size (2 and 1 cm) and the projected area correction.
2. **Redistribution.** Both solvers start from the same per-object first-hit
   energies computed at 2 cm with `area_ratio=false`. The normalized primary
   distributions in PAR and NIR are checked for equality. The Julia tracer
   builds its own triangle hierarchy and follows continuous rays through
   periodic copies. It draws a new point uniformly over the receiving
   object's surface at each bounce, chooses either face with equal
   probability and samples a cosine-weighted hemisphere. Opaque soil emits
   upwards only. Each band carries its own surviving energy. The omitted
   incident tail per unit primary energy is bounded by
   `0.9^220 / (1 - 0.9)`. No raster links or transfer weights are imported.
3. **From the sky.** A second set of paths starts at the independent
   first intersections from step 1 and follows the same optical laws using
   a separate random stream. It never uses the raster's first-hit energies.
   This measures the combined effect of interception and redistribution
   under the prescribed sky. In total, each scene has five million paths
   per comparison, plus separate geometric controls.
4. **Controls.** Two aligned unit squares 1 m apart transfer 5.99474687 W
   from a two-sided 60 W Lambertian source. Under equal radiance the escape
   probability is the open boundary area divided by emitting area. For
   one-sided soil this is `plot / (2 * total_area - plot)` and for two-sided
   soil it is `plot / total_area`. Both Monte Carlo controls must agree
   within five standard errors. The Julia checks cover nonnegative energies,
   outgoing transfer fractions, absorption, the next unprocessed scattering
   order and identical incident energy on cache reuse.
5. **Closed form.** For a horizontal leaf covering fraction `c = 3/4` of a
   continuous periodic ground object, write `d = leaf_coefficient / 2` and
   `b = c * upward_ground_coefficient`. The exact total incident energies
   are `L = (L0 + b * G0) / (1 - b * d)` and `G = G0 + d * L`. The test
   checks both bands and soil types at vertical incidence and under
   oblique illumination. At both 32 and 128 pixels per metre the strip
   spans an exact number of pixels. Translating it across the boundary
   must preserve coverage to numerical precision.

These checks address the numerical treatment of Lambertian objects with
uniform radiosity per object. They do not assess measured canopy optics,
meteorological forcing, spatially varying radiance within an organ or GPU
execution. Compare the two sets of estimates directly because errors at the first
hit can be amplified or compensated during redistribution.

## Grids, convergence and timing

The experimental quadrature changes scattering only.

| Name | Scattering directions | Illumination |
|:--|:--|:--|
| `turtle16` | Historical 16 | Same 16 sectors |
| `turtle46` | Standard 46 | Original 16, retained separately |
| `rings64` | Four midpoint values of cos(zenith), 16 azimuth midpoints per ring, equal solid angle | Original 16, retained separately |
| `fibonacci64` | Built-in 64, included for all seven cases | Original 16, retained separately |

For the last three rows the prescribed solver keeps 16 illuminated sectors
with zero scattering weight and adds dark scattering sectors. This includes
the cost of their extra projections. Setting `turtle_sectors=64` selects
Fibonacci directions and also changes sky discretization in a normal run.
`rings64` is confined to this experiment. The 16-sector baseline follows the
historical benchmark. The package defaults to 46 sky sectors.

The stopping ratios are 0.01 (default cap of 20), 0.001 and 0.0001 (cap of
100 for both). Inspect the number of unconverged NIR sectors before
interpreting the threshold. Tighter convergence reduces iterative truncation
but may expose errors of opposite sign in the angular discretization.

Times are medians of three repetitions with rotated order, after Julia
warmup. `empty_s` includes creating a simulation, projections, scattering
and all 16 time steps. `reusable_s` immediately repeats those same steps on
that simulation. Both exclude reading input, building the prescribed sky,
reference tracing and compilation. `cache_bytes` estimates retained cache
storage, not peak memory. A smaller cache may evict responses. The timing
comparison uses the CPU raster backend.

The tables use ArchimedLight 0.5.0 with PlantGeom 0.21.4 and four Julia
threads for the solver and the tracer. All primary energies, independent
ray samples, solver timings and 24 resolution checks were recomputed
after the raster changes in
[#84](https://github.com/VEZY/ArchimedLight.jl/pull/84).
The software versions, pixel pitch, weighting and source hashes are in
[settings.toml](results/settings.toml). The timing columns exclude ray tracing.

## Reading the files

- [accuracy.csv](results/accuracy.csv) gives signed relative errors
  `100 * (ArchimedLight / MC - 1)` for total incidence, vegetation,
  soil, added incidence (all orders after the first) and absorption.
  Unprefixed band columns use the shared first hit. Columns starting with
  `sky_` include interception and normalize energies by incoming plot
  energy. In both comparisons, added incidence excludes each solver's
  own first impact. Incident energy counts repeated visits. Its total may exceed the input.
  `remaining_nir_pct` is the next order relative to the primary input,
  not a bound on all subsequent orders.
- [reference.csv](results/reference.csv) gives batch means and two-sided
  95% Student half-widths for 200 independently seeded batches of 25,000
  paths per case. Derived quantities use paired samples. Energies are per
  unit of first-hit energy for the conditional comparison. `first_veg` and
  `sky_` quantities use incoming plot energy instead.
  Confidence intervals quantify sampling noise alone. Inspect them before
  comparing small differences, especially for sparse vegetation.
- [interception.csv](results/interception.csv) gives first-hit vegetation
  discrepancies in percentage points of incoming plot energy and first-hit
  energy closure in percent.
- [analytic.csv](results/analytic.csv) and [settings.toml](results/settings.toml)
  record the analytic checks, software, scene artifact and source hashes.
- [resolution-errors.csv](results/resolution-errors.csv) compares 1 and
  2 cm pixels for the six smaller cases, with and without area correction.
  These additional runs use Fibonacci 64 at 0.1% and the independent sky
  reference. They are excluded from the timing comparison. The full study
  generates this file automatically. To repeat only this step, call
  `MonteCarloValidation.refine(out)` on the existing output directory.
- The output directory also contains `primary.csv`, individual
  `runs-*.csv` timings and `mc-*.csv` batches. Regenerate the summary
  tables with `MonteCarloValidation.report(out)`.
  The summary rejects incomplete or duplicated samples, recorded Julia
  compilation, inconsistent solver results and failed tracer controls.
