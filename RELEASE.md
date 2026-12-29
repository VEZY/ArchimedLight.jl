# Release Process

This checklist is for maintainers preparing a registered Julia release of
ArchimedLight.jl. Run it from the repository root unless noted otherwise.

Use a clean branch and keep a short release log with the version, date, commit
SHA, Julia version, platform, fixture artifact SHA256, and the result of each
gate below.

The `Test` workflow can run the fixture, both regression profiles, and optional
PlantSimEngine benchmark gates as independent jobs. Dispatch it on the candidate
branch with `release_validation=true`. A separate `media_validation=true`
dispatch generates documentation media for visual review. Neither dispatch
replaces that review or the comparison benchmark against the previous revision.

## Raster checks for the 0.5 candidate

The 0.4.3 tree and the candidate both used Julia 1.13.3 and registered
PlantGeom 0.21.4. Compare three runs of the 66 release scenes in the
[zenith archive](https://github.com/VEZY/ArchimedLight.jl/releases/tag/fixtures-zenith-5e990fb7).
The old version used projected-area weighting by default. The candidate ran
once with `area_ratio: true` explicitly set in each configuration and once
with the new default. The two cache pairs each use two configurations.

| Run | Strict scenes matching the old archive | Images below 35 dB |
|:--|--:|--:|
| 0.4.3 | 66 | 0 |
| Candidate, same weighting | 12 | 5 |
| Candidate, new default | 7 | 51 |

The three runs had identical scene and weather tables. Component identifiers,
areas and heights agreed across 930,094 rows. In the stacked plate case, rounding the lower boundary down at a grid
line gave 101 rows for two 1 m plates sampled at 1 cm. The corrected
grid has exactly 100. In the strict periodic test a 40 cm shadow spans 20
columns at each end of the plot. The three columns of ground cells therefore receive
14/34, 33/33 and 13/33 of the direct beam with projected-area weighting.
The matrix checks these fractions and the distribution after two transmissions
through the plates independently of the CSV references.

### Check the energy entering the plot

For the periodic `test-links-stats` scene, incoming PAR is
`528.16934242 W/m² × 0.48 × 0.022 m² × 1800 s = 10,039.44 J`.
There is continuous ground under the plant. With no scattering, first hits
should account for this energy. The 1 cm grid shows the largest change in
summed first-hit PAR among the 66 scenes at fixed weighting.

| Pixel pitch | 0.4.3, weighted | Candidate, weighted | Candidate, unweighted |
|:--|--:|--:|--:|
| 10 mm | 10,588.73 J | 10,040.55 J | 10,039.44 J |
| 2.5 mm | 10,071.31 J | 10,031.42 J | 10,039.44 J |
| 0.3125 mm | 10,043.50 J | 10,039.26 J | 10,039.44 J |

On the 4 m² coffee plot in `test-parallel`, the unweighted first hits sum to
1,825,353 J of PAR at all three pixel sizes. With projected-area weighting,
the candidate gives 1,786,905, 1,818,431 and 1,824,411 J at the original,
half and quarter pitches. The release tests check both PAR and NIR against
the incoming energy for these two scenes at two spatial resolutions.

### Inspect local changes

In `test-compare-cafeier1-lowsun`, the summed PAR for the first time step
changes by less than 0.03% at the same weighting, yet two small organs change
substantially. The values below are total incident PAR in W/m² at that step
with `area_ratio=true` throughout.

| Pixel pitch | Metamer 71, 0.4.3 | Metamer 71, candidate | Leaf 143, 0.4.3 | Leaf 143, candidate |
|:--|--:|--:|--:|--:|
| 27.66 mm | 6.29 | 118.54 | 132.61 | 43.12 |
| 13.83 mm | 17.66 | 104.25 | 95.63 | 89.95 |
| 6.91 mm | 90.88 | 95.49 | 91.58 | 86.38 |

Local differences shrink with finer sampling in this example. Check
convergence for the organs used in a coupled model. Matching the plot total
alone cannot establish local accuracy.

The five full-image comparisons below threshold at fixed weighting were
`test-cached-radiation`, `test-compare-cafeier1-lowsun`,
`test-compare-cafeier1-lowsun1800`, `test-customband` and
`test-links-pixeltable`. Changes to the automatic colour scale account
for most of the image differences. The full image, including the scale,
remains subject to the 35 dB threshold.

### Raster references for 0.5

The [raster dataset](https://github.com/VEZY/ArchimedLight.jl/releases/tag/fixtures-raster-5e8971ef)
preserves the historical weighting in all 66 scenes. All 68 configurations,
including two cache pairs, explicitly set `area_ratio: true`. The new archive
updates 122 numerical tables and the five images above. The original zenith
archive and all comparison thresholds remain unchanged. The independent
energy checks above cover the new unweighted default.

- Artifact tree `5e8971ef03bac44149c81037519432828f9ebd29`
- Archive SHA-256 `be44d44298e8e74f219f9d81a17a6536d4c8d3a34a2a2be083040c1c53dcae14`

[Documentation media](https://github.com/VEZY/ArchimedLight.jl/actions/runs/52412812150)
from `1da0161c` use the new default. The two posters and all 46 video frames
were reviewed at 900 × 700 pixels for camera placement, shadow movement,
time labels and incident PAR in W/m². The first scene has a wider colour
scale for small organs. SHA-256 checksums for the reviewed files follow.

```text
a98dbf6936f9dc2d3cdab08bf85652f47e65477dba2028eda3c1905c30b4dedf  docs/src/assets/archimedlight_day_cycle_1.mp4
318401be9348076d8decf0ed17ee94db78d7efcc3380ebb8c74aca08e9c28e2f  docs/src/assets/archimedlight_day_cycle_1.png
b4b5233b8fccb9bca4bb0c0cc73c63281fcd28d53814b65054b79353ef8c498c  docs/src/assets/archimedlight_day_cycle_2.mp4
ff95c3f4b7561cf4ebb2b2faae5e902934d28d6034e0fa8726503fe0449d6e4b  docs/src/assets/archimedlight_day_cycle_2.png
```

### Warm CPU and Metal steps

[Light vector benchmarks](benchmark/light_vector.jl) on an Apple M3 Max
with two Julia threads and Metal 1.13.0. Both caches were disabled and each
version used its default area weighting. These are medians in milliseconds
for a step without directional output, with 31 repetitions on the plates
and 11 on the coffee scene. GPU times include synchronization.

| Scene | CPU 0.4.3 | CPU candidate | Metal 0.4.3 | Metal candidate |
|:--|--:|--:|--:|--:|
| Finite plates | 2.24 | 2.21 | 5.51 | 5.26 |
| Periodic plates | 5.52 | 5.27 | 6.08 | 5.12 |
| Finite plates with scattering | 6.15 | 6.03 | 11.26 | 9.52 |
| Coffee, 118,848 faces | 223.39 | 226.21 | 50.23 | 50.26 |

Host allocation counts on coffee were 71,404,672 bytes on CPU and
3,187,744 bytes on Metal for each version. The CPU and GPU agreed on
the hit counts of all 4,057 coffee scene objects. Repeat on the target
device before drawing conclusions about small timing differences.

## Preparing the 0.4 candidate

Qualify the changes together. Geometry invalidation affects
the scene IDs used for selective outputs. The optional SkyDomes extension changes
the diffuse weights used by the radiation cache. Before registering a candidate,
record the results of the following checks on the same revision.

- Run the default suite with PlantGeom 0.21. Repeat the scene lifecycle,
  output, sky and internal prescribed-flux tests with PlantGeom 0.20 in a separate
  environment. The package supports both series.
- Follow the [hardware validation instructions](docs/src/gpu_backends.md).
  Require a real Metal device for the Apple run. Check CUDA separately on
  NVIDIA hardware. Compare identical scenes with both caches disabled and
  report the selected backend, warm step time and host allocations. Use the
  [plate and coffee benchmarks](benchmark/README.md) with the direction
  disabled, on selected organs and on all receivers.
- Check that a moving explicit sun changes the PAR moment while the
  longwave sky view remains fixed. For the latter, use the opaque geometric
  tests in `test/finite-projection-test.jl`. Historical Java `sky_fraction`
  values describe a different quantity. Keep the remaining radiative
  comparisons and tolerances unchanged.
- Replay the three zenith cases on the previous release and the candidate
  with the published fixture archive. The archived values predate the pole
  correction in `8722ff0e`. Record differences for `test-compare-sky46`,
  `test-hitcount2` and `test-links-sensor-plates2`. Validate any corrected
  reference separately and preserve its hashes. Qualify the fixture suite
  and both regression profiles against the intended reference before
  updating the artifact binding.
- After the last change under `src/`, [rebuild the voxel demo](docs/voxel_wasm/README.md)
  and compare the emitted Wasm against the public Julia solver for all
  144 cases. Export only after the comparison succeeds. Check the published
  receipt with `node docs/voxel_wasm/check_published.mjs`, then build the
  documentation and check both interactive examples.

For the user-facing migration, see the [sky-view definition](docs/src/outputs.md)
and [weather interval rules](docs/src/reference_meteo.md). Check a downstream
growth simulation with per-organ outputs and an energy balance using the
geometric sky factor before releasing.

### Zenith reference for 0.4

The [zenith dataset](https://github.com/VEZY/ArchimedLight.jl/releases/tag/fixtures-zenith-5e990fb7)
uses a separate data tag so that the package can download the reference before
registration. The dataset changes six CSV files for the three cases above.
Inputs, images and tolerances stay unchanged. Keep the historical asset available
for reproducing earlier results.

- Artifact tree `5e990fb70b6af6148bf92d113ed00e858e8be6ce`
- Archive SHA-256 `103f2118b791973735f8a916ef5a0b51c9a68b0b5bb301e9b8305e9dcba10af3`

## v0.2.0 dependency migration

Use registered PlantGeom 0.20, PlantMeteo 0.9, MultiScaleTreeGraph 0.16, and
PlantSimEngine 0.15. PlantSimEngine remains optional: test it through the test
project and the dedicated `benchmark/plantsimengine` project, without adding it
to the package's direct dependencies.

The v0.1.3 release has no uploaded fixture asset, so the URL recorded in
`Artifacts.toml` returns 404. Preserve that original record: its checksum
identifies the missing historical reference, not the package being tested.

For PR #51, an independent local reference was reconstructed on 2026-09-21
with the released v0.1.3 source (`72402a91250443412465b27653a96fca68f7e3ae`).
The inputs came from the published v0.1.2 fixture archive (SHA-256
`761cc512e91bc90e6e0a74644e077da49358839ccfdedb6e7748c11ba8a6a92e`).
All 66 fixtures were regenerated with the unchanged v0.1.3 numeric and image
generators in an isolated environment. The candidate did not generate its own
reference. Julia 1.12.1 resolved registered PlantGeom 0.19.2, PlantMeteo 0.8.5,
and MultiScaleTreeGraph 0.15.5 for the historical source; the exact environments
and input/reference hashes are retained with the validation evidence.

The separately identified local archive is
`archimedlight-v0.1.3-reconstructed-2026-09-21.tar.gz`:

- artifact tree: `e2c6d9f98bf5f58e231a226a400665fa91fbdaf1`
- SHA-256: `5f6e2450a2d13ea4d04e05a35352461d566ad3e3c12efabfb40acbbed069883f`
- 66 fixtures, 367 CSV references, and 66 reference images

These hashes differ from the missing original archive. Treat this as a
reconstruction from released code, not an exact recovery of that archive.
Use `ARCHIMEDLIGHT_RELEASE_FIXTURES_DIR` to point both regression profiles and
the `:release` tests at the extracted reconstruction. Keep the existing
tolerances and verify that the frozen reference hashes are unchanged after
testing. Reconstruction alone does not establish that a candidate passes.

Before a future release uses this reconstruction in CI, publish it under a
distinct asset name and explicitly update `Artifacts.toml` with its verified
URL and hashes. No release asset is published by the PR #51 validation, and
the original artifact record remains unchanged. The v0.1.3 baseline notes
below remain historical.

## v0.1.3 Registry Baseline

`0.1.3` is the compatibility baseline for ArchimedLight's first release in
Julia's General registry. Earlier GitHub `0.1.x` tags were development
snapshots and are outside this stability promise.

The v0.1.3 reference refresh covers the corrected sunset hour angle and its
downstream radiation fields, plus two already-reviewed light-transfer
corrections included in the release commit: transparency in the fast upper-hit
path and authoritative explicit sun/partition inputs in directional substeps.
The reviewed release-fixture manifest is:

| Fixture | Affected step(s) | Accepted reason |
| --- | --- | --- |
| `test-cached-radiation` | 0, 12:00-12:30 | the fast upper-hit path now applies the model's `transparency: 0.1`; paired cache paths must still agree |
| `test-cached-radiation3` | 1, 05:30-06:00; sunlit steps 1-4 | corrected dawn overlap plus the fast upper-hit transparency correction; paired cache paths must still agree |
| `test-cached-radiation4` | 1, 05:30-06:00 | corrected dawn overlap |
| `test-compare-cafeier1` | 20, 18:00-18:30 | corrected sunset overlap |
| `test-compare-cafeier1-lowsun` | 1, 18:00-18:30 | corrected sunset overlap |
| `test-compare-cafeier1-lowsun1800` | 0, 18:00-18:30 | corrected sunset overlap |
| `test-compare-cafeier2` | 20, 18:00-18:30 | corrected sunset overlap |
| `test-compare-cafeier3` | 20, 18:00-18:30 | corrected sunset overlap |
| `test-compare-cafeier4` | 20, 18:00-18:30 | corrected sunset overlap |
| `test-compare-cafeier5` | 20, 18:00-18:30 | corrected sunset overlap |
| `test-links-pixeltable2` | 20, 18:00-18:30 | corrected sunset overlap |
| `test-timestep2-manysteps` | 3, 05:30-05:35 | corrected interval is before dawn and therefore has zero radiation |
| `test-timestep2-onestep` | 0, 05:15-05:45 | corrected dawn overlap |
| `test-timestep3-manysteps` | 2, 18:25-18:30 | corrected interval is after sunset and therefore has zero radiation |
| `test-timestep3-onestep` | 0, 05:15-05:45 | corrected dawn overlap |
| `test-hitcount` | 0, 11:50-11:51 | the fast upper-hit path now applies the model's `transparency: 0.1` |
| `test-hitcount2` | 0, 12:00-12:30 | the fast upper-hit path now applies the model's `transparency: 0.1` |
| `test-links` | 0, 08:00-08:30 | the fast upper-hit path now applies the model's `transparency: 0.1` |
| `test-links2` | 0, 08:00-08:30 | the fast upper-hit path now applies the model's `transparency: 0.1` |
| `test-links3` | 0, 08:00-08:30 | the fast upper-hit path now applies the model's `transparency: 0.1` |
| `test-links4` | 0, 08:00-08:30 | the fast upper-hit path now applies the model's `transparency: 0.1` |
| `test-toricity-two-simpleplants-border` | 0, 09:00-09:30 | explicit sun coordinates and direct fraction are now retained by directional substeps |
| `test-weighted-sun` | 2 and 28 | corrected dawn/sunset overlap and duration-weighted representative sun |

For the solar and explicit-partition fixtures, only solar-position, radiation,
derived flux/energy, and radiative image coloring may change. Meteo inputs,
geometry, topology, camera, silhouettes, component area, barycentres, and sky
fractions must remain stable. For the eight transparency fixtures, incident
flux/energy, `sky_fraction`, and radiative coloring may change by the model's
10% transparent share; sky forcing, meteo inputs, geometry, topology, camera,
silhouettes, component area, and barycentres must remain stable.

## 1. Choose The Version

1. Pick the SemVer version to register, for example `0.4.0`.
2. Update `Project.toml`.
3. Update citation metadata:
   - `CITATION.cff`
   - `CITATION.bib`
4. Check release-facing URLs and repository metadata:
   - `README.md`
   - `docs/make.jl`
   - `.lychee.toml`
   - `Artifacts.toml`, if a new release fixture artifact will be published

The git tag produced by Julia registration/TagBot must match the version, for
example `v0.4.0`.

## 2. Run The Fast Gate

```bash
julia --project=test test/runtests.jl
```

This runs the default `@testitem` suite and excludes only tests tagged
`:release`. The fast suite includes the package quality checks in
`test/aqua-test.jl` and the public API JET smoke checks in `test/jet-test.jl`.

Useful focused runs:

```bash
julia --project=test -e 'using TestItemRunner; TestItemRunner.run_tests("test"; filter=ti -> :fast in ti.tags, verbose=true)'
julia --project=test -e 'using TestItemRunner; TestItemRunner.run_tests("test"; filter=ti -> :aqua in ti.tags, verbose=true)'
julia --project=test -e 'using TestItemRunner; TestItemRunner.run_tests("test"; filter=ti -> :jet in ti.tags, verbose=true)'
```

## 3. Run The Documentation Gate

Generate the README and documentation videos by manually dispatching the
`Test` workflow on the candidate branch with `media_validation=true`:

```bash
gh workflow run Test.yml --repo VEZY/ArchimedLight.jl --ref CANDIDATE_BRANCH -f media_validation=true
```

The optional job uses Ubuntu, Xvfb, and Mesa software OpenGL. It runs both
original scenes with their existing camera, meteorology, materials, and render
settings. It removes old media before rendering and accepts only four fresh,
nonempty outputs. The `documentation-media` artifact includes the two MP4s,
their poster PNGs, commit and dependency records, checksums, and measured
resource use. The normal `Docs` workflow does not repeat this expensive render.

The complete two-scene [validation run for the 0.2 migration](https://github.com/VEZY/ArchimedLight.jl/actions/runs/35581953297)
completed on a standard 16 GB Ubuntu runner, with a peak resident memory of
about **13.33 GiB** and a render time of **10 min 27 s**. This is a measurement
of these scenes and this environment, not a guarantee that other scenes or
future versions fit. Keep a local machine or a runner with more memory as a
fallback if the job runs out of memory; do not reduce the scientific scenario
to make the release gate pass. For local generation:

```bash
julia --project=docs/make_video -e 'using Pkg; Pkg.develop(path=pwd()); Pkg.instantiate()'
julia --project=docs/make_video docs/make_video/make_video.jl
```

**Visual review is required after either generation route.** Download and
inspect both complete videos and both poster PNGs before promoting them to
`docs/src/assets/archimedlight_day_cycle_{1,2}.{mp4,png}`. Check the scene,
camera, shadows through time, colour scale, units, and labels against the
selected output field. Record the generating commit, checksums, and review
result, then commit all four accepted files with the release changes. A green
render job alone does not satisfy this review gate.

Record platform pixel-density differences rather than resampling generated
assets to conceal them. The measured CI output is 900×700 pixels for the
unchanged `Figure(size=(900,700))`; the previous HiDPI assets were 1800×1400.

Build the manual:

The executable coffee tutorials explicitly use 1 cm pixels for quick learning
examples instead of the default 1 mm pixels in `example_2/config.yml`.
The ten-hour tutorial also reuses directional responses with `cache_radiation`.

```bash
julia --project=docs docs/make.jl
```

Run doctests:

```bash
julia --project=docs -e 'using Documenter: DocMeta, doctest; using ArchimedLight; DocMeta.setdocmeta!(ArchimedLight, :DocTestSetup, :(using ArchimedLight); recursive=true); doctest(ArchimedLight)'
```

Run the link checker when `lychee` is available:

```bash
lychee --config .lychee.toml README.md docs/src
```

The GitHub `Docs` workflow also instantiates the docs environment, runs
doctests, then deploys with `julia-actions/julia-docdeploy`. It runs on pushes
to `main`, tags, relevant pull requests, and manual dispatch. `DOCUMENTER_KEY`
must be configured for deployment and for TagBot.

## 4. Prepare Release Fixtures

Heavy full-fixture data stays outside the package repository and is exposed
through the lazy artifact in `Artifacts.toml`.

By default, keep using the current release fixture artifact. Only rebuild and
publish a new dataset when the release tests or regression matrix reveal changes
that are expected, reviewed, and accepted as the new reference behavior.

Run release tests against the artifact recorded in `Artifacts.toml`:

```bash
julia --project=test -e 'using TestItemRunner; TestItemRunner.run_tests("test"; filter=ti -> :release in ti.tags, verbose=true)'
```

If the artifact URL is not available yet, or if you want to test a local fixture
checkout directly, point the harness at an extracted dataset:

```bash
ARCHIMEDLIGHT_RELEASE_FIXTURES_DIR=/path/to/release-fixtures \
julia --project=test -e 'using TestItemRunner; TestItemRunner.run_tests("test"; filter=ti -> :release in ti.tags, verbose=true)'
```

To inspect visual drift:

```bash
ARCHIMEDLIGHT_RELEASE_FIXTURES_DIR=/path/to/release-fixtures \
julia --project=test scripts/render_release_fixture_diffs.jl --all
```

If the observed changes are not intended, fix the code and keep the existing
fixture artifact. If the changes are intended and the heavy fixture dataset
already contains the accepted references, build a new data-only artifact tarball
from that checkout:

```bash
dataset=fixtures-my-new-dataset
julia --project=. scripts/build_release_fixture_artifact.jl \
  --test-root /path/to/heavy-test-root \
  --tarball /tmp/archimedlight-release-fixtures-${dataset}.tar.gz \
  --url https://github.com/VEZY/ArchimedLight.jl/releases/download/${dataset}/archimedlight-release-fixtures-${dataset}.tar.gz
```

If the current Julia outputs are the intended new references, let the script
refresh them before packaging and binding:

```bash
dataset=fixtures-my-new-dataset
julia --project=. scripts/build_release_fixture_artifact.jl \
  --test-root /path/to/heavy-test-root \
  --tarball /tmp/archimedlight-release-fixtures-${dataset}.tar.gz \
  --refresh-references \
  --url https://github.com/VEZY/ArchimedLight.jl/releases/download/${dataset}/archimedlight-release-fixtures-${dataset}.tar.gz
```

The script prints the artifact `git-tree-sha1`, tarball `sha256`, and a UTC
timestamp. Record these in the release log. The URL does not need to exist yet,
but the tarball uploaded later must match the SHA256 recorded in
`Artifacts.toml`.

Upload the exact verified tarball asset named in the `Artifacts.toml` URL to the
GitHub release before General registration. Do not rebuild or refresh references
at that point: the uploaded bytes must be the same bytes tested locally.

### Rebuild the complete bundle after reviewing changed figures

Updating PNGs alone does not update the numeric references. For an accepted
computation change such as the Lambertian correction, regenerate both the CSVs
and images before packaging the new release dataset. Use the fixture directory
you reviewed as the source; do not modify a historical artifact in place.

In a Kaimon Julia session for this repository's `test/` project:

```julia
repo_root = dirname(dirname(Base.active_project()))
source_root = "/path/to/reviewed-release-fixtures"
working_root = joinpath(mktempdir(), "release-fixtures")
cp(source_root, working_root)

dataset = "fixtures-my-new-dataset" # Choose an unused data tag.
asset = "archimedlight-release-fixtures-$(dataset).tar.gz"
tarball = joinpath(tempdir(), asset)
url = "https://github.com/VEZY/ArchimedLight.jl/releases/download/$(dataset)/$(asset)"

include(joinpath(repo_root, "scripts", "build_release_fixture_artifact.jl"))
main([
    "--test-root", working_root,
    "--refresh-references",
    "--tarball", tarball,
    "--url", url,
])
```

This simulates every enabled fixture, regenerates its numeric and visual
references, builds the archive, and updates `Artifacts.toml` with the new
artifact tree hash, download URL, and archive SHA-256. It does not upload the
archive or create a release. If all CSVs and PNGs have already been regenerated
and reviewed, omit `--refresh-references` to package those exact references.

Review the regenerated figures and numeric changes. Then test the packaged
artifact itself, rather than only its working copy, in the same session:

```julia
using Artifacts: artifact_hash, artifact_path
using TestItemRunner

hash = artifact_hash("archimedlight-release-fixtures", joinpath(repo_root, "Artifacts.toml"))
ENV["ARCHIMEDLIGHT_RELEASE_FIXTURES_DIR"] = artifact_path(hash)
TestItemRunner.run_tests(repo_root; filter=ti -> :release in ti.tags, verbose=true)
```

Keep the printed hashes with the release evidence and upload that exact
`tarball` as the release asset. A refresh establishes the proposed baseline;
the numerical and visual review establishes whether its changes are accepted.

## 5. Run The Regression Matrix

Run the normal matrix:

```bash
julia --project=test test/regression_matrix/runtests.jl
```

Run the release profile against the recorded artifact:

```bash
ARCHIMEDLIGHT_REGRESSION_PROFILE=release \
julia --project=test test/regression_matrix/runtests.jl
```

Or run it against a local extracted fixture dataset:

```bash
ARCHIMEDLIGHT_REGRESSION_PROFILE=release \
ARCHIMEDLIGHT_RELEASE_FIXTURES_DIR=/path/to/release-fixtures \
julia --project=test test/regression_matrix/runtests.jl
```

The matrix writes `regression_report.csv` under
`test/regression_matrix/reports/latest` by default. To keep release evidence
outside the working tree:

```bash
ARCHIMEDLIGHT_REGRESSION_REPORT_DIR=/tmp/archimedlight-regression-v0.4.0 \
julia --project=test test/regression_matrix/runtests.jl
```

Only strict cases fail the test run on drift; non-strict cases are report-only.
Use the report to decide whether observed drift is expected before registering.

Refresh in-repo baselines only when the drift is intended:

```bash
ARCHIMEDLIGHT_REGRESSION_UPDATE=true julia --project=test test/regression_matrix/runtests.jl
```

## 6. Run Benchmarks

Dispatch the GitHub `Benchmarks` workflow, or run the benchmark project locally
if needed:

```bash
julia --project=benchmark benchmark/benchmarks.jl
```

Record the first baseline for the release, especially one-step, cached series,
and scattering-heavy cases. The GitHub workflow uses
`MilesCranmer/AirspeedVelocity.jl@action-v1` and can be run manually.

Run the optional PlantSimEngine extension separately following
[`benchmark/README.md`](benchmark/README.md). Its cases cannot be compared
against ArchimedLight 0.1.x, which has no extension.

## 7. Review Automation And Secrets

Before registering, verify:

- `Register Package` workflow exists and can be manually dispatched with the
  intended version.
- `TagBot` workflow has access to `GITHUB_TOKEN` and `DOCUMENTER_KEY`.
- `Docs` workflow has access to `DOCUMENTER_KEY`.
- `Test` workflow is green on the release commit, including tags.
- `CODECOV_TOKEN` is configured if coverage upload is expected.

Repository automation relevant to release:

- `.github/workflows/Register.yml`: manual Julia General registration action.
- `.github/workflows/TagBot.yml`: creates the git tag and GitHub release after
  the General registry PR is merged.
- `.github/workflows/Docs.yml`: builds, doctests, and deploys documentation.
- `.github/workflows/Test.yml`: runs the test matrix on `main`, tags, and
  manual dispatch.
- `.github/workflows/Benchmarks.yml`: runs AirspeedVelocity benchmarks.

## 8. Register The Release

1. For a new dataset, publish the reviewed tarball under its own data tag
   as a GitHub prerelease. Verify the SHA-256 of a fresh download from the URL
   in `Artifacts.toml` and the extracted artifact tree. Reuse an existing asset
   unchanged when its references still apply.
2. Run the release checks against the published artifact. Confirm the
   candidate installs in a clean environment and passes the README smoke test.
3. Merge the reviewed changes, record the exact `main` commit and wait for
   `Test` and `Docs` to pass. Recheck the version and citation metadata.
4. Dispatch `Register Package` with the exact version, for example `0.4.0`.
   Confirm the Julia General registry PR refers to the tested tree.
5. After General merges the registration, verify that TagBot created the
   expected tag and GitHub release for that commit.
6. Confirm `Test` and `Docs` pass on the tag and verify the
   [stable documentation](https://VEZY.github.io/ArchimedLight.jl/stable/).

## 9. Post-Release Checks

- Install the registered version in a fresh temporary environment.
- Run a small smoke example from the README or Getting Started docs.
- Confirm the GitHub release notes, citation metadata, and docs all mention the
  same version.
- Verify the installed package can fetch its fixtures through `Artifacts.toml`.
