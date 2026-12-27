"""Aggregate independent batches and repeated Julia runs. Python standard library only."""
import csv
import math
from pathlib import Path
from statistics import mean, median, stdev
import sys


def read(path):
    with path.open(newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        raise ValueError(f"No data in {path}")
    return rows


def save(path, records):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(records[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(records)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def components(tag, band, total, soil):
    leaf_coeff, soil_coeff = (0.90, 0.30) if band == "nir" else (0.15, 0.10)
    if not tag.endswith("-opaque"):
        soil_coeff = leaf_coeff
    # Compute derived quantities on paired samples, before estimating uncertainty.
    return dict(total=total, veg=total - soil, soil=soil, added=total - 1,
                absorbed=(1 - leaf_coeff) * (total - soil) + (1 - soil_coeff) * soil)


def summarize_reference(folder, tag, uniform_escape):
    batches = read(folder / f"mc-{tag}.csv")
    # Two-sided 95% Student interval for 200 independent batch means.
    require([int(r["batch"]) for r in batches] == list(range(200)), "expected 200 batches")
    sizes = {int(r["n"]) for r in batches}
    require(sizes == {25000}, "expected 25000 paths per batch")
    out = dict(scene=tag, paths=200 * sizes.pop())
    for row in batches:
        for band in ("nir", "par", "sky_nir", "sky_par"):
            values = components(tag, band.split("_")[-1], float(row[band + "_total"]),
                                float(row[band + "_soil"]))
            for key, value in values.items():
                row[band + "_" + key] = value
    for column in list(batches[0])[2:]:
        values = [float(r[column]) for r in batches]
        require(all(math.isfinite(x) and x >= 0 for x in values), f"invalid {column}")
        out[column] = mean(values)
        out[column + "_half95"] = 1.972 * stdev(values) / math.sqrt(len(values))
    # Gross failures in the oracle need to stop the comparison. A 95% confidence
    # interval is not a suitable pass/fail criterion across multiple scenes.
    for name, exact in (("escape_uniform", uniform_escape), ("square_W", 5.99474687095)):
        require(abs(out[name] - exact) <= 5 * out[name + "_half95"] / 1.972,
                f"{tag} failed the {name} control")
    return out


def compare(folder, tag, mc, repeats, first_fraction):
    samples = read(folder / f"runs-{tag}.csv")
    groups = {}
    for row in samples:
        require(row["scene"] == tag, "scene mismatch")
        key = row["grid"], float(row["threshold"]), int(row["max_iter"])
        groups.setdefault(key, []).append(row)
    grids = {"turtle16", "turtle46", "rings64", "fibonacci64"}
    expected = {(g, t, cap) for g in grids for t, cap in [(0.01, 20), (0.001, 100), (0.0001, 100)]}
    require(set(groups) == expected, f"incomplete grid or unexpected settings in {tag}")
    for (grid, threshold, max_iter), group in groups.items():
        require(sorted(int(r["rep"]) for r in group) == list(range(1, repeats + 1)),
                f"missing or duplicate samples in {tag}, {grid}")
        for key in ("it", "nmiss", "nir_total", "nir_soil", "par_total", "par_soil"):
            require(all(math.isclose(float(r[key]), float(group[0][key]), rel_tol=1e-10)
                        for r in group), f"non-reproducible {key}")
        out = dict(scene=tag, grid=grid, threshold=threshold, max_iter=max_iter,
                   iterations=int(group[0]["it"]), unconverged=int(group[0]["nmiss"]))
        for band in ("nir", "par"):
            total = float(group[0][band + "_total"])
            soil = float(group[0][band + "_soil"])
            for component, estimate in components(tag, band, total, soil).items():
                key = f"{band}_{component}"
                out[key + "_error_pct"] = 100 * (estimate / mc[key] - 1)
                # Re-express the solver's actual energy per incident plot joule.
                # "added" subtracts the solver's own order zero before scaling.
                sky_key = "sky_" + key
                out[sky_key + "_error_pct"] = 100 * (first_fraction * estimate / mc[sky_key] - 1)
        out["remaining_nir_pct"] = 100 * float(group[0]["nir_residual"])
        require(all(float(r["compile_s"]) == 0 for r in group), "repeat with a warm process")
        for key in ("empty_s", "reusable_s", "cache_bytes"):
            out[key] = median(float(r[key]) for r in group)
        yield out


def report(folder, repeats=3, expected_scenes=None):
    primary = read(folder / "primary.csv")
    comparison, references, interception = [], [], []
    tags = list(dict.fromkeys(r["scene"] for r in primary))
    if expected_scenes is not None:
        require(set(tags) == set(expected_scenes), "missing or unexpected scene")
    for tag in tags:
        inputs = [r for r in primary if r["scene"] == tag]
        settings = {(float(r["pixel"]), r["area_ratio"]) for r in inputs}
        require(len(inputs) == 4 and settings == {(p, a) for p in (0.01, 0.02) for a in ("true", "false")},
                f"{tag} needs both pitches and both area corrections")
        mc = summarize_reference(folder, tag, float(inputs[0]["escape_uniform"]))
        references.append(mc)
        for row in inputs:
            # Vegetation and closure use the incoming plot energy as denominator.
            interception.append(dict(scene=tag, pixel_m=row["pixel"], area_ratio=row["area_ratio"],
                first_veg=float(row["first_veg"]), mc_first_veg=mc["first_veg"],
                first_veg_delta_pp=100 * (float(row["first_veg"]) - mc["first_veg"]),
                closure_pct=100 * float(row["closure"])))
        base = next(r for r in inputs if r["area_ratio"] == "true" and float(r["pixel"]) == 0.02)
        fraction = float(base["first_J"]) / float(base["input_J"])
        comparison.extend(compare(folder, tag, mc, repeats, fraction))
    save(folder / "reference.csv", references)
    save(folder / "interception.csv", interception)
    save(folder / "accuracy.csv", comparison)
    print(f"Compared {len(tags)} scenes and {len(comparison)} configurations")


if __name__ == "__main__":
    report(Path(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 3, sys.argv[3:] or None)
