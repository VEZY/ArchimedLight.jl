"""Smoke-test the C++17 oracle with synthetic periodic planes, without Julia."""

import csv
import math
from pathlib import Path
from statistics import mean
import struct
import subprocess
import sys
import tempfile
import unittest


def plane(x, width, z):
    """Two triangles spanning the plot depth of three metres."""
    a, b = (x, 0, z), (x + width, 0, z)
    c, d = (x + width, 3, z), (x, 3, z)
    return [a + b + c, a + c + d]


def scene(leaves=(), directions=((0, 0, 1, 1),), width=2, reverse_ground=False):
    # Irradiate only the last node for scattering. The primary ray probe
    # should independently identify which object is visible from the sky.
    surfaces = [plane(0, 2, 0), *leaves]
    out = bytearray(struct.pack("<8siiidd", b"ALMC0001", len(surfaces),
                                2 * len(surfaces), len(directions), width, 3))
    for j, triangles in enumerate(surfaces):
        a = (triangles[0][3] - triangles[0][0]) * 3
        out.extend(struct.pack("<iidd", j + 31, j == 0, j == len(leaves), a))
    for j, triangles in enumerate(surfaces):
        for points in triangles:
            if j == 0 and reverse_ground:
                points = points[:3] + points[6:] + points[3:6]
            out.extend(struct.pack("<i9d", j, *points))
    for direction in directions:
        out.extend(struct.pack("<4d", *direction))
    return out


class TracerTests(unittest.TestCase):
    def trace(self, mesh, threads=2, batches=5, n=2000, fail=False, mode=None):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "test.bin"
            path.write_bytes(mesh)
            cmd = [executable, path, str(batches), str(n), str(threads), "123"]
            if mode is not None:
                cmd.append(mode)
            p = subprocess.run(cmd, capture_output=True, text=True, timeout=30)
        if fail:
            self.assertNotEqual(p.returncode, 0)
            self.assertIn("trace:", p.stderr)
            return
        self.assertEqual(p.returncode, 0, p.stderr)
        rows = list(csv.DictReader(p.stdout.splitlines()))
        self.assertEqual([int(row["batch"]) for row in rows], list(range(batches)))
        for row in rows:
            self.assertEqual(int(row["n"]), n)
        return rows

    def test_isolated_plane(self):
        for row in self.trace(scene()):
            for name in ("nir_total", "par_total", "nir_soil", "par_soil", "escape_uniform",
                         "sky_nir_total", "sky_par_total", "sky_nir_soil", "sky_par_soil"):
                self.assertEqual(float(row[name]), 1.0)
            for name in ("first_veg", "nir_first_bounce"):
                self.assertEqual(float(row[name]), 0.0)

    def test_two_complete_planes(self):
        # The upper plane straddles the boundary. All upper and lower hits
        # alternate, with a 1/2 probability of escaping at each encounter.
        mesh = scene([plane(1.25, 2, 1)])
        self.assertEqual(self.trace(mesh, threads=1), self.trace(mesh, threads=3))
        rows = self.trace(mesh, n=40000)

        def check(name, exact, tolerance):
            self.assertAlmostEqual(mean(float(row[name]) for row in rows), exact,
                                   delta=tolerance, msg=name)

        check("first_veg", 1, 0)
        check("escape_uniform", 0.5, 0.007)
        check("nir_first_bounce", 0.45, 0.007)
        for band, coefficient in (("nir", 0.90), ("par", 0.15)):
            x = coefficient / 2
            check(band + "_total", 1 / (1 - x), 0.02)
            check(band + "_soil", x / (1 - x*x), 0.01)
            check("sky_" + band + "_total", 1 / (1 - x), 0.02)
        check("square_W", 5.99474687095, 0.22)

    def test_opaque_ground(self):
        # The upper plane sends half its scattered power down. All reflected
        # ground power returns to the upper plane, independent of vertex order.
        upper = [plane(1.25, 2, 1)]
        mesh = scene(upper, reverse_ground=True)
        self.assertEqual(self.trace(mesh, mode="opaque", threads=1),
                         self.trace(scene(upper), mode="opaque", threads=3))
        rows = self.trace(mesh, n=40000, mode="opaque")

        def check(name, exact, tolerance):
            self.assertAlmostEqual(mean(float(row[name]) for row in rows), exact,
                                   delta=tolerance, msg=name)

        check("first_veg", 1, 0)
        check("escape_uniform", 1 / 3, 0.007)
        check("nir_first_bounce", 0.45, 0.007)
        for band, down, up in (("nir", 0.45, 0.30), ("par", 0.075, 0.10)):
            check(band + "_total", (1 + down) / (1 - down * up), 0.01)
            check(band + "_soil", down / (1 - down * up), 0.008)
            check("sky_" + band + "_total", (1 + down) / (1 - down * up), 0.01)

    def test_independent_illumination(self):
        mesh = scene([plane(0, 2, 1)])
        # Move the supplied energy from the leaf to opaque ground. Sky
        # illumination must still start at the leaf regardless of these weights.
        struct.pack_into("<d", mesh, 36 + 8, 1)
        struct.pack_into("<d", mesh, 36 + 24 + 8, 0)
        rows = self.trace(mesh, n=20000, mode="opaque")
        self.assertAlmostEqual(mean(float(r["sky_nir_soil"]) for r in rows),
                               0.45 / (1 - 0.45 * 0.30), delta=0.01)
        self.assertAlmostEqual(mean(float(r["nir_soil"]) for r in rows),
                               1 / (1 - 0.45 * 0.30), delta=0.01)

    def test_opaque_constraints(self):
        for z in (-0.25, 0):
            self.trace(scene([plane(0, 2, z)]), mode="opaque", fail=True)
        self.trace(scene(), mode="unknown", fail=True)

    def test_periodic_sunlight(self):
        # Vertically aligned half-width leaves. Vertical rays see a half tile.
        # At 45 degrees the projections are complementary and no soil is visible.
        leaves = [plane(0, 1, 1), plane(0, 1, 2)]
        d = math.sqrt(0.5)
        for directions, fraction in [
            ([(0, 0, 1, 1)], 0.5),
            ([(d, 0, d, 1)], 1.0),
            ([(1e-17, 0, 1, 1), (-d, 0, d, 3)], 0.875),
        ]:
            rows = self.trace(scene(leaves, directions), n=5000)
            self.assertAlmostEqual(mean(float(row["first_veg"]) for row in rows),
                                   fraction, delta=0.02)

    def test_invalid_inputs(self):
        invalid_face = scene()
        struct.pack_into("<i", invalid_face, 36 + 24, 1)
        tilted = scene()
        struct.pack_into("<d", tilted, 36 + 24 + 4 + 16, 1)
        for mesh in (tilted, b"", scene()[:-1], scene() + b"x", scene(width=0), invalid_face,
                     scene(directions=[(0, 0, -1, 1)]),
                     scene(directions=[(0, 0, 1, math.nan)]),
                     scene(directions=[(0, 0, 1, 0)])):
            self.trace(mesh, fail=True)
        self.trace(scene(), n=0, fail=True)
        self.trace(scene(), threads=0, fail=True)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("Usage: python3 test_trace.py path/to/trace")
    executable = Path(sys.argv.pop()).resolve()
    unittest.main()
