"""Compare the Aquadopp HR reader with Nortek's text exports.

Runs on the files in data/Level0/datasets_Aquadopp (not versioned); skipped without them.
"""
import unittest
from pathlib import Path

import numpy as np

FILES = [p for p in sorted(Path(__file__).parents[1].glob("data/Level0/datasets_Aquadopp/*/*.PRF"))
         if p.with_suffix(".v1").exists()]
N = 1000


@unittest.skipUnless(FILES, "no Aquadopp sample data")
class AquadoppHR(unittest.TestCase):
    def test_profiles_match_exports(self):
        import dolfyn

        def export(path, ext):
            return np.loadtxt(path.with_suffix(ext), max_rows=N)[:, 2:].T

        for path in FILES:
            with self.subTest(file=path.name):
                ds = dolfyn.read(str(path), nens=N)
                for beam in range(3):
                    for variable, letter, tolerance in [("vel", "v", 1e-6), ("amp", "a", 0), ("corr", "c", 0)]:
                        expected = export(path, ".%s%d" % (letter, beam + 1))
                        difference = np.abs(ds[variable].values[beam] - expected).max()
                        self.assertLessEqual(difference, tolerance, "%s beam %d" % (variable, beam + 1))


def nortek_enu(path):
    """ENU velocities from the text exports with the formulas of Nortek's Transform.m."""
    text = path.with_suffix(".hdr").read_text(errors="replace")
    rows = text.split("Transformation matrix")[1].split("\n")[:3]
    T = np.array([[float(v) for v in row.split()[-3:]] for row in rows])
    sen = np.loadtxt(path.with_suffix(".sen"), max_rows=N, dtype=str)
    beam = np.stack([np.loadtxt(path.with_suffix(".v%d" % i), max_rows=N)[:, 2:].T for i in (1, 2, 3)])
    if int(sen[0, 9][-1]):  # status bit 0: down-looking
        T[1:] *= -1
    h, p, r = (np.radians(sen[:, i].astype(float)) for i in (12, 13, 14))
    h = h - np.pi / 2
    z, o = np.zeros_like(h), np.ones_like(h)
    H = np.array([[np.cos(h), np.sin(h), z], [-np.sin(h), np.cos(h), z], [z, z, o]])
    P = np.array([[np.cos(p), -np.sin(p) * np.sin(r), -np.cos(r) * np.sin(p)],
                  [z, np.cos(r), -np.sin(r)],
                  [np.sin(p), np.sin(r) * np.cos(p), np.cos(p) * np.cos(r)]])
    return np.einsum("ikt,kjt,jl,lct->ict", H, P, T, beam)  # component, cell, time


@unittest.skipUnless(FILES, "no Aquadopp sample data")
class AquadoppEarth(unittest.TestCase):
    def test_rotation_matches_nortek_formulas(self):
        import dolfyn

        for path in FILES:
            with self.subTest(file=path.name):
                ds = dolfyn.read(str(path), nens=N)
                dolfyn.rotate2(ds, "earth")
                # exports are rounded (0.1 deg, 0.1 mm/s, 4-digit matrix)
                np.testing.assert_allclose(ds["vel"].values, nortek_enu(path), rtol=0, atol=1e-3)


if __name__ == "__main__":
    unittest.main()
