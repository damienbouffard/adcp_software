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


if __name__ == "__main__":
    unittest.main()
