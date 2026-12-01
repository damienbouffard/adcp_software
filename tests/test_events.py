"""Manual event flags."""
import tempfile
import unittest
from pathlib import Path

import numpy as np

from adcp_pipeline.events import EVENT, apply_events

HEADER = "start;stop;parameter;depth;comments\n"


def data():
    shape = (4, 5)  # depths, times: one per hour from 2021-06-25 00:00 UTC
    return {"time": 1624579200.0 + 3600 * np.arange(5), "depth": np.array([4.0, 3.0, 2.0, 1.0]),
            "u_qual": np.full(shape, 4, dtype=np.int16), "w_qual": np.zeros(shape, dtype=np.int16)}


def run(lines):
    d = data()
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "events.csv"
        path.write_text(HEADER + lines, encoding="utf-8")
        apply_events(d, path)
    return d


class Events(unittest.TestCase):
    def test_all_variables_all_depths_ends_included(self):
        d = run("20210625 01:00:00;20210625 02:00:00;All;All;Maintenance\n")
        np.testing.assert_array_equal(d["w_qual"][0], [0, EVENT, EVENT, 0, 0])
        np.testing.assert_array_equal(d["u_qual"][0], [4, 4 | EVENT, 4 | EVENT, 4, 4])

    def test_one_variable_depth_range_and_ongoing(self):
        d = run("20210625 03:00:00;;w;2-3;obstacle; with a semicolon\n")
        np.testing.assert_array_equal(d["w_qual"][:, 4], [0, EVENT, EVENT, 0])
        self.assertFalse((d["u_qual"] & EVENT).any())

    def test_bad_line_is_skipped_and_others_still_apply(self):
        with self.assertLogs("adcp_pipeline.events", "WARNING"):
            d = run("25.06.2021;;All;All;wrong date format\n20210625 00:00:00;20210625 00:00:00;All;1;ok\n")
        self.assertEqual(int((d["w_qual"] == EVENT).sum()), 1)


if __name__ == "__main__":
    unittest.main()
