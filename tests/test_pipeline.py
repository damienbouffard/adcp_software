"""Tests on synthetic data. Run: PYTHONPATH=src python -m unittest discover tests"""
import unittest

import numpy as np

from adcp_pipeline import quality
from adcp_pipeline.backscatter import absorption_fresh_water, sv_mullison
from adcp_pipeline.level2 import moving_average, time_average
from adcp_pipeline.read import deployment_slice


class Smoothing(unittest.TestCase):
    def test_spike_stays_centred(self):
        a = np.zeros((9, 21))
        a[4, 10] = 21.0
        out = moving_average(a, 3, 7, 3)
        rows, cols = np.where(out > 0)
        self.assertEqual((rows.mean(), cols.mean()), (4, 10))

    def test_masked_values_stay_masked(self):
        a = np.ones((5, 15))
        a[2, 7] = np.nan
        out = moving_average(a, 3, 7, 3)
        self.assertTrue(np.isnan(out[2, 7]))
        self.assertEqual(np.isfinite(out).sum(), a.size - 1)


class Deployment(unittest.TestCase):
    def test_deck_and_descent_removed(self):
        depth = [0.5, 0.5, 146.0, 193.5, 197.7, 197.5, 197.4, 47.0, 0.5]
        self.assertEqual(deployment_slice(depth, 2.0), slice(4, 7))


class Interface(unittest.TestCase):
    meta = {"beam_angle": 20.0, "transducer_depth": 197.0, "cell_size": 8.0, "orientation": "up"}

    def test_surface_zone(self):
        depth = np.array([28.8, 20.8, 12.8, 4.8])
        mask = quality.interface_mask(depth, self.meta, {})
        self.assertEqual(mask.tolist(), [False, False, True, True])

    def test_no_bin_in_zone(self):
        mask = quality.interface_mask(np.array([100.0, 90.0]), self.meta, {})
        self.assertFalse(mask.any())


class Backscatter(unittest.TestCase):
    def test_equation_3(self):
        sv = sv_mullison(np.full((1, 1, 1), 100.0), np.array([5.0]), np.array([20.0]), 8.0, 20.0, 8.49,
                         C_db=-161.01, Pdbw_db=15.1, alpha_db_per_m=0.006, rayleigh_distance_m=1.68,
                         kc_db_per_count=0.45, noise_floor_counts=70.0)
        r = 22.0 / np.cos(np.radians(20.0))
        expected = (-161.01 + 10 * np.log10(278.16 * r ** 2) - 10 * np.log10(8.49) - 15.1
                    + 0.012 * r + 10 * np.log10(10 ** 1.35 - 1))
        self.assertAlmostEqual(float(sv[0, 0, 0]), expected)


class TimeAverage(unittest.TestCase):
    def test_periods_gaps_and_angles(self):
        data = {"time": np.array([0.0, 1, 2, 10, 11, 12]), "depth": np.array([1.0]),
                "u": np.array([[1.0, 2, 3, 4, np.nan, np.nan]]),
                "heading": np.array([350.0, 10, 0, 90, 90, 90])}
        out = time_average(data, 10, 0.5)
        np.testing.assert_allclose(out["time"], [1, 11])
        np.testing.assert_allclose(out["u"], [[2.0, np.nan]])
        self.assertAlmostEqual(min(out["heading"][0], 360 - out["heading"][0]), 0)
        self.assertAlmostEqual(out["heading"][1], 90)


class IncompleteBurst(unittest.TestCase):
    def test_short_burst_is_empty_but_keeps_its_time(self):
        data = {"time": np.array([0.0, 1, 2, 3, 900]), "u": np.ones((1, 5))}
        out = time_average(data, 900, 0.5, samples_per_period=4)
        np.testing.assert_allclose(out["u"], [[1.0, np.nan]])
        np.testing.assert_allclose(out["time"], [1.5, 900])


class Absorption(unittest.TestCase):
    def test_close_to_mullison_river_values_at_15_degrees(self):
        for frequency, table in [(150, 0.006), (300, 0.025), (600, 0.098), (1200, 0.392)]:
            value = float(absorption_fresh_water(frequency, 15.0, 0.0))
            self.assertAlmostEqual(value / table, 1.0, delta=0.08)


if __name__ == "__main__":
    unittest.main()
