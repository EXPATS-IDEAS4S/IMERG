import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
import xarray as xr

import compare_disdrometer as comparison


class HourlyComparisonTests(unittest.TestCase):
    def setUp(self):
        self.times = pd.date_range("2025-06-14 23:00", periods=241, freq="15s")
        self.accum = np.arange(241) * 0.01

    def test_complete_hour_crosses_midnight(self):
        result = comparison.hourly_disdrometer(self.times, self.accum).iloc[0]
        self.assertEqual(result.hour_start_utc, pd.Timestamp("2025-06-14 23:00"))
        self.assertEqual(result.parsivel_status, "ok")
        self.assertEqual(result.valid_intervals, 240)
        self.assertAlmostEqual(result.parsivel_mm, 2.4)

    def test_missing_value_and_last_boundary_are_incomplete(self):
        values = self.accum.copy()
        values[120] = np.nan
        result = comparison.hourly_disdrometer(self.times, values).iloc[0]
        self.assertEqual(result.parsivel_status, "incomplete")
        self.assertTrue(np.isnan(result.parsivel_mm))
        self.assertEqual(result.valid_intervals, 238)
        incomplete = comparison.hourly_disdrometer(self.times[:-1], self.accum[:-1]).iloc[0]
        self.assertEqual(incomplete.valid_intervals, 239)
        self.assertEqual(incomplete.parsivel_status, "incomplete")

    def test_counter_reset_is_excluded(self):
        values = self.accum.copy()
        values[120:] -= 1.2
        result = comparison.hourly_disdrometer(self.times, values).iloc[0]
        self.assertEqual(result.parsivel_status, "counter_reset")
        self.assertTrue(np.isnan(result.parsivel_mm))

    def test_nearest_grid_uses_distance_and_rejects_outside_sites(self):
        lat = np.array([46.0, 46.04])
        lon = np.array([11.0, 11.04])
        iy, ix, distances = comparison.nearest_grid_points(46.001, 11.001, lat, lon)
        self.assertEqual((iy[0], ix[0]), (0, 0))
        self.assertEqual(len(set(zip(iy, ix))), 3)
        self.assertTrue(np.all(np.diff(distances) >= 0))
        with self.assertRaisesRegex(ValueError, "outside"):
            comparison.nearest_grid_points(45.0, 11.0, lat, lon)

    def test_imerg_needs_both_exact_half_hours_per_pixel(self):
        start = pd.Timestamp("2025-06-14 10:00")
        field = xr.DataArray(
            np.array([[[2.0, 4.0, np.nan]], [[4.0, 6.0, 8.0]]]),
            dims=("time", "lat", "lon"),
            coords={"time": [start, start + pd.Timedelta(minutes=30)],
                    "lat": [46.0], "lon": [11.0, 11.04, 11.08]},
        )
        totals, status = comparison.imerg_hour(field, start, np.array([0, 0, 0]),
                                                np.array([0, 1, 2]))
        np.testing.assert_allclose(totals, [3, 5, np.nan], equal_nan=True)
        self.assertEqual(status, "missing_or_negative_pixel")
        totals, status = comparison.imerg_hour(field, start + pd.Timedelta(hours=1),
                                                np.array([0]), np.array([0]))
        self.assertTrue(np.isnan(totals[0]))
        self.assertEqual(status, "missing_half_hour")

    def test_wet_threshold_includes_floating_point_roundoff(self):
        data = pd.DataFrame({
            "site": ["A", "A"],
            "parsivel_mm": [0.1 - 1e-14, 0.09],
            "imerg_nearest_mm": [0.2, 0.2],
            "imerg_mean3_mm": [0.2, 0.2],
        })
        report = comparison.calculate_metrics(data)
        row = report[(report.site == "A") & (report.method == "nearest")
                     & (report.scope == "parsivel_ge_0.1mm")].iloc[0]
        self.assertEqual(row.paired_hours, 1)

    def test_wet_detection_counts_scores_and_altitude(self):
        data = pd.DataFrame({
            "site": ["A"] * 6 + ["B"],
            "altitude_range": ["<500"] * 6 + ["500-1000"],
            "parsivel_mm": [0.1 - 1e-14, 0.2, 0.0, 0.0, 0.2, np.nan, 0.0],
            "imerg_nearest_mm": [0.1, 0.0, 0.2, 0.0, np.nan, 0.2, 0.0],
            "imerg_mean3_mm": [0.1, 0.2, 0.2, 0.0, 0.2, 0.2, 0.0],
        })
        result = comparison.calculate_wet_contingency(data)
        row = result[(result.group_type == "altitude") & (result.group == "<500")
                     & (result.method == "nearest")].iloc[0]
        self.assertEqual((row.hits, row.misses, row.false_alarms, row.correct_negatives), (1, 1, 1, 1))
        self.assertEqual(row.paired_hours, 4)
        self.assertEqual(row.probability_of_detection, 0.5)
        self.assertEqual(row.false_alarm_ratio, 0.5)
        self.assertEqual(row.false_positive_rate, 0.5)
        self.assertAlmostEqual(row.critical_success_index, 1 / 3)
        self.assertEqual(row.equitable_threat_score, 0)
        other = result[(result.group_type == "altitude") & (result.group == "<500")
                       & (result.method == "mean3")].iloc[0]
        self.assertEqual(other.paired_hours, 5)
        self.assertEqual(other.hits, 3)
        dry = result[(result.group_type == "site") & (result.group == "B")
                     & (result.method == "nearest")].iloc[0]
        self.assertTrue(np.isnan(dry.probability_of_detection))
        self.assertTrue(np.isnan(dry.false_alarm_ratio))
        self.assertTrue(np.isnan(dry.equitable_threat_score))
        self.assertEqual(dry.accuracy, 1)

    def test_site_altitude_uses_closest_orography_grid_point(self):
        dataset = xr.Dataset(
            {"orography": (("y", "x"), [[100., 200.], [300., 400.]])},
            coords={"lat": (("y", "x"), [[46., 46.], [47., 47.]]),
                    "lon": (("y", "x"), [[11., 12.], [11., 12.]])},
        )
        sites = pd.DataFrame({"site": ["A"], "latitude": [46.9], "longitude": [11.1]})
        with TemporaryDirectory() as directory:
            path = Path(directory) / "oro.nc"
            dataset.to_netcdf(path)
            result = comparison.add_site_elevations(sites, path).iloc[0]
            self.assertEqual(result.altitude_m, 300)
            self.assertEqual(result.orography_latitude, 47)
            sites.loc[0, "latitude"] = 48
            with self.assertRaisesRegex(ValueError, "outside"):
                comparison.add_site_elevations(sites, path)

    def test_altitude_intensity_boundaries_and_grouped_diurnal_metrics(self):
        sites = pd.DataFrame({"site": ["A", "B", "C", "D"],
                              "altitude_m": [499., 500., 1000., 1500.]})
        hourly = pd.DataFrame({
            "site": list("ABCD"), "hour_start_utc": pd.to_datetime(["2025-01-01 03:00"] * 4),
            "parsivel_mm": [0., 0.1 - 1e-14, 1., 5.],
            "imerg_nearest_mm": [0., 0.2, 2., 10.],
            "imerg_mean3_mm": [0., 0.2, 2., 10.],
        })
        analysis = comparison.add_analysis_groups(hourly, sites)
        self.assertEqual(analysis.altitude_range.tolist(), comparison.ALTITUDE_LABELS)
        self.assertEqual(analysis.intensity_range.tolist(), ["0", "[0.1, 1)", "[1, 5)", ">=5"])
        grouped = comparison.calculate_grouped_metrics(analysis)
        row = grouped[(grouped.method == "nearest") & (grouped.altitude_range_m == "500-1000")
                      & (grouped.dimension == "hour_utc") & (grouped.group == "3")
                      & (grouped.scope == "parsivel_ge_0.1mm")].iloc[0]
        self.assertEqual(row.paired_hours, 1)
        self.assertAlmostEqual(row.median_bias_mm, 0.1)
        overall = comparison.calculate_metrics(hourly)
        row = overall[(overall.site == "ALL") & (overall.method == "nearest")
                      & (overall.scope == "both_positive")].iloc[0]
        self.assertEqual(row.paired_hours, 3)
        self.assertAlmostEqual(row.pearson_r, 1)
        self.assertAlmostEqual(row.pearson_r_squared, 1)
        analysis.loc[1, "imerg_mean3_mm"] = np.nan
        diurnal = comparison.calculate_diurnal_precipitation(analysis)
        subset = diurnal[(diurnal.altitude_range_m == "ALL") & (diurnal.scope == "all")]
        self.assertEqual(subset.paired_hours.tolist(), [3, 3, 3])
        self.assertEqual(subset[subset.source == "Parsivel"].median_mm.iloc[0], 1)


if __name__ == "__main__":
    unittest.main()
