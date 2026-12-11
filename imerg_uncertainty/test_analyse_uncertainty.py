import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import xarray as xr

import analyse_uncertainty as analysis


class RainThresholdTests(unittest.TestCase):
    def test_threshold_is_inclusive_and_excludes_missing_pairs(self):
        class RainReader:
            def frame(self, timestamp, lat, lon):
                return np.array([[np.nan, 0, 0.099], [0.1, 0.2, 3.0]])

        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            input_dir = root / "input"
            input_dir.mkdir()
            error = np.array([[1, 2, 3], [4, 5, np.nan]], dtype=np.float32)
            dataset = xr.Dataset(
                {
                    "randomError": (("time", "lat", "lon"), error[None]),
                    "precipitationQualityIndex": (
                        ("time", "lat", "lon"), np.full((1, 2, 3), 0.5)
                    ),
                },
                coords={"time": [np.datetime64("2025-04-01")],
                        "lat": [42.0, 42.1], "lon": [5.0, 5.1, 5.2]},
            )
            dataset.to_netcdf(input_dir / "input.nc4", group="Grid", engine="netcdf4")
            with patch.object(analysis, "SAMPLE_FRACTION", 1.0):
                filtered, _, _, _ = analysis.analyse(
                    input_dir, RainReader(), root, rainy_errors=True
                )
                self.assertEqual(set(filtered), {"randomError", "relativeRandomError"})
                self.assertEqual(filtered["randomError"].count, 2)
                self.assertEqual(filtered["randomError"].rain_count.tolist(),
                                 [0, 0, 2, 0, 0, 0, 0, 0])
                np.testing.assert_array_equal(
                    filtered["randomError"].spatial_count,
                    [[0, 0, 0], [1, 1, 0]],
                )
                np.testing.assert_allclose(
                    np.sort(filtered["relativeRandomError"].samples[0]), [2500, 4000]
                )

                unfiltered, _, _, _ = analysis.analyse(input_dir, RainReader(), root)
                self.assertEqual(unfiltered["randomError"].count, 5)
                self.assertEqual(unfiltered["precipitationQualityIndex"].count, 6)
                self.assertEqual(unfiltered["relativeRandomError"].count, 3)


class QualityCategoryTests(unittest.TestCase):
    def test_boundaries_and_rain_selection(self):
        result = analysis.QualityCategories((2, 4))
        quality = np.array([[0, 0.499, 0.5, 0.749], [0.75, 1, np.nan, 0.3]])
        rain = np.array([[0.1, 0.099, 0.1, np.nan], [0.1, 1, 1, 0]])
        result.add(quality, rain)
        np.testing.assert_array_equal(result.counts["all"].sum(axis=(1, 2)), [3, 2, 2])
        np.testing.assert_array_equal(
            result.counts["rain_ge_0.1mmh"].sum(axis=(1, 2)), [1, 1, 2]
        )

    def test_invalid_quality_values_are_rejected(self):
        for value in (-0.01, 1.01):
            with self.subTest(value=value):
                result = analysis.QualityCategories((1, 1))
                with self.assertRaisesRegex(ValueError, "outside"):
                    result.add(np.array([[value]]), np.array([[0.2]]))


if __name__ == "__main__":
    unittest.main()
