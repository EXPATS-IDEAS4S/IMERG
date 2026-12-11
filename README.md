# IMERG
Processing of precipitation data from IMERG

## Uncertainty: bucket variable inventory

Run `conda run -n model_eval python imerg_uncertainty/inspect_bucket_variables.py`
from this directory. The script uses the local `s3_credentials.py` configuration,
reads all matching 2025 daily files from the configured IMERG bucket, and groups
their variable metadata by schema. It does not modify bucket objects.

## Uncertainty: local 2025 analysis

Run `conda run -n model_eval python imerg_uncertainty/analyse_uncertainty.py`
from this directory. The script reads the `Grid` group of local half-hourly
`.nc4` files in `/expats-sfs/other_data/IMERG/errors/2025` and writes figures and
CSV reports to `imerg_uncertainty/plots/`. Optional `--input-dir` and
`--output-dir` arguments override those locations.

The analysis covers `randomError` (estimated RMS error, mm/h) and
`precipitationQualityIndex` (dimensionless). Plots show medians and
interquartile ranges (25th to 75th percentiles). Grid-cell maps calculate
percentiles from all valid times, using temporary float32 files; latitude,
monthly, hourly and rain-rate percentiles use a reproducible 0.5% sample.
Sample sizes appear in the CSV reports. The quality-index histogram and overall
reported percentiles also use that sample; the error histograms include all
observations and cover the complete range. Means, standard deviations, extrema
and observation counts in the CSVs use all valid grid cells. All statistics
weight grid-cell observations equally, without latitude-area weighting.
Monthly plots and tables show April to September; hourly values use the UTC
start of each half-hour interval.
Missing timestamps are reported only between the first and last observed 2025
timestamps; the report does not imply full-year coverage.

The script also reads `IMERG_daily_YYYY-MM-DD.nc` rain rates from the configured
S3 bucket using `s3_credentials.py`, matches the exact half-hour start time,
and matches each uncertainty grid point to the nearest rain-rate grid point.
The bucket data have already been nearest-neighbour regridded, so these pairings
are approximate. Points outside the bucket grid's coordinate bounds, negative
rain rates and missing values are excluded; the paired counts are reported in
`rain_rate_statistics.csv`. The rain-rate bins include zero separately and are
otherwise left-inclusive and right-exclusive, except the first positive bin.
Rain rate and error are products of the same retrieval, not independent
observations. Cartopy may download Natural Earth coastlines on its first run.

Relative random error is `100 * randomError / rain rate`, in percent, using
the same matched grid and time. Only finite pairs with positive rain rate are
included: zero-rain observations have undefined relative error. No minimum
positive rain-rate threshold is applied, so low rates can produce very large
relative errors. Relative-error distributions, temporal and spatial statistics,
and rain-rate bins therefore describe only the matched rainy observations.

To repeat the random-error and relative-error analysis using only matched
rain rates >= 0.1 mm/h, run
`conda run -n model_eval python imerg_uncertainty/analyse_uncertainty.py --rainy-errors`.
The threshold is inclusive; missing and out-of-bounds rain pixels are excluded.
Results are saved separately in `imerg_uncertainty/plots/rain_ge_0.1mmh/` by
default. Observation-count maps show the number of included half-hourly values
per cell. The same sampling, grid matching and interpretation caveats apply.

Run `conda run -n model_eval python imerg_uncertainty/analyse_uncertainty.py --quality-categories`
for quality-index categories: red (0 <= QI < 0.5, questionable), yellow
(0.5 <= QI < 0.75, intermediate) and green (0.75 <= QI <= 1, good to
excellent). The distributions and maps use every valid observation, both
without a rain filter and with matched rain >= 0.1 mm/h. The maps show the
most frequent category and the percentage in each category at every grid
cell; ties are grey and cells without observations are blank. Exact overall
and grid-cell counts are saved as CSVs alongside the plots in
`imerg_uncertainty/plots/quality_categories/`. The rain matching caveats above
apply to the filtered results.

## IMERG and Parsivel disdrometers

Run `conda run -n model_eval python imerg_uncertainty/compare_disdrometer.py`
to compare available 2025 IMERG bucket data with the station files under
`/expats-sfs/other_data/teamx/Disdrometers/Parsivel_netcdf`. Results, including
hourly pairs, station and grid locations, file-quality records, statistics and
plots, are written to `imerg_uncertainty/plots/disdrometer_comparison/`.
For a restricted test use `--start-date`, `--end-date` (exclusive) and/or
`--sites`, together with a separate `--output-dir`.
After an initial run, `--reuse-matches` regenerates reports using the saved
hourly matches and station locations without rereading the bucket or station
files. `--orography-file` overrides the default orography path.

Parsivel `rain_accum` is differenced at 15-second intervals; an hour is valid
only when all 240 consecutive intervals are present and none has a negative
counter step. The hour uses cumulative readings at both its starting and
ending boundaries, including across daily files. IMERG hourly accumulation is
0.5 times the sum of its two half-hourly rates. Both use UTC hour-start labels.
Some Parsivel files omit timezone metadata; UTC is assumed for those files,
consistent with the other files, and flagged in `disdrometer_files.csv`.

Stations use the median of their available per-file GPS coordinates; files
without GPS are reported, and a site spanning more than 1 km is rejected.
IMERG comparisons use the nearest grid point and the equal-weight mean of the
three closest points, using great-circle distance and requiring both half-hours
for every included pixel. The bucket has already been regridded to the MSG
grid, so neighbouring points are not necessarily independent original IMERG
pixels. Statistics include all paired hours and a separate subset with Parsivel
accumulation >= 0.1 mm; bias is IMERG minus Parsivel. Satellite pixels and
point measurements have different spatial footprints.
The wet-hour threshold uses a 1e-8 mm tolerance for floating-point roundoff.

Station altitudes are taken from the closest latitude/longitude point in
`/expats-sfs/other_data/orography/orography_from_geotiff.nc`, using the same
degree-distance method as the reference Parsivel script. These are gridded
terrain heights, not surveyed instrument elevations. The station table
records the selected grid coordinates and altitude. Bias plots order sites by
altitude and show the median and interquartile range. Altitude groups are
<500, 500-1000, 1000-1500, and >=1500 m (lower bound inclusive).

`grouped_comparison_statistics.csv` and the bias plots break results down by
altitude, UTC hour, and Parsivel accumulation: zero, (0, 0.1), [0.1, 1),
[1, 5), and >=5 mm/hour. Intensity bin membership is rounded to 8 decimal
places to avoid floating-point boundary errors. Diurnal plots include all
hours and a separate Parsivel >=0.1 mm subset. Separate diurnal precipitation
plots and `diurnal_precipitation_statistics.csv` show the median/IQR for each
source using hours valid for all three sources. These are pooled site-hours:
sites with more valid observations carry more weight. Group counts and
per-group Pearson correlation, squared Pearson correlation, median/IQR bias,
MAE and RMSE are in the CSV; correlation can be undefined for small or
constant-valued groups. Correlation is not itself a measure of agreement.

The logarithmic scatter uses logarithmic bin edges on both axes and excludes
pairs where either value is zero; counts of these zeros and included pairs
are shown on the plot. Its Pearson correlation uses the original (not logged)
values for the shown positive pairs, also reported in the `both_positive`
statistics scope. The linear
scatter includes zeros. In daily plots the three-pixel mean is dashed so the
nearest-pixel curve remains visible where they coincide; daily sums include
only common paired hours and may represent incomplete days.
Bias conditioned on the reference intensity can exhibit regression to the
mean and should not alone be interpreted as a causal intensity-dependent
satellite error.

`wet_detection_contingency.csv` and the wet-detection plots classify both
Parsivel and IMERG as wet when their hourly accumulation is >=0.1 mm, with
the same 1e-8 mm roundoff tolerance. Each method uses its own valid paired
hours. Results are given overall, by altitude group and by site. Hits are wet
in both products; misses are wet in Parsivel only; false alarms are wet in
IMERG only; correct negatives are dry in both. The contingency plot shows
counts and percentages within each Parsivel wet/dry row.

The CSV includes probability of detection = hits / (hits + misses), false
alarm ratio = false alarms / (hits + false alarms), false positive rate =
false alarms / (false alarms + correct negatives), critical success index
= hits / (hits + misses + false alarms), equitable threat score (with random
hits removed), accuracy, and frequency bias = predicted wet / observed wet.
Scores with a zero denominator are undefined and recorded as empty cells.
Overall and altitude statistics pool site-hours, so sites with more valid
observations have greater weight. Accuracy can be dominated by dry hours.
