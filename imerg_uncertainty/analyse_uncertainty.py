#!/usr/bin/env python3
"""Analyse 2025 IMERG uncertainty and quality fields from local NetCDF files.

Run: conda run -n model_eval python imerg_uncertainty/analyse_uncertainty.py
The figures and CSV summaries are written to imerg_uncertainty/plots/.
"""

import argparse
import calendar
import io
import sys
import tempfile
from pathlib import Path

import boto3
import cartopy.crs as ccrs
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
import xarray as xr


INPUT_DIR = Path("/expats-sfs/other_data/IMERG/errors/2025")
OUTPUT_DIR = Path(__file__).resolve().parent / "plots"
YEAR = 2025
SAMPLE_FRACTION = 0.005
RAINY_ERROR_THRESHOLD = 0.1
ERROR_HISTOGRAM_WIDTH = 0.5
RELATIVE_LOG_BIN_WIDTH = 0.05
RAIN_EDGES = [0.1, 0.5, 1, 2, 5, 10]
RAIN_LABELS = ["0", "(0, 0.1)", "[0.1, 0.5)", "[0.5, 1)",
               "[1, 2)", "[2, 5)", "[5, 10)", ">=10"]
QUALITY_LABELS = ["Red [0, 0.5)", "Yellow [0.5, 0.75)", "Green [0.75, 1]"]
QUALITY_COLORS = ["#d73027", "#ffdb33", "#1a9850"]
VARIABLES = {
    "randomError": ("Estimated random error", "mm/h"),
    "precipitationQualityIndex": ("Precipitation quality index", "dimensionless"),
    "relativeRandomError": ("Relative random error (rain > 0)", "%"),
}


class Statistics:
    def __init__(self, shape, histogram_type=None, storage_path=None, max_frames=None):
        self.count = 0
        self.total = 0.0
        self.sum_squares = 0.0
        self.minimum = np.inf
        self.maximum = -np.inf
        self.spatial_sum = np.zeros(shape, dtype=np.float64)
        self.spatial_squares = np.zeros(shape, dtype=np.float64)
        self.spatial_count = np.zeros(shape, dtype=np.int64)
        self.month_sum = np.zeros(12)
        self.month_squares = np.zeros(12)
        self.month_count = np.zeros(12, dtype=np.int64)
        self.hour_sum = np.zeros(24)
        self.hour_squares = np.zeros(24)
        self.hour_count = np.zeros(24, dtype=np.int64)
        self.rain_sum = np.zeros(len(RAIN_LABELS))
        self.rain_squares = np.zeros(len(RAIN_LABELS))
        self.rain_count = np.zeros(len(RAIN_LABELS), dtype=np.int64)
        self.histogram_type = histogram_type
        self.histogram_start = 0
        self.histogram = np.zeros(0, dtype=np.int64)
        self.histogram_zero = 0
        self.samples = []
        self.sample_months = []
        self.sample_hours = []
        self.sample_latitudes = []
        self.sample_rain_bins = []
        self.frames = 0
        self.grid_values = (
            np.memmap(storage_path, mode="w+", dtype="float32", shape=(max_frames, *shape))
            if storage_path is not None else None
        )

    def add(self, values, timestamp, rain, rng):
        if self.grid_values is not None:
            self.grid_values[self.frames] = values
            self.frames += 1
        valid = np.isfinite(values)
        data = values[valid].astype(np.float64)
        if not data.size:
            return
        self.count += data.size
        self.total += data.sum()
        squares = np.dot(data, data)
        self.sum_squares += squares
        self.minimum = min(self.minimum, data.min())
        self.maximum = max(self.maximum, data.max())
        self.spatial_sum += np.where(valid, values, 0)
        self.spatial_squares += np.where(valid, values ** 2, 0)
        self.spatial_count += valid
        self.month_sum[timestamp.month - 1] += data.sum()
        self.month_squares[timestamp.month - 1] += squares
        self.month_count[timestamp.month - 1] += data.size
        self.hour_sum[timestamp.hour] += data.sum()
        self.hour_squares[timestamp.hour] += squares
        self.hour_count[timestamp.hour] += data.size
        paired = valid & np.isfinite(rain) & (rain >= 0)
        rain_values = rain[paired]
        paired_values = values[paired]
        bins = np.where(
            rain_values == 0, 0, np.searchsorted(RAIN_EDGES, rain_values, side="right") + 1
        )
        self.rain_count += np.bincount(bins, minlength=len(RAIN_LABELS))
        self.rain_sum += np.bincount(bins, weights=paired_values, minlength=len(RAIN_LABELS))
        self.rain_squares += np.bincount(
            bins, weights=paired_values ** 2, minlength=len(RAIN_LABELS)
        )
        sampled = rng.random(data.size) < SAMPLE_FRACTION
        if sampled.any():
            self.samples.append(data[sampled])
            self.sample_months.append(np.full(sampled.sum(), timestamp.month, dtype=np.int8))
            self.sample_hours.append(np.full(sampled.sum(), timestamp.hour, dtype=np.int8))
            self.sample_latitudes.append(np.nonzero(valid)[0][sampled].astype(np.int16))
            sample_rain = rain[valid][sampled]
            sample_bins = np.where(
                sample_rain == 0, 0, np.searchsorted(RAIN_EDGES, sample_rain, side="right") + 1
            )
            sample_bins[~np.isfinite(sample_rain) | (sample_rain < 0)] = -1
            self.sample_rain_bins.append(sample_bins.astype(np.int8))
        if self.histogram_type:
            if self.histogram_type == "log":
                if np.any(data < 0):
                    raise ValueError("Relative random errors must be non-negative")
                self.histogram_zero += np.count_nonzero(data == 0)
                histogram_data = data[data > 0]
                indices = np.floor(np.log10(histogram_data) / RELATIVE_LOG_BIN_WIDTH).astype(
                    np.int64
                )
            else:
                indices = np.floor(data / ERROR_HISTOGRAM_WIDTH).astype(np.int64)
            if indices.size == 0:
                return
            lower, upper = int(indices.min()), int(indices.max()) + 1
            if not self.histogram.size:
                self.histogram_start = lower
                self.histogram = np.zeros(upper - lower, dtype=np.int64)
            else:
                pad_left = max(0, self.histogram_start - lower)
                pad_right = max(0, upper - (self.histogram_start + self.histogram.size))
                if pad_left or pad_right:
                    self.histogram = np.pad(self.histogram, (pad_left, pad_right))
                    self.histogram_start -= pad_left
            self.histogram += np.bincount(
                indices - self.histogram_start, minlength=self.histogram.size
            )


class QualityCategories:
    def __init__(self, shape):
        self.counts = {
            "all": np.zeros((3, *shape), dtype=np.int64),
            "rain_ge_0.1mmh": np.zeros((3, *shape), dtype=np.int64),
        }

    def add(self, quality, rain):
        valid = np.isfinite(quality)
        if np.any(valid & ((quality < 0) | (quality > 1))):
            raise ValueError("Quality index contains values outside [0, 1]")
        categories = np.searchsorted([0.5, 0.75], quality, side="right")
        for scope, mask in (
            ("all", valid),
            ("rain_ge_0.1mmh", valid & np.isfinite(rain) & (rain >= RAINY_ERROR_THRESHOLD)),
        ):
            for category in range(3):
                self.counts[scope][category] += mask & (categories == category)


def mean(sum_values, counts):
    return np.divide(
        sum_values, counts, out=np.full(np.shape(sum_values), np.nan, dtype=float),
        where=counts > 0,
    )


def std(sum_values, sum_squares, counts):
    return np.sqrt(np.maximum(0, mean(sum_squares, counts) - mean(sum_values, counts) ** 2))


def grouped_quantiles(result, groups, count):
    sample = np.concatenate(result.samples)
    sample_groups = np.concatenate(groups)
    quantiles = np.full((3, count), np.nan)
    sample_counts = np.zeros(count, dtype=int)
    for group in range(count):
        values = sample[sample_groups == group]
        sample_counts[group] = values.size
        if values.size:
            quantiles[:, group] = np.quantile(values, [0.25, 0.5, 0.75])
    return quantiles, sample_counts


def grid_quantiles(result):
    """Calculate per-cell temporal percentiles from all valid observations."""
    data = result.grid_values[:result.frames].reshape(result.frames, -1)
    counts = result.spatial_count.ravel()
    quantiles = np.full((3, counts.size), np.nan)
    for start in range(0, counts.size, 128):
        end = min(start + 128, counts.size)
        valid = counts[start:end] > 0
        if valid.any():
            indices = np.flatnonzero(valid) + start
            quantiles[:, indices] = np.nanpercentile(data[:, indices], [25, 50, 75], axis=0)
    return quantiles.reshape((3, *result.spatial_count.shape))


class RainReader:
    """Load each daily bucket file once and match its grid and timestamps."""

    def __init__(self):
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
        from s3_credentials import (
            S3_ACCESS_KEY, S3_BUCKET_NAME, S3_ENDPOINT_URL, S3_SECRET_ACCESS_KEY,
        )

        self.bucket = S3_BUCKET_NAME
        self.s3 = boto3.client(
            "s3", endpoint_url=S3_ENDPOINT_URL, aws_access_key_id=S3_ACCESS_KEY,
            aws_secret_access_key=S3_SECRET_ACCESS_KEY,
        )
        self.day = None

    def frame(self, timestamp, lat, lon):
        day = timestamp.strftime("%Y-%m-%d")
        if self.day != day:
            key = f"IMERG_daily_{day}.nc"
            response = self.s3.get_object(Bucket=self.bucket, Key=key)
            with response["Body"] as body:
                raw = body.read()
            with xr.open_dataset(io.BytesIO(raw), engine="h5netcdf") as dataset:
                self.rain = dataset["precipitation"].transpose("time", "lat", "lon").load()
            if not self.rain.indexes["time"].is_unique:
                raise ValueError(f"Duplicate timestamps in s3://{self.bucket}/{key}")
            self.day = day

        field = self.rain.sel(time=timestamp)
        source_lat = np.asarray(field.lat.values)
        source_lon = np.asarray(field.lon.values)
        if np.any(np.diff(source_lat) <= 0) or np.any(np.diff(source_lon) <= 0):
            raise ValueError(f"Rain grid coordinates must be strictly increasing on {day}")

        def nearest(source, target):
            upper = np.clip(np.searchsorted(source, target), 1, len(source) - 1)
            lower = upper - 1
            return np.where(target - source[lower] <= source[upper] - target, lower, upper)

        lat_index = nearest(source_lat, lat)
        lon_index = nearest(source_lon, lon)
        values = np.asarray(field.values[np.ix_(lat_index, lon_index)], dtype=float)
        inside_lat = (lat >= source_lat[0]) & (lat <= source_lat[-1])
        inside_lon = (lon >= source_lon[0]) & (lon <= source_lon[-1])
        values[~(inside_lat[:, None] & inside_lon[None, :])] = np.nan
        return values


def analyse(input_dir, rain_reader, storage_dir, rainy_errors=False, quality_categories=False):
    files = sorted(input_dir.glob("*.nc4"))
    if not files:
        raise FileNotFoundError(f"No .nc4 files found in {input_dir}")

    rng = np.random.default_rng(2025)
    stats = None
    timestamps = set()
    lat = lon = None
    for index, path in enumerate(files, 1):
        with xr.open_dataset(path, group="Grid", engine="netcdf4") as dataset:
            if dataset.sizes.get("time") != 1:
                raise ValueError(f"Expected one time step in {path.name}")
            time = dataset.time.values[0]
            timestamp = pd.Timestamp(
                year=time.year, month=time.month, day=time.day,
                hour=time.hour, minute=time.minute, second=time.second,
            ) if hasattr(time, "year") else pd.Timestamp(time)
            if timestamp.year != YEAR:
                continue
            if timestamp in timestamps:
                raise ValueError(f"Duplicate timestamp {timestamp} in {path.name}")
            if timestamp.minute not in (0, 30) or timestamp.second:
                raise ValueError(f"Unexpected half-hour timestamp {timestamp} in {path.name}")
            timestamps.add(timestamp)

            current_lat = dataset.lat.values
            current_lon = dataset.lon.values
            if stats is None:
                lat, lon = current_lat.copy(), current_lon.copy()
                if quality_categories:
                    stats = QualityCategories((len(lat), len(lon)))
                else:
                    stats = {
                        name: Statistics(
                            (len(lat), len(lon)),
                            "linear" if name == "randomError" else
                            "log" if name == "relativeRandomError" else None,
                            storage_path=storage_dir / f"{name}.dat",
                            max_frames=len(files),
                        )
                        for name in VARIABLES
                        if not rainy_errors or name != "precipitationQualityIndex"
                    }
                for name in ("randomError", "precipitationQualityIndex"):
                    print(f"{name}: {' '.join(dataset[name].attrs.get('LongName', '').split())}")
            elif not (np.array_equal(lat, current_lat) and np.array_equal(lon, current_lon)):
                raise ValueError(f"Grid differs in {path.name}")
            rain = rain_reader.frame(timestamp, lat, lon)
            fields = {}
            field_names = ("precipitationQualityIndex",) if quality_categories else (
                "randomError", "precipitationQualityIndex"
            )
            for name in field_names:
                da = dataset[name].isel(time=0).transpose("lat", "lon")
                values = np.asarray(da.values, dtype=np.float64)
                missing = da.attrs.get("CodeMissingValue")
                if missing is not None:
                    values[values == np.float32(float(missing))] = np.nan
                fields[name] = values
            if quality_categories:
                stats.add(fields["precipitationQualityIndex"], rain)
            else:
                fields["relativeRandomError"] = np.divide(
                    100 * fields["randomError"], rain,
                    out=np.full(rain.shape, np.nan),
                    where=np.isfinite(rain) & (rain > 0),
                )
                if rainy_errors:
                    eligible = np.isfinite(rain) & (rain >= RAINY_ERROR_THRESHOLD)
                    for name in stats:
                        fields[name] = np.where(eligible, fields[name], np.nan)
                for name in stats:
                    stats[name].add(fields[name], timestamp, rain, rng)

        if index % 500 == 0 or index == len(files):
            print(f"Inspected {index}/{len(files)} files", flush=True)

    if not timestamps:
        raise ValueError(f"No {YEAR} observations found in {input_dir}")
    if quality_categories:
        for scope, counts in stats.counts.items():
            if not counts.sum():
                raise ValueError(f"No valid quality-index observations for {scope}")
        return stats, lat, lon, sorted(timestamps)
    for name, result in stats.items():
        if not result.count or not result.samples:
            raise ValueError(f"No valid data or distribution sample for {name}")
        if not result.rain_count.sum():
            raise ValueError(f"No valid rain-rate pairs for {name}")
    return stats, lat, lon, sorted(timestamps)


def plot_title(name, rainy_errors):
    title = VARIABLES[name][0]
    return f"{title} (rain >= {RAINY_ERROR_THRESHOLD} mm/h)" if rainy_errors else title


def plot_distribution(name, result, output_dir, rainy_errors=False):
    title, unit = VARIABLES[name]
    title = plot_title(name, rainy_errors)
    sample = np.concatenate(result.samples)
    fig, ax = plt.subplots(figsize=(8, 4.5))
    if name == "randomError":
        edges = (result.histogram_start + np.arange(result.histogram.size)) * ERROR_HISTOGRAM_WIDTH
        ax.bar(edges, result.histogram, width=ERROR_HISTOGRAM_WIDTH,
               align="edge", color="#2878b5")
        ax.set_yscale("log")
        ylabel = "Grid-cell observations"
    elif name == "relativeRandomError":
        if result.histogram.size:
            edges = 10.0 ** (
                (result.histogram_start + np.arange(result.histogram.size + 1))
                * RELATIVE_LOG_BIN_WIDTH
            )
            ax.stairs(result.histogram, edges, fill=True, color="#2878b5")
            ax.set_xscale("log")
        else:
            ax.bar([0], [result.histogram_zero], color="#2878b5")
        ax.set_yscale("log")
        if result.histogram_zero and result.histogram.size:
            ax.text(0.98, 0.95, f"Zero values: {result.histogram_zero:,}",
                    transform=ax.transAxes, ha="right", va="top")
        ylabel = "Grid-cell observations"
    else:
        ax.hist(sample, bins=80, color="#2878b5")
        ylabel = "Sampled grid-cell observations"
    ax.set(title=f"{title}: distribution", xlabel=f"{title} ({unit})",
           ylabel=ylabel)
    ax.grid(axis="y", alpha=0.25)
    fig.tight_layout()
    fig.savefig(output_dir / f"{name}_distribution.png", dpi=180)
    plt.close(fig)


def plot_temporal(name, result, output_dir, rainy_errors=False):
    title, unit = VARIABLES[name]
    title = plot_title(name, rainy_errors)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    months = np.arange(4, 10)
    month_quantiles, _ = grouped_quantiles(result, result.sample_months, 13)
    axes[0].plot(months, month_quantiles[1, 4:10], marker="o", color="#2878b5")
    axes[0].fill_between(months, month_quantiles[0, 4:10], month_quantiles[2, 4:10],
                         color="#2878b5", alpha=0.2)
    axes[0].set_xticks(months, [calendar.month_abbr[month] for month in months])
    axes[0].set_xlabel("Month")
    hour_quantiles, _ = grouped_quantiles(result, result.sample_hours, 24)
    axes[1].plot(np.arange(24), hour_quantiles[1], marker="o", markersize=3, color="#2878b5")
    axes[1].fill_between(np.arange(24), hour_quantiles[0], hour_quantiles[2],
                         color="#2878b5", alpha=0.2)
    axes[1].set_xticks(range(0, 24, 3))
    axes[1].set_xlabel("Hour of interval start (UTC)")
    for ax in axes:
        ax.set_ylabel(f"Median ({unit})")
        ax.grid(alpha=0.25)
    fig.suptitle(f"{title}: sampled median and interquartile range")
    fig.tight_layout()
    fig.savefig(output_dir / f"{name}_temporal.png", dpi=180)
    plt.close(fig)


def plot_spatial(name, result, lat, lon, output_dir, rainy_errors=False):
    title, unit = VARIABLES[name]
    title = plot_title(name, rainy_errors)
    spatial_quantiles = grid_quantiles(result)
    lat_quantiles, _ = grouped_quantiles(result, result.sample_latitudes, len(lat))
    fig = plt.figure(figsize=(15, 5))
    grid = fig.add_gridspec(1, 3, width_ratios=(3, 3, 1.5), wspace=0.35)
    for column, field, label in (
        (0, spatial_quantiles[1], "Median"),
        (1, spatial_quantiles[2] - spatial_quantiles[0], "Interquartile range"),
    ):
        ax = fig.add_subplot(grid[column], projection=ccrs.PlateCarree())
        mesh = ax.pcolormesh(lon, lat, field, transform=ccrs.PlateCarree(),
                             shading="auto", cmap="viridis")
        ax.coastlines(resolution="110m", linewidth=0.7)
        ax.gridlines(draw_labels={"bottom": "x", "left": "y"},
                     xlocs=mticker.MaxNLocator(4), ylocs=mticker.MaxNLocator(4),
                     linewidth=0.4, alpha=0.5)
        ax.set_title(f"{label} by grid cell")
        fig.colorbar(mesh, ax=ax, label=unit, shrink=0.75, pad=0.04)
    ax_lat = fig.add_subplot(grid[2])
    ax_lat.plot(lat_quantiles[1], lat, color="#2878b5")
    ax_lat.fill_betweenx(lat, lat_quantiles[0], lat_quantiles[2],
                         color="#2878b5", alpha=0.2)
    ax_lat.set(xlabel=f"Median ({unit})", ylabel="Latitude (degrees north)",
               title="Latitude: sampled median and IQR")
    ax_lat.grid(alpha=0.25)
    fig.suptitle(f"{title}: spatial median and interquartile range")
    fig.savefig(output_dir / f"{name}_spatial.png", dpi=180, bbox_inches="tight")
    plt.close(fig)


def plot_spatial_count(name, result, lat, lon, output_dir):
    fig, ax = plt.subplots(figsize=(7, 5), subplot_kw={"projection": ccrs.PlateCarree()})
    counts = np.ma.masked_where(result.spatial_count == 0, result.spatial_count)
    mesh = ax.pcolormesh(lon, lat, counts, transform=ccrs.PlateCarree(),
                         shading="auto", cmap="viridis")
    ax.coastlines(resolution="110m", linewidth=0.7)
    ax.gridlines(draw_labels={"bottom": "x", "left": "y"},
                 xlocs=mticker.MaxNLocator(4), ylocs=mticker.MaxNLocator(4),
                 linewidth=0.4, alpha=0.5)
    ax.set_title(f"{plot_title(name, True)}: observations per grid cell")
    fig.colorbar(mesh, ax=ax, label="Half-hour observations", shrink=0.8)
    fig.savefig(output_dir / f"{name}_observation_count.png", dpi=180, bbox_inches="tight")
    plt.close(fig)


def plot_rain_relationship(name, result, output_dir, rainy_errors=False):
    title, unit = VARIABLES[name]
    title = plot_title(name, rainy_errors)
    quantiles, _ = grouped_quantiles(result, result.sample_rain_bins, len(RAIN_LABELS))
    fig, ax = plt.subplots(figsize=(10, 5))
    ax.errorbar(np.arange(len(RAIN_LABELS)), quantiles[1],
                yerr=np.maximum(0, np.array([quantiles[1] - quantiles[0],
                                              quantiles[2] - quantiles[1]])),
                marker="o", capsize=4, color="#2878b5")
    ax.set_xticks(np.arange(len(RAIN_LABELS)), RAIN_LABELS, rotation=25, ha="right")
    ax.set(xlabel="IMERG rain-rate bin (mm/h)", ylabel=f"{title} ({unit})",
           title=f"{title} by rain rate: sampled median and interquartile range")
    ax.grid(axis="y", alpha=0.25)
    fig.tight_layout()
    fig.savefig(output_dir / f"{name}_by_rain_rate.png", dpi=180)
    plt.close(fig)


def save_reports(stats, timestamps, output_dir):
    expected = pd.date_range(timestamps[0], timestamps[-1], freq="30min")
    missing = expected.difference(pd.DatetimeIndex(timestamps))
    pd.DataFrame({"missing_time_utc": missing}).to_csv(
        output_dir / "missing_timesteps.csv", index=False
    )
    summaries = []
    temporal = []
    rain_report = []
    for name, result in stats.items():
        sample = np.concatenate(result.samples)
        quantiles = np.quantile(sample, [0.05, 0.25, 0.5, 0.75, 0.95, 0.99])
        variance = max(0.0, result.sum_squares / result.count - (result.total / result.count) ** 2)
        summaries.append({
            "variable": name, "units": VARIABLES[name][1],
            "valid_grid_cell_observations": result.count,
            "sample_size": len(sample), "sample_fraction": SAMPLE_FRACTION,
            "mean": result.total / result.count, "std_population": np.sqrt(variance),
            "min": result.minimum, "max": result.maximum,
            "p05_sample": quantiles[0], "p25_sample": quantiles[1],
            "median_sample": quantiles[2], "p75_sample": quantiles[3],
            "iqr_sample": quantiles[3] - quantiles[1],
            "p95_sample": quantiles[4], "p99_sample": quantiles[5],
        })
        for grouping, totals, squares, counts in (
            ("month", result.month_sum, result.month_squares, result.month_count),
            ("hour_utc", result.hour_sum, result.hour_squares, result.hour_count),
        ):
            groups = result.sample_months if grouping == "month" else result.sample_hours
            group_quantiles, group_sample_counts = grouped_quantiles(
                result, groups, 13 if grouping == "month" else 24
            )
            for i, (average, deviation, count) in enumerate(
                zip(mean(totals, counts), std(totals, squares, counts), counts)
            ):
                if grouping == "month" and not 3 <= i <= 8:
                    continue
                group_index = i + 1 if grouping == "month" else i
                q25, median, q75 = group_quantiles[:, group_index]
                temporal.append({
                    "variable": name, "grouping": grouping,
                    "period": group_index,
                    "mean": average, "std_population": deviation,
                    "p25_sample": q25, "median_sample": median, "p75_sample": q75,
                    "iqr_sample": q75 - q25, "sample_size": group_sample_counts[group_index],
                    "valid_grid_cell_observations": count,
                })
        rain_quantiles, rain_sample_counts = grouped_quantiles(
            result, result.sample_rain_bins, len(RAIN_LABELS)
        )
        for i, (label, average, deviation, count) in enumerate(zip(
                RAIN_LABELS, mean(result.rain_sum, result.rain_count),
                std(result.rain_sum, result.rain_squares, result.rain_count), result.rain_count,
        )):
            q25, median, q75 = rain_quantiles[:, i]
            rain_report.append({
                "variable": name, "rain_rate_bin_mm_per_hour": label,
                "mean": average, "std_population": deviation,
                "p25_sample": q25, "median_sample": median, "p75_sample": q75,
                "iqr_sample": q75 - q25, "sample_size": rain_sample_counts[i],
                "paired_observations": count,
            })
    pd.DataFrame(summaries).to_csv(output_dir / "summary_statistics.csv", index=False)
    pd.DataFrame(temporal).to_csv(output_dir / "temporal_statistics.csv", index=False)
    pd.DataFrame(rain_report).to_csv(output_dir / "rain_rate_statistics.csv", index=False)
    print(f"2025 observations: {len(timestamps)} half-hour files, "
          f"{timestamps[0]} to {timestamps[-1]} UTC; "
          f"{len(missing)} missing intervals between first and last.")
    print(pd.DataFrame(summaries).to_string(index=False))
    for name, result in stats.items():
        print(f"{name}: {result.rain_count.sum()} valid rain-rate pairs "
              f"out of {result.count} valid uncertainty observations.")


def save_quality_categories(result, lat, lon, timestamps, output_dir):
    rows = []
    spatial_rows = []
    grid_lon, grid_lat = np.meshgrid(lon, lat)
    for scope, counts in result.counts.items():
        scope_title = "All valid pixels" if scope == "all" else "Rain >= 0.1 mm/h"
        totals = counts.sum(axis=(1, 2))
        total = totals.sum()
        proportions = 100 * totals / total
        for label, count, percentage in zip(QUALITY_LABELS, totals, proportions):
            rows.append({"scope": scope, "category": label, "observations": count,
                         "valid_observations": total, "percentage": percentage})

        fig, ax = plt.subplots(figsize=(8, 5))
        bars = ax.bar(QUALITY_LABELS, proportions, color=QUALITY_COLORS, edgecolor="black")
        for bar, count, percentage in zip(bars, totals, proportions):
            ax.annotate(f"{percentage:.1f}%\n({count:,})",
                        (bar.get_x() + bar.get_width() / 2, bar.get_height()),
                        ha="center", va="bottom", xytext=(0, 3), textcoords="offset points")
        ax.set_ylim(0, max(10, proportions.max() * 1.2))
        ax.set(ylabel="Share of valid observations (%)",
               title=f"Quality categories: {scope_title}")
        ax.grid(axis="y", alpha=0.25)
        fig.tight_layout()
        fig.savefig(output_dir / f"quality_categories_{scope}_distribution.png", dpi=180)
        plt.close(fig)

        cell_total = counts.sum(axis=0)
        cell_max = counts.max(axis=0)
        dominant = counts.argmax(axis=0)
        dominant[(counts == cell_max).sum(axis=0) > 1] = 3
        dominant = np.ma.masked_where(cell_total == 0, dominant)
        fractions = np.divide(
            100 * counts, cell_total[None, :, :],
            out=np.full(counts.shape, np.nan, dtype=float), where=cell_total[None, :, :] > 0,
        )
        fig = plt.figure(figsize=(18, 5))
        grid = fig.add_gridspec(1, 5, width_ratios=(1, 1, 1, 1, 0.05), wspace=0.16)
        axes = [fig.add_subplot(grid[i], projection=ccrs.PlateCarree()) for i in range(4)]
        axes[0].pcolormesh(
            lon, lat, dominant, transform=ccrs.PlateCarree(), shading="auto",
            cmap=ListedColormap([*QUALITY_COLORS, "#aaaaaa"]), vmin=-0.5, vmax=3.5,
        )
        axes[0].set_title("Most frequent category")
        axes[0].legend(
            handles=[Patch(color=color, label=label) for color, label in
                     zip([*QUALITY_COLORS, "#aaaaaa"], [*QUALITY_LABELS, "Tie"])],
            fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2,
        )
        for category, ax in enumerate(axes[1:]):
            mesh = ax.pcolormesh(
                lon, lat, fractions[category], transform=ccrs.PlateCarree(),
                shading="auto", cmap="viridis", vmin=0, vmax=100,
            )
            ax.set_title(QUALITY_LABELS[category])
        for i, ax in enumerate(axes):
            ax.coastlines(resolution="110m", linewidth=0.7)
            labels = {"bottom": "x", "left": "y"} if i == 0 else {"bottom": "x"}
            ax.gridlines(draw_labels=labels,
                         xlocs=mticker.MaxNLocator(4), ylocs=mticker.MaxNLocator(4),
                         linewidth=0.4, alpha=0.5)
        fig.colorbar(mesh, cax=fig.add_subplot(grid[4]), label="Share of valid observations (%)")
        fig.suptitle(f"Quality categories: {scope_title}")
        fig.savefig(output_dir / f"quality_categories_{scope}_spatial.png",
                    dpi=180, bbox_inches="tight")
        plt.close(fig)

        spatial_rows.append(pd.DataFrame({
            "scope": scope, "lat": grid_lat.ravel(), "lon": grid_lon.ravel(),
            "red_count": counts[0].ravel(), "yellow_count": counts[1].ravel(),
            "green_count": counts[2].ravel(), "valid_observations": cell_total.ravel(),
        }))
    summary = pd.DataFrame(rows)
    summary.to_csv(output_dir / "quality_category_statistics.csv", index=False)
    pd.concat(spatial_rows, ignore_index=True).to_csv(
        output_dir / "quality_category_spatial_counts.csv", index=False
    )
    expected = pd.date_range(timestamps[0], timestamps[-1], freq="30min")
    pd.DataFrame({"missing_time_utc": expected.difference(pd.DatetimeIndex(timestamps))}).to_csv(
        output_dir / "missing_timesteps.csv", index=False
    )
    print(summary.to_string(index=False))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=INPUT_DIR)
    parser.add_argument("--output-dir", type=Path)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument(
        "--rainy-errors", action="store_true",
        help="Analyse only random and relative errors where matched rain is >= 0.1 mm/h.",
    )
    modes.add_argument(
        "--quality-categories", action="store_true",
        help="Plot discrete quality categories for all pixels and rain >= 0.1 mm/h.",
    )
    args = parser.parse_args()
    output_dir = args.output_dir or (
        OUTPUT_DIR / "quality_categories" if args.quality_categories else
        OUTPUT_DIR / "rain_ge_0.1mmh" if args.rainy_errors else OUTPUT_DIR
    )
    with tempfile.TemporaryDirectory(prefix="imerg_uncertainty_") as temporary_dir:
        stats, lat, lon, timestamps = analyse(
            args.input_dir, RainReader(), Path(temporary_dir), rainy_errors=args.rainy_errors,
            quality_categories=args.quality_categories,
        )
        output_dir.mkdir(parents=True, exist_ok=True)
        if args.quality_categories:
            save_quality_categories(stats, lat, lon, timestamps, output_dir)
        else:
            save_reports(stats, timestamps, output_dir)
            for name, result in stats.items():
                plot_distribution(name, result, output_dir, args.rainy_errors)
                plot_temporal(name, result, output_dir, args.rainy_errors)
                plot_spatial(name, result, lat, lon, output_dir, args.rainy_errors)
                plot_rain_relationship(name, result, output_dir, args.rainy_errors)
                if args.rainy_errors:
                    plot_spatial_count(name, result, lat, lon, output_dir)
    print(f"Saved plots and statistics to {output_dir}")


if __name__ == "__main__":
    main()
