#!/usr/bin/env python3
"""Compare hourly IMERG precipitation with 2025 Parsivel disdrometers.

Run: conda run -n model_eval python imerg_uncertainty/compare_disdrometer.py
Hours are labelled by their UTC start and cover [start, start + 1 hour].
"""

import argparse
import gzip
import io
import logging
import sys
from pathlib import Path

import boto3
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np
import pandas as pd
import xarray as xr


INPUT_DIR = Path("/expats-sfs/other_data/teamx/Disdrometers/Parsivel_netcdf")
OUTPUT_DIR = Path(__file__).resolve().parent / "plots" / "disdrometer_comparison"
OROGRAPHY_FILE = Path("/expats-sfs/other_data/orography/orography_from_geotiff.nc")
YEAR_START = pd.Timestamp("2025-01-01")
YEAR_END = pd.Timestamp("2026-01-01")
STEP = pd.Timedelta(seconds=15)
INTERVALS_PER_HOUR = 240
GPS_MAX_SPREAD_KM = 1.0
WET_THRESHOLD_MM = 0.1
ACCUMULATION_TOLERANCE_MM = 1e-8
METHODS = {"nearest": "imerg_nearest_mm", "mean3": "imerg_mean3_mm"}
ALTITUDE_LABELS = ["<500", "500-1000", "1000-1500", ">=1500"]
INTENSITY_LABELS = ["0", "(0, 0.1)", "[0.1, 1)", "[1, 5)", ">=5"]
LOGGER = logging.getLogger("disdrometer_comparison")


def distance_km(lat, lon, target_lat, target_lon):
    lat1, lat2 = np.radians(lat), np.radians(target_lat)
    dlat = lat2 - lat1
    dlon = np.radians(target_lon - lon)
    a = np.sin(dlat / 2) ** 2 + np.cos(lat1) * np.cos(lat2) * np.sin(dlon / 2) ** 2
    return 6371.0 * 2 * np.arcsin(np.sqrt(np.clip(a, 0, 1)))


def add_site_elevations(sites, orography_file):
    """Use the nearest lat/lon grid point, as in plot_rain_from_parsivel.py."""
    with xr.open_dataset(orography_file) as dataset:
        lat = np.asarray(dataset.lat.values)
        lon = np.asarray(dataset.lon.values)
        elevation = np.asarray(dataset.orography.values)
    if lat.ndim != 2 or lat.shape != lon.shape or lat.shape != elevation.shape:
        raise ValueError("Orography, latitude and longitude must share a 2D grid")
    valid_coords = np.isfinite(lat) & np.isfinite(lon)
    if not valid_coords.any():
        raise ValueError("Orography grid has no valid coordinates")
    results = []
    for row in sites.itertuples():
        if not (np.isfinite(row.latitude) and np.isfinite(row.longitude)
                and np.nanmin(lat) <= row.latitude <= np.nanmax(lat)
                and np.nanmin(lon) <= row.longitude <= np.nanmax(lon)):
            raise ValueError(f"{row.site}: coordinates outside the orography grid")
        distance = np.where(valid_coords, (lat - row.latitude) ** 2 + (lon - row.longitude) ** 2, np.inf)
        iy, ix = np.unravel_index(np.argmin(distance), distance.shape)
        value = float(elevation[iy, ix])
        if not np.isfinite(value):
            raise ValueError(f"{row.site}: nearest orography elevation is missing")
        results.append((value, float(lat[iy, ix]), float(lon[iy, ix])))
    sites = sites.copy()
    sites[["altitude_m", "orography_latitude", "orography_longitude"]] = results
    return sites


def add_analysis_groups(hourly, sites):
    site_altitudes = sites[["site", "altitude_m"]]
    hourly = hourly.merge(site_altitudes, on="site", how="left", validate="many_to_one")
    if hourly.altitude_m.isna().any():
        raise ValueError("Missing orography altitude for at least one station")
    hourly["altitude_range"] = pd.cut(
        hourly.altitude_m, [-np.inf, 500, 1000, 1500, np.inf],
        labels=ALTITUDE_LABELS, right=False,
    )
    rain = hourly.parsivel_mm.round(8)
    hourly["intensity_range"] = pd.cut(
        rain, [-np.inf, 0, 0.1, 1, 5, np.inf],
        labels=INTENSITY_LABELS, right=False,
    )
    hourly.loc[rain.eq(0), "intensity_range"] = "0"
    hourly["hour_utc"] = hourly.hour_start_utc.dt.hour
    return hourly


def hourly_disdrometer(times, accum):
    """Difference consecutive 15-second cumulative readings, preserving gaps."""
    times = pd.DatetimeIndex(times).as_unit("ns")
    accum = np.asarray(accum, dtype=float)
    if len(times) != len(accum) or len(times) < 2:
        raise ValueError("Expected at least two paired time and accumulation readings")
    if times.hasnans or times.has_duplicates or not times.is_monotonic_increasing:
        raise ValueError("Disdrometer timestamps must be valid, unique and increasing")
    if np.any(times.asi8 % STEP.value):
        raise ValueError("Disdrometer times do not align with the 15-second UTC grid")
    diff = np.diff(accum)
    valid_reading = np.isfinite(accum) & (accum >= 0)
    valid = (np.diff(times.asi8) == STEP.value) & valid_reading[:-1] & valid_reading[1:]
    reset = valid & (diff < -ACCUMULATION_TOLERANCE_MM)
    intervals = pd.DataFrame({
        "hour_start_utc": times[:-1].floor("h"),
        "valid_intervals": valid.astype(int),
        "reset_intervals": reset.astype(int),
        "increment_mm": np.where(valid & ~reset, np.maximum(diff, 0), 0),
    })
    grouped = intervals.groupby("hour_start_utc").sum()
    hours = pd.date_range(times[0].floor("h"), times[-2].floor("h"), freq="h")
    grouped = grouped.reindex(hours, fill_value=0)
    grouped.index.name = "hour_start_utc"
    complete = grouped.valid_intervals.eq(INTERVALS_PER_HOUR)
    no_reset = grouped.reset_intervals.eq(0)
    grouped["parsivel_status"] = np.where(
        ~no_reset, "counter_reset", np.where(complete, "ok", "incomplete")
    )
    grouped["parsivel_mm"] = grouped.increment_mm.where(complete & no_reset)
    return grouped.drop(columns="increment_mm").reset_index()


def read_site(site_dir, start, end):
    paths = []
    for path in sorted(site_dir.iterdir()):
        if not path.name.endswith((".nc", ".nc.gz")) or not path.name[:8].isdigit():
            continue
        date = pd.to_datetime(path.name[:8], format="%Y%m%d")
        if start <= date <= end:
            paths.append((date, path))
    if not paths:
        return None
    dates = [date for date, _ in paths]
    if len(set(dates)) != len(dates):
        raise ValueError(f"Duplicate daily Parsivel files for {site_dir.name}")

    time_parts, rain_parts, gps_points, file_rows = [], [], [], []
    for date, path in paths:
        if path.name.endswith(".gz"):
            with gzip.open(path, "rb") as file:
                raw = file.read()
        else:
            raw = path.read_bytes()
        with xr.open_dataset(io.BytesIO(raw), engine="h5netcdf") as dataset:
            if dataset.rain_accum.attrs.get("units") != "mm":
                raise ValueError(f"Expected accumulated rain in mm: {path}")
            time_label = dataset.time.attrs.get("long_name", "")
            if time_label and "UTC" not in time_label.upper():
                raise ValueError(f"Unrecognized time basis {time_label!r}: {path}")
            assumed_utc = not bool(time_label)
            if assumed_utc:
                LOGGER.warning("Time-zone metadata absent; assuming UTC: %s", path)
            times = pd.DatetimeIndex(dataset.time.values)
            if times.empty or times.hasnans or not (times.normalize() == date).all():
                raise ValueError(f"Time coordinate does not match daily filename: {path}")
            accum = np.asarray(dataset.rain_accum.values, dtype=float)
            if accum.ndim != 1 or len(accum) != len(times):
                raise ValueError(f"Unexpected rain accumulation dimensions: {path}")
            lat = float(dataset.gps_latitude.values)
            lon = float(dataset.gps_longitude.values)
            gps_valid = np.isfinite(lat) and np.isfinite(lon) and abs(lat) <= 90 and abs(lon) <= 180
            gps_valid = gps_valid and (lat != 0 or lon != 0)
            if gps_valid:
                gps_points.append((lat, lon))
            file_rows.append({
                "site": site_dir.name, "file": str(path), "date": date,
                "gps_valid": gps_valid, "latitude": lat, "longitude": lon,
                "time_utc_assumed": assumed_utc, "valid_accum_readings": np.isfinite(accum).sum(),
            })
            time_parts.append(times.values)
            rain_parts.append(accum)
    if not gps_points:
        raise ValueError(f"No valid GPS coordinates found for {site_dir.name}")
    gps = np.asarray(gps_points)
    lat, lon = np.median(gps, axis=0)
    spread = float(distance_km(lat, lon, gps[:, 0], gps[:, 1]).max())
    if spread > GPS_MAX_SPREAD_KM:
        raise ValueError(f"GPS locations for {site_dir.name} span more than {GPS_MAX_SPREAD_KM} km")
    if len(gps_points) != len(paths):
        LOGGER.warning("%s: %d files without GPS; using median site coordinates",
                       site_dir.name, len(paths) - len(gps_points))
    hourly = hourly_disdrometer(np.concatenate(time_parts), np.concatenate(rain_parts))
    hourly = hourly[(hourly.hour_start_utc >= start) & (hourly.hour_start_utc < end)].copy()
    hourly.insert(0, "site", site_dir.name)
    site = {"site": site_dir.name, "latitude": lat, "longitude": lon,
            "gps_valid_files": len(gps_points), "files": len(paths), "max_gps_distance_km": spread}
    return hourly, site, file_rows


def nearest_grid_points(lat, lon, grid_lat, grid_lon, count=3):
    grid_lat = np.asarray(grid_lat, dtype=float)
    grid_lon = np.asarray(grid_lon, dtype=float)
    if (grid_lat.ndim != 1 or grid_lon.ndim != 1 or not np.isfinite(grid_lat).all()
            or not np.isfinite(grid_lon).all()):
        raise ValueError("Expected finite 1D IMERG latitude and longitude coordinates")
    if not (grid_lat.min() <= lat <= grid_lat.max() and grid_lon.min() <= lon <= grid_lon.max()):
        raise ValueError(f"Station ({lat}, {lon}) lies outside the IMERG grid")
    lon_2d, lat_2d = np.meshgrid(grid_lon, grid_lat)
    distances = distance_km(lat, lon, lat_2d, lon_2d)
    if distances.size < count:
        raise ValueError(f"IMERG grid has fewer than {count} points")
    chosen = np.argsort(distances.ravel(), kind="stable")[:count]
    iy, ix = np.unravel_index(chosen, distances.shape)
    return iy, ix, distances[iy, ix]


def imerg_hour(field, hour_start, iy, ix):
    """Return one-hour totals at three pixels; both half-hours are required."""
    times = pd.DatetimeIndex(field.time.values)
    if times.has_duplicates or times.hasnans:
        raise ValueError("IMERG timestamps must be valid and unique")
    indices = times.get_indexer([hour_start, hour_start + pd.Timedelta(minutes=30)])
    if (indices < 0).any():
        return np.full(len(iy), np.nan), "missing_half_hour"
    values = np.asarray(field.isel(time=indices).transpose("time", "lat", "lon").values)
    selected = values[:, iy, ix]
    valid = np.isfinite(selected) & (selected >= 0)
    totals = np.where(valid.all(axis=0), 0.5 * np.where(valid, selected, 0).sum(axis=0), np.nan)
    return totals, "ok" if valid.all() else "missing_or_negative_pixel"


def create_client():
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from s3_credentials import S3_ACCESS_KEY, S3_BUCKET_NAME, S3_ENDPOINT_URL, S3_SECRET_ACCESS_KEY
    s3 = boto3.client("s3", endpoint_url=S3_ENDPOINT_URL, aws_access_key_id=S3_ACCESS_KEY,
                      aws_secret_access_key=S3_SECRET_ACCESS_KEY)
    return s3, S3_BUCKET_NAME


def bucket_dates(s3, bucket):
    result = set()
    for page in s3.get_paginator("list_objects_v2").paginate(Bucket=bucket, Prefix="IMERG_daily_2025-"):
        for item in page.get("Contents", []):
            name = item["Key"]
            if len(name) == len("IMERG_daily_2025-01-01.nc") and name.endswith(".nc"):
                result.add(pd.to_datetime(name[len("IMERG_daily_"):-3], format="%Y-%m-%d"))
    if not result:
        raise FileNotFoundError(f"No 2025 daily IMERG files in bucket {bucket}")
    return result


def match_imerg(hourly, sites, s3, bucket):
    available = bucket_dates(s3, bucket)
    hourly = hourly.copy()
    hourly["imerg_status"] = "not_evaluated"
    for column in METHODS.values():
        hourly[column] = np.nan
    site_info = sites.set_index("site")
    grid_rows = None
    expected_lat = expected_lon = None
    for day, indices in hourly[hourly.parsivel_status == "ok"].groupby(
            hourly.hour_start_utc.dt.normalize()).groups.items():
        if day not in available:
            LOGGER.warning("No IMERG bucket file for %s", day.date())
            hourly.loc[indices, "imerg_status"] = "missing_imerg_file"
            continue
        key = f"IMERG_daily_{day:%Y-%m-%d}.nc"
        LOGGER.info("Matching %s", key)
        with s3.get_object(Bucket=bucket, Key=key)["Body"] as body:
            raw = body.read()
        with xr.open_dataset(io.BytesIO(raw), engine="h5netcdf") as dataset:
            field = dataset["precipitation"].transpose("time", "lat", "lon").load()
        lat, lon = field.lat.values, field.lon.values
        if grid_rows is None:
            expected_lat, expected_lon = lat.copy(), lon.copy()
            grid_rows = []
            grid_indices = {}
            for name, row in site_info.iterrows():
                iy, ix, distances = nearest_grid_points(row.latitude, row.longitude, lat, lon)
                grid_indices[name] = (iy, ix)
                for rank, (i, j, distance) in enumerate(zip(iy, ix, distances), 1):
                    grid_rows.append({"site": name, "rank": rank, "latitude": lat[i],
                                      "longitude": lon[j], "distance_km": distance})
        elif not (np.array_equal(lat, expected_lat) and np.array_equal(lon, expected_lon)):
            raise ValueError(f"IMERG grid changed in {key}")
        day_rows = hourly.loc[indices]
        for index, row in day_rows.iterrows():
            iy, ix = grid_indices[row.site]
            totals, status = imerg_hour(field, row.hour_start_utc, iy, ix)
            hourly.at[index, "imerg_status"] = status
            if np.isfinite(totals[0]):
                hourly.at[index, "imerg_nearest_mm"] = totals[0]
            if np.isfinite(totals).all():
                hourly.at[index, "imerg_mean3_mm"] = totals.mean()
    if grid_rows is None:
        raise ValueError("No complete disdrometer hours with an available IMERG daily file")
    return hourly, pd.DataFrame(grid_rows)


def summarize_pairs(rows, column):
    observed = rows.parsivel_mm.to_numpy()
    predicted = rows[column].to_numpy()
    error = predicted - observed
    correlation = (np.corrcoef(observed, predicted)[0, 1]
                   if len(rows) > 1 and np.std(observed) > 0 and np.std(predicted) > 0
                   else np.nan)
    q25, median, q75 = np.quantile(error, [0.25, 0.5, 0.75])
    return {
        "paired_hours": len(rows), "mean_bias_mm": error.mean(),
        "mae_mm": np.abs(error).mean(), "rmse_mm": np.sqrt(np.mean(error ** 2)),
        "median_bias_mm": median, "bias_p25_mm": q25, "bias_p75_mm": q75,
        "pearson_r": correlation, "pearson_r_squared": correlation ** 2,
        "parsivel_total_mm": observed.sum(), "imerg_total_mm": predicted.sum(),
    }


def calculate_metrics(hourly):
    records = []
    for method, column in METHODS.items():
        valid = hourly[np.isfinite(hourly.parsivel_mm) & np.isfinite(hourly[column])]
        for site, site_rows in [("ALL", valid), *valid.groupby("site", sort=True)]:
            wet = site_rows.parsivel_mm >= WET_THRESHOLD_MM - ACCUMULATION_TOLERANCE_MM
            positive = (site_rows.parsivel_mm > 0) & (site_rows[column] > 0)
            for scope, rows in (("all", site_rows), ("parsivel_ge_0.1mm", site_rows[wet]),
                                ("both_positive", site_rows[positive])):
                if rows.empty:
                    continue
                records.append({
                    "site": site, "method": method, "scope": scope, "paired_hours": len(rows),
                    **summarize_pairs(rows, column),
                })
    if not records:
        raise ValueError("No valid hourly IMERG/Parsivel pairs")
    return pd.DataFrame(records)


def calculate_grouped_metrics(hourly):
    records = []
    for method, column in METHODS.items():
        valid = hourly[np.isfinite(hourly.parsivel_mm) & np.isfinite(hourly[column])]
        for altitude, altitude_rows in [("ALL", valid), *(
                (label, valid[valid.altitude_range == label]) for label in ALTITUDE_LABELS)]:
            for scope, rows in (
                ("all", altitude_rows),
                ("parsivel_ge_0.1mm", altitude_rows[
                    altitude_rows.parsivel_mm >= WET_THRESHOLD_MM - ACCUMULATION_TOLERANCE_MM]),
            ):
                if rows.empty:
                    continue
                groups = [("overall", "all", rows)]
                for dimension in ("hour_utc", "intensity_range"):
                    groups.extend((dimension, str(group), part) for group, part in
                                  rows.groupby(dimension, observed=True, sort=True))
                for dimension, group, part in groups:
                    records.append({
                        "method": method, "altitude_range_m": altitude, "scope": scope,
                        "dimension": dimension, "group": group,
                        **summarize_pairs(part, column),
                    })
    if not records:
        raise ValueError("No valid hourly IMERG/Parsivel pairs for grouped statistics")
    return pd.DataFrame(records)


def calculate_wet_contingency(hourly):
    records = []
    for method, column in METHODS.items():
        valid = hourly[np.isfinite(hourly.parsivel_mm) & np.isfinite(hourly[column])]
        groups = [("overall", "ALL", valid)]
        groups.extend(("altitude", label, valid[valid.altitude_range == label])
                      for label in ALTITUDE_LABELS)
        groups.extend(("site", site, rows) for site, rows in valid.groupby("site", sort=True))
        for group_type, group, rows in groups:
            if rows.empty:
                continue
            observed = rows.parsivel_mm >= WET_THRESHOLD_MM - ACCUMULATION_TOLERANCE_MM
            predicted = rows[column] >= WET_THRESHOLD_MM - ACCUMULATION_TOLERANCE_MM
            hits = int((observed & predicted).sum())
            misses = int((observed & ~predicted).sum())
            false_alarms = int((~observed & predicted).sum())
            correct_negatives = int((~observed & ~predicted).sum())
            n = len(rows)

            def ratio(numerator, denominator):
                return numerator / denominator if denominator else np.nan

            chance_hits = (hits + misses) * (hits + false_alarms) / n
            records.append({
                "group_type": group_type, "group": group, "method": method,
                "wet_threshold_mm": WET_THRESHOLD_MM, "paired_hours": n,
                "hits": hits, "misses": misses, "false_alarms": false_alarms,
                "correct_negatives": correct_negatives,
                "probability_of_detection": ratio(hits, hits + misses),
                "false_alarm_ratio": ratio(false_alarms, hits + false_alarms),
                "false_positive_rate": ratio(false_alarms, false_alarms + correct_negatives),
                "critical_success_index": ratio(hits, hits + misses + false_alarms),
                "equitable_threat_score": ratio(
                    hits - chance_hits, hits + misses + false_alarms - chance_hits),
                "accuracy": ratio(hits + correct_negatives, n),
                "frequency_bias": ratio(hits + false_alarms, hits + misses),
            })
    if not records:
        raise ValueError("No valid hourly IMERG/Parsivel pairs for wet/dry contingency")
    return pd.DataFrame(records)


def plot_wet_contingency(contingency, output_dir):
    groups = [("overall", "ALL"), *(("altitude", label) for label in ALTITUDE_LABELS)]
    fig, axes = plt.subplots(len(groups), len(METHODS), figsize=(10, 17), squeeze=False)
    for row_index, (group_type, group) in enumerate(groups):
        for col_index, method in enumerate(METHODS):
            ax = axes[row_index, col_index]
            selected = contingency[(contingency.group_type == group_type) &
                                   (contingency.group == group) & (contingency.method == method)]
            title = "All altitudes" if group_type == "overall" else f"Altitude {group} m"
            ax.set_title(f"{title} - {method}")
            ax.set_xticks([0, 1], ["wet", "dry"])
            ax.set_yticks([0, 1], ["wet", "dry"])
            ax.set_xlabel("IMERG")
            ax.set_ylabel("Parsivel")
            if selected.empty:
                ax.text(0.5, 0.5, "No valid pairs", ha="center", va="center", transform=ax.transAxes)
                continue
            data = selected.iloc[0]
            counts = np.array([[data.hits, data.misses],
                               [data.false_alarms, data.correct_negatives]], dtype=float)
            totals = counts.sum(axis=1, keepdims=True)
            percent = np.divide(counts * 100, totals, out=np.full_like(counts, np.nan),
                                where=totals != 0)
            ax.imshow(percent, cmap="Blues", vmin=0, vmax=100)
            for y, names in enumerate((("Hit", "Miss"), ("False alarm", "Correct dry"))):
                for x, name in enumerate(names):
                    fraction = f"{percent[y, x]:.1f}%" if np.isfinite(percent[y, x]) else "N/A"
                    ax.text(x, y, f"{name}\n{int(counts[y, x]):,} ({fraction})",
                            ha="center", va="center",
                            color="white" if percent[y, x] >= 60 else "black")
    fig.suptitle("Wet/dry contingency (>= 0.1 mm/hour is wet)\n"
                 "Counts and percentages within each Parsivel row")
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(output_dir / "wet_detection_contingency.png", dpi=180)
    plt.close(fig)

    fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharex=True)
    scores = (("probability_of_detection", "Probability of detection"),
              ("false_alarm_ratio", "False alarm ratio"),
              ("critical_success_index", "Critical success index"),
              ("equitable_threat_score", "Equitable threat score"))
    labels = ["ALL", *ALTITUDE_LABELS]
    for ax, (score, label) in zip(axes.flat, scores):
        for method, color in (("nearest", "tab:orange"), ("mean3", "tab:green")):
            values = contingency[(contingency.method == method) &
                                 (contingency.group_type.isin(["overall", "altitude"]))]
            values = values.set_index("group").reindex(labels)
            ax.plot(range(len(labels)), values[score], marker="o", label=method, color=color)
        ax.axhline(0, color="black", linewidth=0.8)
        ax.set_title(label)
        ax.set_xticks(range(len(labels)), labels)
        ax.grid(alpha=0.25)
    axes[0, 0].legend()
    fig.supxlabel("Station altitude (m); ALL pools all sites")
    fig.suptitle("Wet-hour detection scores (>= 0.1 mm/hour)")
    fig.tight_layout()
    fig.savefig(output_dir / "wet_detection_scores.png", dpi=180)
    plt.close(fig)


def calculate_diurnal_precipitation(hourly):
    columns = ["parsivel_mm", *METHODS.values()]
    paired = hourly[np.isfinite(hourly[columns]).all(axis=1)]
    records = []
    for altitude, altitude_rows in [("ALL", paired), *(
            (label, paired[paired.altitude_range == label]) for label in ALTITUDE_LABELS)]:
        for scope, rows in (
            ("all", altitude_rows),
            ("parsivel_ge_0.1mm", altitude_rows[
                altitude_rows.parsivel_mm >= WET_THRESHOLD_MM - ACCUMULATION_TOLERANCE_MM]),
        ):
            for hour, part in rows.groupby("hour_utc", sort=True):
                for source, column in (("Parsivel", "parsivel_mm"), *METHODS.items()):
                    q25, median, q75 = np.quantile(part[column], [0.25, 0.5, 0.75])
                    records.append({"altitude_range_m": altitude, "scope": scope, "hour_utc": hour,
                                    "source": source, "paired_hours": len(part),
                                    "median_mm": median, "p25_mm": q25, "p75_mm": q75})
    if not records:
        raise ValueError("No common valid pairs for diurnal precipitation statistics")
    return pd.DataFrame(records)


def plot_diurnal_precipitation(diurnal, scope, output_path):
    fig, axes = plt.subplots(3, 2, figsize=(14, 11), sharex=True)
    for ax, altitude in zip(axes.flat, ["ALL", *ALTITUDE_LABELS]):
        data = diurnal[(diurnal.altitude_range_m == altitude) & (diurnal.scope == scope)]
        for source, color in (("Parsivel", "tab:blue"), ("nearest", "tab:orange"),
                              ("mean3", "tab:green")):
            values = data[data.source == source].set_index("hour_utc").reindex(range(24))
            ax.plot(range(24), values.median_mm, label=source, color=color, marker=".", linewidth=1.2)
            ax.fill_between(range(24), values.p25_mm.to_numpy(dtype=float),
                            values.p75_mm.to_numpy(dtype=float), color=color, alpha=0.1)
        ax.grid(alpha=0.2)
        ax.set_title("All altitudes" if altitude == "ALL" else f"Altitude {altitude} m")
        ax.set_ylabel("Hourly accumulation (mm)")
        ax.set_xticks(range(24))
    axes.flat[-1].set_visible(False)
    axes.flat[0].legend()
    fig.supxlabel("UTC hour")
    scope_label = "all paired hours" if scope == "all" else "Parsivel >= 0.1 mm/hour"
    fig.suptitle(f"Diurnal precipitation: median and IQR on common paired hours ({scope_label})")
    fig.tight_layout()
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def plot_grouped_bias(grouped, dimension, scope, output_path):
    labels = [str(i) for i in range(24)] if dimension == "hour_utc" else INTENSITY_LABELS
    fig, axes = plt.subplots(3, 2, figsize=(14, 11), sharex=True)
    for ax, altitude in zip(axes.flat, ["ALL", *ALTITUDE_LABELS]):
        data = grouped[(grouped.altitude_range_m == altitude) &
                       (grouped.dimension == dimension) & (grouped.scope == scope)]
        for method, color in (("nearest", "tab:orange"), ("mean3", "tab:green")):
            values = data[data.method == method].set_index("group").reindex(labels)
            x = np.arange(len(labels))
            ax.plot(x, values.median_bias_mm, label=method, color=color, marker=".", linewidth=1.3)
            ax.fill_between(x, values.bias_p25_mm.to_numpy(dtype=float),
                            values.bias_p75_mm.to_numpy(dtype=float), color=color, alpha=0.15)
        ax.axhline(0, color="black", linewidth=0.8)
        ax.grid(alpha=0.2)
        ax.set_title("All altitudes" if altitude == "ALL" else f"Altitude {altitude} m")
        ax.set_ylabel("IMERG - Parsivel (mm/hour)")
        ax.set_xticks(np.arange(len(labels)), labels, rotation=45 if dimension != "hour_utc" else 0)
    axes.flat[-1].set_visible(False)
    axes.flat[0].legend()
    title = "UTC hour" if dimension == "hour_utc" else "Parsivel hourly accumulation (mm)"
    fig.supxlabel(title)
    scope_label = "all paired hours" if scope == "all" else "Parsivel >= 0.1 mm/hour"
    fig.suptitle(f"Median bias and IQR by {title.lower()} ({scope_label})")
    fig.tight_layout()
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def plot_results(hourly, metrics, grouped, sites, output_dir):
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    for ax, (method, column) in zip(axes, METHODS.items()):
        rows = hourly[np.isfinite(hourly.parsivel_mm) & np.isfinite(hourly[column])]
        if rows.empty:
            ax.set_title(f"{method}: no valid pairs")
            continue
        x, y = rows.parsivel_mm.to_numpy(), rows[column].to_numpy()
        maximum = max(x.max(), y.max(), 0.1)
        mesh = ax.hist2d(x, y, bins=80, range=[[0, maximum], [0, maximum]], norm=LogNorm())
        fig.colorbar(mesh[3], ax=ax, label="Paired hours")
        ax.plot([0, maximum], [0, maximum], color="red", linestyle="--")
        r = summarize_pairs(rows, column)["pearson_r"]
        ax.set(xlabel="Parsivel hourly accumulation (mm)",
               ylabel="IMERG hourly accumulation (mm)",
               title=f"{method}: {len(rows):,} paired hours; Pearson r={r:.2f}")
    fig.tight_layout()
    fig.savefig(output_dir / "hourly_comparison.png", dpi=180)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    for ax, (method, column) in zip(axes, METHODS.items()):
        rows = hourly[np.isfinite(hourly.parsivel_mm) & np.isfinite(hourly[column])]
        positive = rows[(rows.parsivel_mm > 0) & (rows[column] > 0)]
        if positive.empty:
            ax.set_title(f"{method}: no positive pairs")
            continue
        x, y = positive.parsivel_mm.to_numpy(), positive[column].to_numpy()
        lower = min(x.min(), y.min())
        upper = max(x.max(), y.max())
        if lower == upper:
            lower, upper = lower / 2, upper * 2
        edges = np.geomspace(lower, np.nextafter(upper, np.inf), 81)
        mesh = ax.hist2d(x, y, bins=[edges, edges], norm=LogNorm())
        fig.colorbar(mesh[3], ax=ax, label="Paired hours")
        ax.plot([lower, upper], [lower, upper], color="red", linestyle="--")
        r = summarize_pairs(positive, column)["pearson_r"]
        ax.set(xscale="log", yscale="log", xlabel="Parsivel hourly accumulation (mm)",
               ylabel="IMERG hourly accumulation (mm)",
               title=f"{method}: {len(positive):,}/{len(rows):,} both positive; r(raw)={r:.2f}")
        ax.text(0.02, 0.98, f"Parsivel zero: {(rows.parsivel_mm == 0).sum():,}\n"
                f"IMERG zero: {(rows[column] == 0).sum():,}",
                transform=ax.transAxes, va="top", fontsize=8,
                bbox={"facecolor": "white", "alpha": 0.8, "edgecolor": "none"})
    fig.suptitle("Logarithmic axes and bin edges; pairs with either value zero excluded")
    fig.tight_layout()
    fig.savefig(output_dir / "hourly_comparison_log.png", dpi=180)
    plt.close(fig)

    for scope, suffix, title in (
        ("all", "all", "All paired hours"),
        ("parsivel_ge_0.1mm", "wet", "Parsivel >= 0.1 mm/hour"),
    ):
        selected = metrics[(metrics.site != "ALL") & (metrics.scope == scope)]
        if selected.empty:
            LOGGER.warning("No data for site-bias plot: %s", scope)
            continue
        site_order = (sites[sites.site.isin(selected.site)]
                      .sort_values(["altitude_m", "site"]))
        site_names = site_order.site.tolist()
        labels = [f"{row.site} ({row.altitude_m:.0f} m)" for row in site_order.itertuples()]
        fig, axes = plt.subplots(1, 2, figsize=(12, max(5, len(site_names) * 0.32)), sharey=True)
        for ax, method in zip(axes, METHODS):
            data = selected[selected.method == method].set_index("site").reindex(site_names)
            y = np.arange(len(site_names))
            med = data.median_bias_mm.to_numpy()
            ax.errorbar(med, y, xerr=np.maximum(0, np.array([
                med - data.bias_p25_mm.to_numpy(), data.bias_p75_mm.to_numpy() - med,
            ])), fmt="o", capsize=3)
            ax.axvline(0, color="black", linewidth=1)
            ax.set_yticks(y, labels)
            ax.set(title=method, xlabel="IMERG - Parsivel (mm/hour)")
            ax.grid(axis="x", alpha=0.25)
        axes[0].invert_yaxis()
        fig.suptitle(f"{title}: per-site median bias and interquartile range")
        fig.tight_layout()
        fig.savefig(output_dir / f"site_bias_{suffix}.png", dpi=180)
        plt.close(fig)

    for scope, suffix in (("all", "all"), ("parsivel_ge_0.1mm", "wet")):
        selected = grouped[(grouped.dimension == "overall") & (grouped.scope == scope)]
        fig, axes = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
        for ax, method in zip(axes, METHODS):
            data = selected[selected.method == method].set_index("altitude_range_m").reindex(ALTITUDE_LABELS)
            med = data.median_bias_mm.to_numpy()
            ax.errorbar(med, np.arange(len(ALTITUDE_LABELS)),
                        xerr=np.maximum(0, np.array([med - data.bias_p25_mm.to_numpy(),
                                                    data.bias_p75_mm.to_numpy() - med])),
                        fmt="o", capsize=3)
            ax.axvline(0, color="black", linewidth=1)
            ax.set_yticks(np.arange(len(ALTITUDE_LABELS)), ALTITUDE_LABELS)
            ax.set(title=method, xlabel="IMERG - Parsivel (mm/hour)")
            ax.grid(axis="x", alpha=0.25)
        axes[0].set_ylabel("Station altitude (m)")
        axes[0].invert_yaxis()
        scope_label = "all paired hours" if scope == "all" else "Parsivel >= 0.1 mm/hour"
        fig.suptitle(f"Altitude groups: median bias and IQR ({scope_label})")
        fig.tight_layout()
        fig.savefig(output_dir / f"altitude_bias_{suffix}.png", dpi=180)
        plt.close(fig)

    for dimension, scope, filename in (
        ("hour_utc", "all", "diurnal_bias_all.png"),
        ("hour_utc", "parsivel_ge_0.1mm", "diurnal_bias_wet.png"),
        ("intensity_range", "all", "intensity_bias.png"),
    ):
        plot_grouped_bias(grouped, dimension, scope, output_dir / filename)

    daily_dir = output_dir / "daily_by_site"
    daily_dir.mkdir(exist_ok=True)
    for site, site_rows in hourly.groupby("site", sort=True):
        paired = site_rows.dropna(subset=["parsivel_mm", *METHODS.values()])
        if paired.empty:
            LOGGER.warning("No common paired hours for daily plot: %s", site)
            continue
        daily = paired.set_index("hour_start_utc").resample("1D").agg(
            parsivel_mm=("parsivel_mm", "sum"), nearest_mm=("imerg_nearest_mm", "sum"),
            mean3_mm=("imerg_mean3_mm", "sum"), paired_hours=("parsivel_mm", "count"),
        )
        daily.loc[daily.paired_hours == 0, ["parsivel_mm", "nearest_mm", "mean3_mm"]] = np.nan
        fig, axes = plt.subplots(2, 1, figsize=(12, 6), sharex=True,
                                 gridspec_kw={"height_ratios": [3, 1]})
        for column, label, style in (("parsivel_mm", "Parsivel", "-"),
                                     ("nearest_mm", "IMERG nearest", "-"),
                                     ("mean3_mm", "IMERG mean of 3", "--")):
            axes[0].plot(daily.index, daily[column], label=label, linewidth=1.2, linestyle=style)
        axes[0].set(title=f"{site}: daily sums over common paired hours", ylabel="Rain (mm)")
        axes[0].legend()
        axes[0].grid(alpha=0.25)
        axes[1].bar(daily.index, daily.paired_hours, width=0.8, color="#666666")
        axes[1].set(ylim=(0, 24), ylabel="Paired hours", xlabel="Date (UTC)")
        fig.autofmt_xdate()
        fig.tight_layout()
        fig.savefig(daily_dir / f"{site}.png", dpi=160)
        plt.close(fig)


def write_reports(hourly, sites, output_dir, orography_file):
    sites = add_site_elevations(sites, orography_file)
    analysis = add_analysis_groups(hourly, sites)
    metrics = calculate_metrics(analysis)
    grouped = calculate_grouped_metrics(analysis)
    contingency = calculate_wet_contingency(analysis)
    diurnal = calculate_diurnal_precipitation(analysis)
    sites.to_csv(output_dir / "station_locations.csv", index=False)
    metrics.to_csv(output_dir / "comparison_statistics.csv", index=False)
    grouped.to_csv(output_dir / "grouped_comparison_statistics.csv", index=False)
    contingency.to_csv(output_dir / "wet_detection_contingency.csv", index=False)
    diurnal.to_csv(output_dir / "diurnal_precipitation_statistics.csv", index=False)
    plot_results(analysis, metrics, grouped, sites, output_dir)
    plot_wet_contingency(contingency, output_dir)
    for scope, suffix in (("all", "all"), ("parsivel_ge_0.1mm", "wet")):
        plot_diurnal_precipitation(diurnal, scope, output_dir / f"diurnal_precipitation_{suffix}.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=INPUT_DIR)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_DIR)
    parser.add_argument("--orography-file", type=Path, default=OROGRAPHY_FILE)
    parser.add_argument("--reuse-matches", action="store_true",
                        help="Regenerate reports from hourly_matches.csv and station_locations.csv.")
    parser.add_argument("--start-date", default="2025-01-01", help="Inclusive UTC date.")
    parser.add_argument("--end-date", default="2026-01-01", help="Exclusive UTC date.")
    parser.add_argument("--sites", nargs="+", help="Optional site directory names.")
    args = parser.parse_args()
    start, end = pd.Timestamp(args.start_date), pd.Timestamp(args.end_date)
    if not (YEAR_START <= start < end <= YEAR_END) or start != start.normalize() or end != end.normalize():
        parser.error("Use daily start/end boundaries within 2025, with end exclusive")
    if (args.sites or start != YEAR_START or end != YEAR_END) and args.output_dir == OUTPUT_DIR:
        parser.error("Use a separate --output-dir for a restricted test run")
    if args.reuse_matches and (args.sites or start != YEAR_START or end != YEAR_END):
        parser.error("--reuse-matches uses all saved matches; date and site filters are not supported")
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    if args.reuse_matches:
        hourly = pd.read_csv(args.output_dir / "hourly_matches.csv", parse_dates=["hour_start_utc"])
        sites = pd.read_csv(args.output_dir / "station_locations.csv")
        write_reports(hourly, sites, args.output_dir, args.orography_file)
        LOGGER.info("Regenerated reports from saved matches in %s", args.output_dir)
        return
    dirs = sorted(path for path in args.input_dir.iterdir() if path.is_dir())
    if args.sites:
        missing = set(args.sites) - {path.name for path in dirs}
        if missing:
            raise ValueError(f"Unknown station directories: {sorted(missing)}")
        dirs = [path for path in dirs if path.name in args.sites]
    all_hourly, all_sites, all_files = [], [], []
    for site_dir in dirs:
        LOGGER.info("Reading station %s", site_dir.name)
        result = read_site(site_dir, start, end)
        if result is None:
            LOGGER.warning("No matching Parsivel files for %s", site_dir.name)
            continue
        hourly, site, files = result
        if hourly.empty:
            LOGGER.warning("No hourly intervals for %s", site_dir.name)
            continue
        all_hourly.append(hourly)
        all_sites.append(site)
        all_files.extend(files)
    if not all_hourly:
        raise ValueError("No disdrometer data found in the selected period")
    hourly = pd.concat(all_hourly, ignore_index=True)
    sites = pd.DataFrame(all_sites)
    s3, bucket = create_client()
    hourly, grid = match_imerg(hourly, sites, s3, bucket)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    hourly.to_csv(args.output_dir / "hourly_matches.csv", index=False)
    pd.DataFrame(all_files).to_csv(args.output_dir / "disdrometer_files.csv", index=False)
    grid.to_csv(args.output_dir / "nearest_grid_points.csv", index=False)
    write_reports(hourly, sites, args.output_dir, args.orography_file)
    LOGGER.info("Hourly Parsivel status: %s", hourly.parsivel_status.value_counts().to_dict())
    LOGGER.info("IMERG status: %s", hourly.imerg_status.value_counts().to_dict())
    LOGGER.info("Saved results to %s", args.output_dir)


if __name__ == "__main__":
    main()
