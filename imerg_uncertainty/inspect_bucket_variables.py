#!/usr/bin/env python3
"""Inventory variable metadata in the 2025 daily IMERG bucket files.

Run from any directory with the project's S3 credentials in s3_credentials.py:
    conda run -n model_eval python /home/cloud-user/codes/IMERG/imerg_uncertainty/inspect_bucket_variables.py

Only keys matching IMERG_daily_2025-MM-DD.nc are downloaded. Files with
identical variable metadata are grouped in the output.
"""

import io
import re
import sys
from collections import defaultdict
from pathlib import Path

import boto3
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from s3_credentials import S3_ACCESS_KEY, S3_BUCKET_NAME, S3_ENDPOINT_URL, S3_SECRET_ACCESS_KEY


YEAR = 2025
KEY_PATTERN = re.compile(r"(?:^|/)IMERG_daily_2025-\d{2}-\d{2}\.nc$")


def variable_summary(dataset):
    """Return a hashable summary without loading the variables' data."""
    return tuple(
        (
            name,
            "coordinate" if name in dataset.coords else "data variable",
            tuple(variable.dims),
            str(variable.dtype),
            tuple(sorted((key, repr(value)) for key, value in variable.attrs.items())),
        )
        for name, variable in sorted(dataset.variables.items())
    )


def main():
    s3 = boto3.client(
        "s3",
        endpoint_url=S3_ENDPOINT_URL,
        aws_access_key_id=S3_ACCESS_KEY,
        aws_secret_access_key=S3_SECRET_ACCESS_KEY,
    )
    paginator = s3.get_paginator("list_objects_v2")
    keys = sorted(
        item["Key"]
        for page in paginator.paginate(Bucket=S3_BUCKET_NAME)
        for item in page.get("Contents", [])
        if KEY_PATTERN.search(item["Key"])
    )
    if not keys:
        raise FileNotFoundError(f"No {YEAR} daily IMERG files in bucket {S3_BUCKET_NAME}")

    schemas = defaultdict(list)
    for index, key in enumerate(keys, 1):
        response = s3.get_object(Bucket=S3_BUCKET_NAME, Key=key)
        with response["Body"] as body:
            raw = body.read()
        with xr.open_dataset(io.BytesIO(raw), engine="h5netcdf") as dataset:
            schemas[variable_summary(dataset)].append(key)
        if index % 25 == 0 or index == len(keys):
            print(f"Inspected {index}/{len(keys)} files", flush=True)

    print(f"\nBucket: {S3_BUCKET_NAME}; year: {YEAR}; files: {len(keys)}")
    for number, (schema, matching_keys) in enumerate(schemas.items(), 1):
        print(f"\nSchema {number}: {len(matching_keys)} file(s)")
        print(f"  First: {matching_keys[0]}")
        print(f"  Last:  {matching_keys[-1]}")
        if len(schemas) > 1:
            for key in matching_keys:
                print(f"    {key}")
        for name, kind, dims, dtype, attrs in schema:
            print(f"  {name} [{kind}]: dimensions={dims}, dtype={dtype}")
            for attr, value in attrs:
                print(f"    {attr}: {value}")


if __name__ == "__main__":
    main()
