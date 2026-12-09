#!/usr/bin/env python
"""Identify and track cloud objects from hourly brightness temperature NetCDF files."""

# Entry point for the modified ATRACKCS distribution; see NOTICE.md.

import os
import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
if not __package__:
    sys.path.insert(0, str(SCRIPT_DIR.parent))

# Limit numerical libraries to one thread per identification worker.
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

from atrackcs import (
    ATRACKCSConfig,
    features,
    finder_msc,
    identify,
    read_identify_mcs_parallel,
    resume_track,
    tracking,
)


# Set INPUT_DIR to the directory containing the hourly NetCDF files.
INPUT_DIR = SCRIPT_DIR / "input"
OUTPUT_DIR = SCRIPT_DIR / "output"


def run(input_dir, output_dir):
    output_schema_checks = (
        (identify, "IDENTIFICATION_OUTPUT_SCHEMA"),
        (tracking, "TRACKING_OUTPUT_SCHEMA"),
        (features, "FEATURES_OUTPUT_SCHEMA"),
    )
    for module, flag in output_schema_checks:
        if getattr(module, flag, None) != 1:
            raise RuntimeError(f"Incompatible ATRACKCS output schema in {module.__file__}")

    if not Path(input_dir).is_dir():
        raise FileNotFoundError(f"Could not find the brightness temperature input directory at {input_dir}")

    config = ATRACKCSConfig()
    read_identify_mcs_parallel(input_dir, output_dir, config)
    tracks = finder_msc(output_dir, config)
    summary = resume_track(tracks, output_dir, config)
    if summary is None:
        print("No valid tracks found.")
    else:
        count = summary.index.get_level_values("track_id").nunique()
        print(f"Exported {count} valid tracks.")


def main():
    run(INPUT_DIR, OUTPUT_DIR)


if __name__ == "__main__":
    main()
