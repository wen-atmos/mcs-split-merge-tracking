"""Run the tracker on the bundled hourly NetCDF files."""

import sys
from pathlib import Path


if __name__ == "__main__":
    test_dir = Path(__file__).resolve().parent
    sys.path.insert(0, str(test_dir.parent))

    from atrackcs import ATRACKCSConfig, finder_msc, read_identify_mcs_parallel, resume_track

    input_dir = test_dir / "data"
    output_dir = test_dir / "output"
    config = ATRACKCSConfig()
    read_identify_mcs_parallel(input_dir, output_dir, config)
    tracks = finder_msc(output_dir, config)
    resume_track(tracks, output_dir, config)
