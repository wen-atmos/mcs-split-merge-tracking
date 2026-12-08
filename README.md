# Directed-graph tracking of MCS splits and mergers

This research implementation adapts ATRACKCS to identify hourly cold-cloud objects and track their continuations, splits, and mergers. Detection and tracking use infrared brightness temperature (Tb) as their sole meteorological input.

## Installation

Make sure Conda is available before creating the environment.

```sh
git clone https://github.com/wen-atmos/mcs-split-merge-tracking.git
cd mcs-split-merge-tracking
conda env create -f environment.yml
conda activate mcs-split-merge-tracking
```

The `conda env create` command uses [`environment.yml`](environment.yml) to install Python 3.11 and the dependencies listed in `requirements.txt`. If you already downloaded the repository, run the two Conda commands from its root.

## Verify the installation

After activating the environment, run the test script from the repository root.

```sh
python tests/test.py
```

The script reads the bundled NetCDF test data in `tests/data/` and writes the results to `tests/output/`. With the default settings, the output CSV should contain two tracks, one split, and one merger.

## Run the tracker

Create `scripts/input/` and put your hourly NetCDF files there. Run `python scripts/script.py` from the repository root. The script creates `scripts/output/` and writes the results there.

To use different locations, set `INPUT_DIR` and `OUTPUT_DIR` in [`scripts/script.py`](scripts/script.py).

Use one NetCDF file per hour. Each file must contain `Tb` in kelvins, one time record for that hour, and one-dimensional latitude and longitude coordinates in degrees.

## Tracking settings

Defaults are set in [`atrackcs/config.py`](atrackcs/config.py).

| Setting | Default | Purpose |
| --- | ---: | --- |
| `TB_VALUE` | 215 K | Select pixels with Tb at or below this threshold. |
| `AREA_VALUE` | 1,000 km² | Retain cloud convex hulls at or above this WGS84 area. |
| `THRESHOLD_OVERLAPPING_PERCENTAGE` | 40% | Link adjacent-hour hulls when the intersection covers at least this share of the smaller hull in an equal-area projection. |
| `DURATION` | 3 | Minimum number of consecutive hourly records in a retained track. |
| `N_JOBS` | −1 | Use all available CPUs for identification; use 1 to run with a single worker. |
| `UTC_LOCAL_HOUR` | 0 | Number of hours subtracted from the aligned timestamp. |

Cold pixels are grouped by eight-neighbor connectivity and represented by convex hulls. Among eligible links, two objects continue the same track when each ranks the other first by hull intersection area. The tracker then checks branch and merger relationships among retained tracks. Cloud Tb percentiles are computed from valid pixels within each hull without reapplying the 215 K identification threshold.

## Outputs and scope

- `polygons_cores.pkl`: hourly cloud hulls and Tb statistics. This is an internal Python pickle; only load files produced by a trusted run.
- `resume_DeepConvection_<first hour>_<last hour>.csv`: one row per retained hourly cloud object, with its hull and centroid (WKT, EPSG:4326), area in km², Tb statistics in K, track and relationship IDs, and motion fields. No new track CSV is written if there are no retained tracks.

In the CSV, `parent_track_id` identifies the parent track of a split branch, `merged_from_tracks` lists source tracks at a merger, and `event_type` can be `none`, `split`, `merge`, or `split_and_merge`. A `network_id` groups retained tracks connected by split **or** merger relations. It is not the split-origin MCS-family identifier used in the Southwest China study. Exported UUID-based identifiers can change between runs.

The code covers detection and tracking, not IMERG processing, the study's regional event selection and family counts, or manuscript figure generation. Raw satellite files are not tracked in Git.

## Citation and license

**Upstream software citation**

Ramírez-Cardona, Á., Robledo, V., Rendón, Á.M., Henao, J.J., Hernández, K.S., Gómez-Ríos, S., Mejía, J.F., 2022. Algorithm for Tracking Convective Systems (ATRACKCS) (v1.0). Zenodo. [https://doi.org/10.5281/zenodo.7025990](https://doi.org/10.5281/zenodo.7025990)

This modified version of ATRACKCS is licensed under the [GNU General Public License](LICENSE), version 3 or any later version. See [NOTICE.md](NOTICE.md) for upstream attribution and the dated description of modifications.
