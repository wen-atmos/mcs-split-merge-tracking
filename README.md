# Directed-graph tracking of MCS splits and mergers

This research implementation adapts ATRACKCS to identify hourly cold-cloud objects and track their continuations, splits, and mergers. Detection and tracking use infrared brightness temperature (Tb) as their sole meteorological input.

## Quick start

Run the commands from the repository root using Python 3.11 (the tested version).

**Linux (Bash)**

```bash
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

**Windows (PowerShell)**

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
```

Place your hourly NetCDF files directly inside `input/` at the repository root, then run `python script.py`. The script writes results to `output/`.

To use different locations, set `INPUT_DIR` and `OUTPUT_DIR` at the top of `script.py`.

Each input file must contain a single time record of a variable named `Tb` in kelvins, on a geographic grid with one-dimensional latitude and longitude coordinates in degrees. Use one file per target hour and set its decoded time coordinate to the intended hour. The code also recognizes filenames of the form `FY2C_TBB_IR1_OTG_YYYYMMDD_HHMM_original.nc4` and rounds their scan times up to the next whole hour when needed. Missing hours are not bridged.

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

## Synthetic example

Run `python tests/test.py` from the repository root, or `python test.py` from inside `tests/`. The example runner reads the bundled files from `tests/data/` and writes results to `tests/output/`.

The nine hourly NetCDF files in `tests/data/` cover 00:00–08:00 on 1 July 2020. The idealized infrared brightness-temperature field contains two moving cold cores with spatial temperature gradients. The cloud joining them warms above the default 215 K threshold at 03:00 and cools below it again at 06:00. With the default settings, the tracker records one split and one merger in a network of two tracks.

In the CSV, the child track's first row at 03:00 has a `parent_track_id`. The merger target at 06:00 lists the child in `merged_from_tracks`.

## Citation and license

**Upstream software citation**

Ramírez-Cardona, Á., Robledo, V., Rendón, Á.M., Henao, J.J., Hernández, K.S., Gómez-Ríos, S., Mejía, J.F., 2022. Algorithm for Tracking Convective Systems (ATRACKCS) (v1.0). Zenodo. [https://doi.org/10.5281/zenodo.7025990](https://doi.org/10.5281/zenodo.7025990)

This modified version of ATRACKCS is licensed under the [GNU General Public License](LICENSE), version 3 or any later version. See [NOTICE.md](NOTICE.md) for upstream attribution and the dated description of modifications.
