# Upstream attribution and modifications

This repository adapts the Algorithm for TRACKing Convective Systems (ATRACKCS). It retains the upstream cold-cloud detection, convex-hull representation, and area-overlap tracking framework. The modified code is licensed under GPL-3.0-or-later. [LICENSE](LICENSE)

- The public upstream `v1.0` software archive was released in 2022 and lists Álvaro Ramírez-Cardona as the first author. [ATRACKCS v1.0 on Zenodo](https://doi.org/10.5281/zenodo.7025990)
- Original implementation and contributions are credited to the ATRACKCS authors and contributors. The v1.0 package lists Álvaro Ramírez Cardona as its author. The v1.0 feature module credits Álvaro Ramírez Cardona and Vanessa Robledo Delgado. [Package metadata](https://github.com/ATRACKCS/ATRACKCS/blob/v1.0/setup.py) · [Feature module](https://github.com/ATRACKCS/ATRACKCS/blob/v1.0/atrackcs/features.py)
- This project's license text matches the license file in ATRACKCS v1.0. [Project LICENSE](LICENSE) · [Upstream v1.0 LICENSE](https://github.com/ATRACKCS/ATRACKCS/blob/v1.0/LICENSE)

## Changes in this repository

Documented on 2026-12-01:

- `atrackcs/config.py`, `atrackcs/identify.py`: brightness-temperature-only detection, no precipitation classification, hourly NetCDF input, WGS84 hull area, geometric centroids, and Tb summaries; no polygons are produced for empty cold-cloud masks.
- `atrackcs/tracking.py`: directed-graph candidate matching, mutual maximum-intersection track continuation, and recording of split and merger relationships.
- `atrackcs/features.py`: track and cloud identifiers, motion calculation and CSV export.
- `scripts/scripts.py`, `atrackcs/__init__.py`: simplified entry point and package exports.
- `test/data/` contains the hourly synthetic data, and `test/test.py` runs the example.
