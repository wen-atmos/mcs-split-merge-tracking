"""Compute track motion and export cloud and lineage attributes."""

# ATRACKCS v1.0 feature module authors: Álvaro Ramírez Cardona and Vanessa Robledo Delgado.
# Modified ATRACKCS implementation, documented 2026-12-01; see NOTICE.md.

import os
import tempfile
import uuid

import numpy as np
import pandas as pd
from pyproj import Geod


WGS84_GEOD = Geod(ellps="WGS84")
FEATURES_OUTPUT_SCHEMA = 1


def _unique_ids(keys, length, prefix="", tail=False):
    """Generate short IDs that are unique within the mapping."""
    mapping = {}
    used = set()
    for key in keys:
        for _ in range(1000):
            raw = str(uuid.uuid4())
            value = prefix + (raw[-length:] if tail else raw[:length])
            if value not in used:
                mapping[key] = value
                used.add(value)
                break
        else:
            raise RuntimeError("Could not generate unique output IDs.")
    return mapping


def uv_to_degrees(U, V):
    return (90 - np.rad2deg(np.arctan2(V, U))) % 360


def distance_direction_Tracks(sup):
    """Compute only consecutive hourly motion, preserving input row identity.

    Direction is measured clockwise from north toward the previous centroid.
    The u/v values are normalized longitude/latitude differences.
    """
    if sup is None:
        raise ValueError("Tracking returned no table; motion cannot be calculated.")
    out = sup.copy()
    for column in ["distance_c", "direction", "u", "v"]:
        out[column] = np.nan
    if out.empty:
        return out
    required = {"track_id", "time", "centroids"}
    if not required.issubset(out.columns):
        raise ValueError(f"Motion input missing columns: {sorted(required-set(out.columns))}")
    if not out.index.is_unique or out.track_id.isna().any():
        raise ValueError("Motion requires unique row indices and non-null track IDs.")
    out["time"] = pd.to_datetime(out["time"], errors="raise")
    if out.time.isna().any():
        raise ValueError("Motion input contains a missing time.")
    ordered = out.sort_values(["track_id", "time"], kind="stable")
    intervals = ordered.groupby("track_id", sort=False).time.diff()
    bad = intervals.notna() & intervals.ne(pd.Timedelta(hours=1))
    if bad.any():
        example = ordered.loc[bad, ["track_id", "time"]].iloc[0].to_dict()
        raise ValueError(f"Duplicate or non-hourly track records; refusing motion across a gap: {example}")
    try:
        lon = np.asarray([point.x for point in ordered.centroids], dtype=float)
        lat = np.asarray([point.y for point in ordered.centroids], dtype=float)
    except (AttributeError, TypeError, ValueError) as error:
        raise ValueError("Motion requires non-empty Point centroids.") from error
    if (not np.isfinite(lon).all() or not np.isfinite(lat).all()
            or (np.abs(lon) > 180).any() or (np.abs(lat) > 90).any()):
        raise ValueError("Motion centroids contain invalid WGS84 coordinates.")
    positions = np.flatnonzero(intervals.notna().to_numpy())
    distance = np.full(len(ordered), np.nan)
    direction = np.full(len(ordered), np.nan)
    u = np.full(len(ordered), np.nan)
    v = np.full(len(ordered), np.nan)
    distance[positions] = WGS84_GEOD.inv(
        lon[positions-1], lat[positions-1], lon[positions], lat[positions]
    )[2] / 1000.0
    dx = lon[positions-1] - lon[positions]
    dy = lat[positions-1] - lat[positions]
    norm = np.hypot(dx, dy)
    moving = norm > 0
    moving_positions = positions[moving]
    u[moving_positions] = dx[moving] / norm[moving]
    v[moving_positions] = dy[moving] / norm[moving]
    direction[moving_positions] = np.round(
        uv_to_degrees(u[moving_positions], v[moving_positions]), 1
    ) % 360.0
    out.loc[ordered.index, ["distance_c", "direction", "u", "v"]] = np.column_stack(
        [distance, direction, u, v]
    )
    return out


def resume_track(sup, pathResults, config):
    """Export track records to CSV and return the table indexed by track and cloud ID."""
    if sup is None or sup.empty:
        return None
    reg_sup_res = (
        distance_direction_Tracks(sup)
        .set_index(["track_id", "id_gdf"])
        .sort_index()
        .reset_index()
    )

    all_tracks = set(reg_sup_res['track_id'].unique()).union(set(reg_sup_res['parent_track_id'].unique()))
    dic_replace_track = _unique_ids(sorted(t for t in all_tracks if t != 0), 13)
    dic_replace_track[0] = "None"

    unique_nets = reg_sup_res['network_id'].unique()
    dic_replace_net = _unique_ids(unique_nets, 8, prefix="NET_")

    reg_sup_res['network_id'] = reg_sup_res['network_id'].map(dic_replace_net)

    def replace_merged_list(val, mapping):
        if pd.isna(val) or val == "None" or val == "":
            return "None"
        try:
            parts = str(val).split(",")
            sources = [int(p.strip()) for p in parts if p.strip()]
            if any(source not in mapping or mapping[source] == "None" for source in sources):
                raise ValueError("Merge source is absent from the retained track map.")
            return ",".join(mapping[source] for source in sources) if sources else "None"
        except (TypeError, ValueError) as error:
            raise ValueError(f"Invalid merged_from_tracks value: {val!r}") from error

    reg_sup_res['merged_from_tracks'] = reg_sup_res['merged_from_tracks'].apply(lambda x: replace_merged_list(x, dic_replace_track))

    reg_sup_res['track_id'] = reg_sup_res['track_id'].map(dic_replace_track)
    reg_sup_res['parent_track_id'] = reg_sup_res['parent_track_id'].map(lambda x: dic_replace_track.get(x, "None"))

    unique_polys = reg_sup_res['id_gdf'].unique()
    dic_replace_poly = _unique_ids(unique_polys, 22, tail=True)
    reg_sup_res['id_gdf'] = reg_sup_res['id_gdf'].map(dic_replace_poly)

    cols_to_drop = ['Tb', 'u', 'v', 'node_id', 'area_geom', 'temp_track']
    reg_sup_res = reg_sup_res.drop(columns=cols_to_drop, errors='ignore')

    reg_sup = reg_sup_res.set_index(["track_id", "id_gdf"]).sort_index()
    count_df = reg_sup_res.groupby('track_id')['id_gdf'].count()
    sum_df = reg_sup_res.groupby('track_id')['distance_c'].sum()

    print("Estimating distance and duration of tracks...")
    output_track_ids = reg_sup.index.get_level_values("track_id")
    reg_sup["total_duration"] = output_track_ids.map(count_df).to_numpy(dtype=int)
    reg_sup["total_distance"] = output_track_ids.map(sum_df).to_numpy(dtype=float)

    reg_deep_convection = reg_sup[reg_sup['total_duration'] >= config.DURATION].copy()

    if reg_deep_convection.empty:
        return None

    reg_deep_convection['time'] = pd.to_datetime(reg_deep_convection['time'], format="%Y-%m-%d %H:%M:%S")
    track_times = reg_deep_convection.groupby(level="track_id")["time"]
    elapsed = track_times.transform("max") - track_times.transform("min")
    elapsed_hours = elapsed.dt.total_seconds() / 3600
    reg_deep_convection["mean_velocity"] = (
        reg_deep_convection["total_distance"] / elapsed_hours.where(elapsed_hours > 0)
    )

    sorttime_deep_convect = reg_deep_convection.reset_index().sort_values(
        ['track_id', 'time'], kind='stable'
    )

    sorttime_deep_convect.rename(columns={'id_gdf': 'polygon_id'}, inplace=True)

    desired_columns = [
        'network_id',
        'track_id',
        'polygon_id',
        'time', 'geometry', 'area_tb',
        'mean_tb', 'min_tb', 'max_tb',
        'p1_tb', 'p5_tb',
        'p10_tb', 'p20_tb', 'p30_tb', 'p40_tb', 'p50_tb',
        'p60_tb', 'p70_tb', 'p80_tb', 'p90_tb', 'p95_tb', 'p99_tb',
        'intersection_percentage',
        'parent_track_id',
        'merged_from_tracks',
        'event_type',
        'centroids', 'distance_c', 'direction',
        'total_duration', 'total_distance', 'mean_velocity',
    ]

    sorttime_deep_convect = sorttime_deep_convect[
        [column for column in desired_columns if column in sorttime_deep_convect.columns]
    ]

    temporary_file = None
    try:
        min_time = sorttime_deep_convect.time.min().strftime("%Y_%m_%d_%H")
        max_time = sorttime_deep_convect.time.max().strftime("%Y_%m_%d_%H")
        os.makedirs(pathResults, exist_ok=True)
        output_file = os.path.join(pathResults, f"resume_DeepConvection_{min_time}_{max_time}.csv")
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", newline="",
                                         prefix=".atrackcs_", suffix=".tmp",
                                         dir=pathResults, delete=False) as handle:
            temporary_file = handle.name
            sorttime_deep_convect.to_csv(handle, index=False)
        os.replace(temporary_file, output_file)
        temporary_file = None
        print(f"Saved results to {output_file}")
    except Exception as e:
        raise OSError(f"Could not save the CSV in {pathResults}. The month cannot be marked as complete.") from e
    finally:
        if temporary_file is not None and os.path.isfile(temporary_file):
            os.unlink(temporary_file)

    return sorttime_deep_convect.set_index(["track_id", "polygon_id"])
