"""Connect hourly cold-cloud hulls and identify track and event relationships."""

# Modified ATRACKCS implementation, documented 2026-12-01; see NOTICE.md.

import os
import pickle

import geopandas as gpd
import networkx as nx
import numpy as np
import pandas as pd
import tqdm

from .identify import _validate_cloud_polygons_4326


TRACKING_OUTPUT_SCHEMA = 1
EQUAL_AREA_CRS = "EPSG:6933"


def _validate_lineage_relations(sup, G, node_to_track, track_to_parent_track,
                               valid_tracks, duration_threshold):
    """Validate splits and merges among retained tracks and assign network IDs."""
    valid_nodes = [
        node for node in G.nodes()
        if node_to_track[node] in valid_tracks
    ]
    G_valid = G.subgraph(valid_nodes).copy()

    valid_track_to_parent = {
        child: parent
        for child, parent in track_to_parent_track.items()
        if child in valid_tracks and parent in valid_tracks
    }

    valid_sup = sup[sup['node_id'].isin(valid_nodes)][
        ['node_id', 'time']
    ].copy()
    valid_sup['_track_id'] = valid_sup['node_id'].map(node_to_track)
    valid_sup['_time'] = pd.to_datetime(valid_sup['time'])

    track_starts = valid_sup.groupby('_track_id')['_time'].min().to_dict()
    track_ends = valid_sup.groupby('_track_id')['_time'].max().to_dict()

    # A split marks the first child record and the preceding parent record.
    parent_exact_split_times = {}
    child_exact_birth_times = {}
    for child_track, parent_track in valid_track_to_parent.items():
        child_start = track_starts.get(child_track)
        if child_start is None or pd.isna(child_start):
            continue
        parent_exact_split_times.setdefault(parent_track, set()).add(
            child_start - pd.Timedelta(hours=1)
        )
        child_exact_birth_times.setdefault(child_track, set()).add(child_start)

    node_merged_from = {}
    valid_merge_track_edges = set()
    rejected_merge_sources = 0

    for node in G_valid.nodes():
        current_track = node_to_track[node]
        current_time = pd.Timestamp(G_valid.nodes[node]['time'])
        in_edges = list(G_valid.in_edges(node))

        valid_sources = []
        if len(in_edges) > 1:
            source_tracks = sorted({
                node_to_track[source_node]
                for source_node, _ in in_edges
                if node_to_track[source_node] != current_track
            })

            for source_track in source_tracks:
                source_start = track_starts.get(source_track)
                source_end = track_ends.get(source_track)
                if source_start is None or source_end is None:
                    rejected_merge_sources += 1
                    continue

                pre_merge_duration = round(
                    (current_time - source_start).total_seconds() / 3600.0
                ) + 1
                source_is_dead = source_end < current_time

                if (pre_merge_duration >= duration_threshold
                        and source_is_dead):
                    valid_sources.append(source_track)
                    valid_merge_track_edges.add(
                        (source_track, current_track)
                    )
                else:
                    rejected_merge_sources += 1

        node_merged_from[node] = (
            ",".join(map(str, valid_sources))
            if valid_sources else "None"
        )

    node_events = {}
    for node in G_valid.nodes():
        current_track = node_to_track[node]
        current_time = pd.Timestamp(G_valid.nodes[node]['time'])
        has_merge = node_merged_from[node] != "None"
        is_mother_splitting = (
            current_track in parent_exact_split_times
            and current_time in parent_exact_split_times[current_track]
        )
        is_child_born_from_split = (
            current_track in child_exact_birth_times
            and current_time in child_exact_birth_times[current_track]
        )
        has_split = is_mother_splitting or is_child_born_from_split

        if has_merge and has_split:
            node_events[node] = 'split_and_merge'
        elif has_merge:
            node_events[node] = 'merge'
        elif has_split:
            node_events[node] = 'split'
        else:
            node_events[node] = 'none'

    # Each network is a connected component of the valid split and merge relations.
    lineage_graph = nx.Graph()
    lineage_graph.add_nodes_from(valid_tracks)
    lineage_graph.add_edges_from(
        (child, parent)
        for child, parent in valid_track_to_parent.items()
    )
    lineage_graph.add_edges_from(valid_merge_track_edges)

    components = list(nx.connected_components(lineage_graph))
    components.sort(
        key=lambda component: min(track_starts[track] for track in component)
    )

    track_to_network = {}
    for network_id, component in enumerate(components, start=1):
        for track in component:
            track_to_network[track] = network_id

    node_to_network = {
        node: track_to_network[node_to_track[node]]
        for node in valid_nodes
    }

    relation_counts = {
        'valid_split_relations': len(valid_track_to_parent),
        'valid_merge_relations': len(valid_merge_track_edges),
        'rejected_merge_sources': rejected_merge_sources,
        'final_networks': len(components),
    }

    return (
        valid_track_to_parent,
        node_to_network,
        node_merged_from,
        node_events,
        relation_counts,
    )


def finder_msc(pathResults, config):
    """Track cloud hulls from the hourly identification output."""
    threshold_overlapping_percentage = config.THRESHOLD_OVERLAPPING_PERCENTAGE

    pickle_file = os.path.join(pathResults, "polygons_cores.pkl")
    if not os.path.exists(pickle_file):
        raise FileNotFoundError(f"Required identification result not found: {pickle_file}")

    with open(pickle_file, 'rb') as f:
        data = pickle.load(f)

    if not isinstance(data, (list, tuple)):
        raise ValueError("polygons_cores.pkl must contain a list of hourly GeoDataFrames.")
    frames = [frame for frame in data if frame is not None and not frame.empty]
    if not frames:
        return None
    sup = pd.concat(frames, ignore_index=True)
    sup['node_id'] = sup.index
    if sup.crs is None:
        raise ValueError("Cloud polygons have no CRS; expected EPSG:4326.")
    sup['time'] = pd.to_datetime(sup['time'], errors='raise')
    if sup['time'].isna().any():
        raise ValueError("Cloud objects contain a missing observation time.")
    geographic = sup.to_crs("EPSG:4326")
    _validate_cloud_polygons_4326(geographic, "tracking input")
    object_keys = pd.DataFrame({"time": sup['time'], "geometry": geographic.geometry.to_wkb()})
    if object_keys.duplicated().any():
        raise ValueError("Duplicate hourly cloud objects found; check repeated input files.")
    sup = sup.to_crs(EQUAL_AREA_CRS)
    sup['area_geom'] = sup.geometry.area
    if not np.isfinite(sup['area_geom']).all() or not sup['area_geom'].gt(0).all():
        raise ValueError("Projected cloud area is non-positive or NaN/Inf.")

    unique_times = sorted(sup['time'].unique())
    G = nx.DiGraph()

    for _, row in sup.iterrows():
        G.add_node(row['node_id'], time=row['time'], area=row['area_geom'])

    print("[1/4] Building a spatiotemporal directed graph and calculating convex hull overlap areas")
    consecutive_pairs = zip(unique_times, unique_times[1:])
    for t_current, t_next in tqdm.tqdm(
        consecutive_pairs, total=len(unique_times) - 1, desc="Building graph"
    ):
        # Never link clouds across missing hours.
        if pd.Timestamp(t_next) - pd.Timestamp(t_current) != pd.Timedelta(hours=1):
            continue

        gdf_t = sup[sup['time'] == t_current]
        gdf_t1 = sup[sup['time'] == t_next]

        intersect = gpd.overlay(gdf_t, gdf_t1, how='intersection', keep_geom_type=False)
        if intersect.empty:
            continue

        intersect['intersect_area'] = intersect.geometry.area
        intersect['min_area'] = intersect[['area_geom_1', 'area_geom_2']].min(axis=1)
        intersect['overlap_pct'] = (intersect['intersect_area'] / intersect['min_area']) * 100

        valid_edges = intersect[intersect['overlap_pct'] >= threshold_overlapping_percentage]
        for _, row in valid_edges.iterrows():
            G.add_edge(int(row['node_id_1']), int(row['node_id_2']), weight=float(row['intersect_area']))

    print("[2/4] Assigning track IDs")
    track_counter = 1
    node_to_track = {}
    node_to_parent_node = {}

    sorted_nodes = sorted(G.nodes(data=True), key=lambda x: x[1]['time'])
    for node, data in sorted_nodes:
        in_edges = list(G.in_edges(node, data=True))
        if len(in_edges) == 0:
            node_to_track[node] = track_counter
            track_counter += 1
        else:
            best_in_edge = max(in_edges, key=lambda x: x[2]['weight'])
            parent_node = best_in_edge[0]

            parent_out_edges = list(G.out_edges(parent_node, data=True))
            best_out_edge = max(parent_out_edges, key=lambda x: x[2]['weight'])

            if best_out_edge[1] == node:
                node_to_track[node] = node_to_track[parent_node]
            else:
                node_to_track[node] = track_counter
                node_to_parent_node[node] = parent_node
                track_counter += 1

    track_to_parent_track = {}
    for n, p_n in node_to_parent_node.items():
        child_track = node_to_track[n]
        parent_track = node_to_track[p_n]
        track_to_parent_track[child_track] = parent_track

    print("[3/4] Filtering tracks by hourly record count")
    sup['temp_track'] = sup['node_id'].map(node_to_track)
    track_durations = sup.groupby('temp_track')['time'].nunique()
    valid_tracks = set(track_durations[track_durations >= config.DURATION].index)

    print("[4/4] Validating split and merge relationships")
    (
        valid_track_to_parent,
        node_to_network,
        node_merged_from,
        node_events,
        relation_counts,
    ) = _validate_lineage_relations(
        sup=sup,
        G=G,
        node_to_track=node_to_track,
        track_to_parent_track=track_to_parent_track,
        valid_tracks=valid_tracks,
        duration_threshold=config.DURATION,
    )

    print(
        f"Found {relation_counts['valid_split_relations']} valid split relationships and "
        f"{relation_counts['valid_merge_relations']} valid merge relationships. "
        f"Excluded {relation_counts['rejected_merge_sources']} merge sources and "
        f"identified {relation_counts['final_networks']} track networks."
    )

    sup['track_id'] = sup['node_id'].map(node_to_track)
    sup['parent_track_id'] = sup['track_id'].map(lambda x: valid_track_to_parent.get(x, 0)).astype(int)
    sup['network_id'] = sup['node_id'].map(node_to_network).fillna(0).astype(int)
    sup['merged_from_tracks'] = sup['node_id'].map(node_merged_from).fillna('None')
    sup['event_type'] = sup['node_id'].map(node_events).fillna('none')

    final_sup = sup[sup['track_id'].isin(valid_tracks)].copy()
    final_sup = final_sup.to_crs(4326)
    final_sup["id_gdf"] = final_sup.index

    print(f"Tracking complete. Retained {len(valid_tracks)} valid tracks.")
    return final_sup
