"""Identify hourly cold-cloud hulls and extract their brightness temperature features."""

# Modified ATRACKCS implementation, documented 2026-12-01; see NOTICE.md.

import glob
import multiprocessing
import os
import pickle
import tempfile
import time
import warnings

import geopandas as gpd
import numpy as np
import pandas as pd
import psutil
import rioxarray  # Registers the .rio accessor.
import shapely
import xarray as xr
from joblib import Parallel, delayed
from pyproj import Geod
from scipy import ndimage
from shapely.geometry import MultiPoint
from shapely.wkt import loads


WGS84_GEOD = Geod(ellps="WGS84")
IDENTIFICATION_OUTPUT_SCHEMA = 1

try:
    multiprocessing.set_start_method('fork', force=True)
except Exception:
    pass

warnings.filterwarnings("ignore", category=DeprecationWarning)
warnings.filterwarnings("ignore", category=RuntimeWarning, message=".*CFTimeIndex.*")


def print_memory_usage(tag=""):
    """Print current memory usage."""
    process = psutil.Process(os.getpid())
    mem_MB = process.memory_info().rss / 1024 ** 2
    print(f"[{tag}] Memory usage: {mem_MB:.2f} MB")


def polygon_identify(data_id, variable):
    """Build a convex hull from each eight-connected region of a binary mask."""
    if data_id[variable].dtype.kind in 'iu':
        data_id[variable] = data_id[variable].astype(float)

    structure = ndimage.generate_binary_structure(2, 2)

    for step in data_id.time:
        blob_arr = data_id[variable].sel(time=step).values
        blobs, num_blobs = ndimage.label(blob_arr, structure=structure)

        if num_blobs == 0:
            data_id[variable].loc[dict(time=step)] = np.nan
            continue

        # Extract boundaries of each blob (distance = 1 from background)
        distance = ndimage.distance_transform_edt(blobs)
        distance[distance != 1] = 0
        blobs[distance == 0] = 0

        blobs = blobs.astype(float)
        blobs[blobs == 0] = np.nan
        data_id[variable].loc[dict(time=step)] = blobs

    df = data_id.to_dataframe().reset_index().dropna()
    if df.empty:
        return gpd.GeoDataFrame(
            columns=['time', variable, 'geometry'], geometry='geometry', crs=4326
        )

    gdf = gpd.GeoDataFrame(
        df[["time", variable]], geometry=gpd.points_from_xy(df.lon, df.lat)
    )
    gdf['geo'] = gdf.geometry.apply(lambda x: x.coords[0])

    # Group points by time and blob label, then compute convex hull
    df_grouped = (
        gdf.groupby(by=["time", variable])['geo']
        .apply(lambda x: MultiPoint(sorted(x.tolist())))
        .reset_index()
    )
    df_grouped["geometry"] = df_grouped["geo"].apply(
        lambda x: loads(x.convex_hull.wkt)
    )
    df_grouped.drop(columns=['geo'], inplace=True)

    gdf_final = gpd.GeoDataFrame(df_grouped, geometry='geometry', crs=4326)
    gdf_final = gdf_final.loc[gdf_final.geometry.geom_type == 'Polygon']

    return gdf_final


def zero_edges(da):
    """Set boundary pixels to zero to avoid edge artifacts."""
    try:
        if da['Tb'].dtype.kind in 'iu':
            da['Tb'] = da['Tb'].astype(float)
        da['Tb'].loc[:, da.lat[0], :] = 0.0
        da['Tb'].loc[:, da.lat[-1], :] = 0.0
        da['Tb'].loc[:, :, da.lon[0]] = 0.0
        da['Tb'].loc[:, :, da.lon[-1]] = 0.0
    except Exception:
        pass
    return da


def _geodesic_area_km2(geometry):
    """Return absolute polygon area on the WGS84 ellipsoid in km²."""
    if geometry is None or geometry.is_empty:
        return np.nan
    area_m2, _ = WGS84_GEOD.geometry_area_perimeter(geometry)
    return abs(area_m2) / 1e6


def _validate_cloud_polygons_4326(gdf, context="cloud polygons"):
    """Reject corrupt geometries explicitly; never silently repair/drop them."""
    if gdf.empty:
        return
    geometries = gdf.geometry
    invalid = geometries.isna() | geometries.is_empty | ~geometries.is_valid
    if invalid.any():
        raise ValueError(f"{context}: invalid/empty geometry at rows {list(gdf.index[invalid][:5])}")
    if not geometries.geom_type.isin(["Polygon", "MultiPolygon"]).all():
        raise ValueError(f"{context}: non-polygon geometry found.")
    coords = shapely.get_coordinates(geometries.to_numpy())
    if (not np.isfinite(coords).all() or (np.abs(coords[:, 0]) > 180).any()
            or (np.abs(coords[:, 1]) > 90).any()):
        raise ValueError(f"{context}: NaN/Inf or out-of-range WGS84 longitude/latitude.")


def _equal_area_centroids_4326(gdf):
    """Compute hull centroids in EPSG:6933 and return them in longitude/latitude."""
    if gdf.crs is None:
        raise ValueError("Cloud polygons have no CRS; cannot compute centroids.")
    source = gdf.to_crs("EPSG:4326")
    _validate_cloud_polygons_4326(source, "centroid input")
    centers = source.geometry.to_crs("EPSG:6933").centroid.to_crs("EPSG:4326")
    if not np.isfinite(np.column_stack([centers.x, centers.y])).all():
        raise ValueError("Equal-area centroid conversion produced NaN/Inf coordinates.")
    return centers


def drop_small_areas(gdf_tb, area_Tb):
    """Keep hulls with a WGS84 geodesic area of at least area_Tb km²."""
    if gdf_tb.empty:
        return gdf_tb

    if gdf_tb.crs is None:
        raise ValueError("Cloud polygons have no CRS; expected EPSG:4326.")

    out = gdf_tb.to_crs("EPSG:4326").copy()
    _validate_cloud_polygons_4326(out, "area-filter input")
    exact_area = out.geometry.apply(_geodesic_area_km2)
    if not np.isfinite(exact_area.to_numpy()).all():
        raise ValueError("WGS84 area calculation produced NaN/Inf.")

    keep = exact_area.notna() & exact_area.ge(float(area_Tb))
    out = out.loc[keep].copy()
    out["area_tb"] = exact_area.loc[keep].astype(float)
    return out


def clip_tb_features(sup, ds_tb):
    """Extract descriptive Tb statistics from valid pixels inside each hull."""
    if sup.empty:
        return sup

    date = sup['time'].unique().astype(str)
    if 'time' in ds_tb.dims:
        try:
            ds_tb = ds_tb.sel(time=date[0])
        except KeyError:
            pass

    ds_tb = ds_tb.rio.write_crs(4326).rename({"lat": "y", "lon": "x"})

    geometries = sup.geometry
    sup['mean_tb'] = np.nan
    sup['min_tb'] = np.nan
    sup['max_tb'] = np.nan
    tb_percentiles = [1, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 95, 99]
    for percentile in tb_percentiles:
        sup[f'p{percentile}_tb'] = np.nan

    for index_t in sup.index:
        _polygon = geometries.loc[index_t]
        coords = np.dstack((_polygon.exterior.coords.xy[0], _polygon.exterior.xy[1]))
        geom = [{'type': 'Polygon', 'coordinates': [coords[0]]}]

        try:
            blob_clipped_tb = ds_tb.rio.clip(geom, geometries.crs, drop=False)
            if not blob_clipped_tb.isnull().all():
                tb_values = np.asarray(blob_clipped_tb.values, dtype=float)
                tb_values = tb_values[np.isfinite(tb_values)]
                if tb_values.size > 0:
                    sup.loc[index_t, "mean_tb"] = round(float(np.nanmean(tb_values)), 2)
                    sup.loc[index_t, "min_tb"] = round(float(np.nanmin(tb_values)), 2)
                    sup.loc[index_t, "max_tb"] = round(float(np.nanmax(tb_values)), 2)
                    for percentile in tb_percentiles:
                        sup.loc[index_t, f"p{percentile}_tb"] = round(
                            float(np.nanpercentile(tb_values, percentile)), 2
                        )
        except Exception as error:
            raise RuntimeError(f"Tb feature extraction failed for object {index_t}") from error

    return sup


def identify_mcs(ds_tb, Tb, area_Tb):
    """Identify cold-cloud hulls and compute their area, Tb statistics, and centroids."""
    mask_tb = (ds_tb <= Tb).astype(float)
    datax = mask_tb.to_dataset(name="Tb").rio.write_crs(4326)
    datax = zero_edges(datax)

    gdf_tb = polygon_identify(datax, "Tb")
    if gdf_tb.empty:
        return gdf_tb

    gdf_tb = drop_small_areas(gdf_tb, area_Tb).reset_index(drop=True)
    if gdf_tb.empty:
        return gdf_tb

    gdf_tb = clip_tb_features(gdf_tb, ds_tb)
    gdf_tb["centroids"] = _equal_area_centroids_4326(gdf_tb)
    gdf_tb.reset_index(inplace=True, drop=True)

    return gdf_tb


def _align_hourly_time(ds_tb, filename):
    """Use the filename for FY-2C originals; otherwise use the time coordinate."""
    if filename.startswith("FY2C_TBB_IR1_OTG_") and filename.endswith("_original.nc4"):
        parts = filename.split("_")
        if len(parts) >= 6:
            try:
                scan_time = pd.to_datetime(parts[4] + parts[5], format="%Y%m%d%H%M")
                target_time = scan_time.ceil("h")
                aligned = ds_tb.assign_coords(time=[target_time])
                if scan_time.minute != 0:
                    print(f"Aligned FY-2C scan time for {filename} to {target_time.strftime('%Y-%m-%d %H:%M')}")
                return aligned
            except Exception:
                pass
    return ds_tb.resample(time="1h").nearest(tolerance="1h")


def process_one_tb(file_tb, config):
    """Process a single hourly Tb file on its native grid."""
    source_dataset = None
    try:
        source_dataset = xr.open_dataset(file_tb)
        ds_t = source_dataset['Tb']
        lat_name = next(dim for dim in ds_t.dims if 'lat' in dim.lower())
        lon_name = next(dim for dim in ds_t.dims if 'lon' in dim.lower())
        ds_t = ds_t.rename({lat_name: 'lat', lon_name: 'lon'})
        if ds_t.sizes.get("time", 0) != 1:
            raise ValueError("Each hourly Tb file must contain exactly one time record.")

        ds_t2 = _align_hourly_time(ds_t, os.path.basename(file_tb))

        if ds_t2.isnull().all() and not ds_t.isel(time=0).isnull().all():
            ds_t2 = ds_t.assign_coords(time=[ds_t.time.values[0]])

        if config.UTC_LOCAL_HOUR != 0:
            ds_t2 = ds_t2.assign_coords(
                time=ds_t2.time - pd.Timedelta(hours=config.UTC_LOCAL_HOUR)
            )
        t0 = ds_t2.time.values[0]
        ds_t_final = ds_t2.rio.write_crs(4326)
        ds_t_final.attrs['crs'] = ds_t_final.rio.crs

        gdf = identify_mcs(ds_t_final, config.TB_VALUE, config.AREA_VALUE)
        # Also record the target time for hours without a retained cloud.
        gdf.attrs['atrackcs_target_time'] = pd.Timestamp(t0).isoformat()
        return gdf
    except Exception as e:
        raise RuntimeError(f"Failed to process hourly Tb file {file_tb}: {e}") from e
    finally:
        if source_dataset is not None:
            source_dataset.close()


def read_identify_mcs_parallel(pathTb, pathResults, config):
    """Process hourly Tb in parallel and atomically save the resulting frames."""
    files_tb = sorted(glob.glob(os.path.join(pathTb, '*.nc*')))
    print(f"Number of Tb files found: {len(files_tb)}")

    if not files_tb:
        raise FileNotFoundError(f"No Tb NetCDF files found in {pathTb}.")

    print_memory_usage("After data setup")
    start_time = time.time()
    max_workers = getattr(config, "N_JOBS", -1)

    results = Parallel(n_jobs=max_workers, verbose=0)(
        delayed(process_one_tb)(f, config) for f in files_tb
    )
    target_times = [frame.attrs.get('atrackcs_target_time') for frame in results]
    known_times = [value for value in target_times if value is not None]
    if len(set(known_times)) != len(known_times):
        duplicates = pd.Series(known_times)[pd.Series(known_times).duplicated()].unique()
        raise ValueError(f"Multiple Tb files map to the same target hour: {duplicates[:5].tolist()}")

    end_time = time.time()
    print(f"Storms identification process completed in {end_time - start_time:.1f} seconds")

    output_pickle = os.path.join(pathResults, "polygons_cores.pkl")
    os.makedirs(pathResults, exist_ok=True)
    temporary_file = None
    try:
        with tempfile.NamedTemporaryFile(mode="wb", dir=pathResults,
                                         prefix=".polygons_cores_", suffix=".tmp",
                                         delete=False) as f:
            temporary_file = f.name
            pickle.dump(results, f)
        os.replace(temporary_file, output_pickle)
        temporary_file = None
    finally:
        if temporary_file is not None and os.path.isfile(temporary_file):
            os.unlink(temporary_file)

    print(f"Saved polygons to {output_pickle}")
    print_memory_usage("All done")
    return output_pickle
