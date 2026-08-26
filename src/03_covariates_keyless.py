"""
Step 3 (KEYLESS) — Extract covariates from Planetary Computer, aggregated to
the grid cells. No credentials required.

  elevation              cop-dem-glo-30    mean elevation (m)
  landcover_forest_frac  esa-worldcover    fraction of cell = tree cover (class 10)
  tmean, precip          daymet-annual-na  mean-annual T ((tmin+tmax)/2), precip
  vpd                    terraclimate      mean vapour-pressure deficit (kPa)

NOT available keyless on MPC -> left as NaN, documented in README:
  population (GHS-POP), nightlights (VIIRS DNB), road_density (GRIP4),
  wui_frac (Global WUI 2020), lightning (Vaisala NALDN).

Output: data/covariates.csv  (one row per cell)
"""
import os
import sys

# Robust HTTP range-reads for signed COGs (retry on transient blob errors).
os.environ.setdefault("GDAL_HTTP_MAX_RETRY", "5")
os.environ.setdefault("GDAL_HTTP_RETRY_DELAY", "2")
os.environ.setdefault("GDAL_DISABLE_READDIR_ON_OPEN", "EMPTY_DIR")
os.environ.setdefault("CPL_VSIL_CURL_ALLOWED_EXTENSIONS", ".tif")

import numpy as np
import pandas as pd
import geopandas as gpd
import planetary_computer
import pystac_client
import odc.stac
from rasterio.features import rasterize

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import config as C

STAC_URL = "https://planetarycomputer.microsoft.com/api/stac/v1"


def _catalog():
    return pystac_client.Client.open(STAC_URL, modifier=planetary_computer.sign_inplace)


def _bbox():
    lat_pad = C.BUFFER_KM / 111.32 + 0.3
    return [C.LON_MIN - 0.3, C.BORDER_LAT - lat_pad, C.LON_MAX + 0.3, C.BORDER_LAT + lat_pad]


def _cellid_raster(grid, like):
    return rasterize(
        ((g, int(c)) for g, c in zip(grid.geometry, grid.cell_id)),
        out_shape=like.odc.geobox.shape, transform=like.odc.geobox.transform,
        fill=-1, dtype="int32",
    )


def _zonal_mean(values, cellid, ncells, valid_mask=None):
    valid = cellid >= 0
    if valid_mask is not None:
        valid &= valid_mask
    valid &= np.isfinite(values)
    ids = cellid[valid]
    v = values[valid].astype(np.float64)
    n = np.bincount(ids, minlength=ncells)
    s = np.bincount(ids, weights=v, minlength=ncells)
    return np.divide(s, n, out=np.full(ncells, np.nan), where=n > 0)


def main():
    grid = gpd.read_file(C.GRID_FILE).to_crs(C.ALBERS_CRS)
    ncells = int(grid.cell_id.max()) + 1
    bbox = _bbox()
    cat = _catalog()
    out = pd.DataFrame({"cell_id": np.arange(ncells)})
    cellid = None

    # --- Elevation (Copernicus GLO-30 DEM) ---
    items = cat.search(collections=["cop-dem-glo-30"], bbox=bbox).item_collection()
    dem = odc.stac.load(items, bands=["data"], bbox=bbox, crs=C.ALBERS_CRS,
                        resolution=250, chunks={}).median("time")
    arr = dem["data"].compute().values
    cellid = _cellid_raster(grid, dem)
    out["elevation"] = _zonal_mean(arr, cellid, ncells)
    print(f"  elevation done (mean {np.nanmean(out.elevation):.0f} m)")

    # --- Land cover forest fraction (ESA WorldCover, class 10 = tree cover) ---
    items = cat.search(collections=["esa-worldcover"], bbox=bbox).item_collection()
    wc = odc.stac.load(items, bands=["map"], bbox=bbox, crs=C.ALBERS_CRS,
                       resolution=100, chunks={}).isel(time=0)
    m = wc["map"].compute().values
    cid_wc = _cellid_raster(grid, wc)
    out["landcover_forest_frac"] = _zonal_mean((m == 10).astype(float), cid_wc, ncells)
    print(f"  forest frac done (mean {np.nanmean(out.landcover_forest_frac):.3f})")

    # --- Climate (Daymet annual, North America) averaged over the window ---
    items = cat.search(collections=["daymet-annual-na"], bbox=bbox,
                       datetime=f"{C.START_YEAR}-01-01/{C.END_YEAR}-12-31").item_collection()
    dm = odc.stac.load(items, bands=["tmin", "tmax", "prcp"], bbox=bbox,
                       crs=C.ALBERS_CRS, resolution=1000, chunks={})
    tmean = ((dm["tmin"] + dm["tmax"]) / 2).mean("time").compute().values
    precip = dm["prcp"].mean("time").compute().values
    cid_dm = _cellid_raster(grid, dm)
    out["tmean"] = _zonal_mean(tmean, cid_dm, ncells)
    out["precip"] = _zonal_mean(precip, cid_dm, ncells)
    print(f"  climate done (tmean {np.nanmean(out.tmean):.1f} C, precip {np.nanmean(out.precip):.0f})")

    # --- VPD (TerraClimate) averaged over the window ---
    try:
        items = cat.search(collections=["terraclimate"], bbox=bbox,
                           datetime=f"{C.START_YEAR}-01-01/{C.END_YEAR}-12-31").item_collection()
        tc = odc.stac.load(items, bands=["vpd"], bbox=bbox, crs=C.ALBERS_CRS,
                           resolution=4000, chunks={})
        vpd = tc["vpd"].mean("time").compute().values
        cid_tc = _cellid_raster(grid, tc)
        out["vpd"] = _zonal_mean(vpd, cid_tc, ncells)
        print(f"  vpd done (mean {np.nanmean(out.vpd):.2f})")
    except Exception as e:
        print(f"  vpd SKIPPED ({repr(e)[:120]}) -> NaN")
        out["vpd"] = np.nan

    # Not available keyless -> documented NaNs
    for col in ["population", "nightlights", "road_density", "wui_frac", "lightning"]:
        out[col] = np.nan

    out.to_csv(C.COVARIATES_FILE, index=False)
    print(f"Wrote {C.COVARIATES_FILE} ({len(out)} cells)")


if __name__ == "__main__":
    main()
