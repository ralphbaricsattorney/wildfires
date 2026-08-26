"""
Step 2 (KEYLESS) — Extract both outcomes from Microsoft Planetary Computer.
No Google/Earth Engine auth and no FIRMS key required.

  Outcome 1  burned_frac       modis-64A1-061  (MCD64A1, 500 m)   Burn_Date
  Outcome 2  ignition_density  modis-14A2-061  (MOD14A2, 1 km)    FireMask >= 7
             ^ keyless MODIS active-fire proxy substituted for FIRMS VIIRS
               (coarser: 1 km vs 375 m; documented in README).

Method: load each year's stack via odc.stac (mosaics tiles, reprojects to the
grid's equal-area CRS, clips to the study bbox), reduce over time, then
aggregate raster pixels to the 10 km cells with a fast bincount over a
rasterized cell-id grid.

Outputs (cell x year panels):
  data/outcome_burnedarea.csv   cell_id, year, burned_frac
  data/outcome_ignition.csv     cell_id, year, ignition_density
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
BURN_COLLECTION = "modis-64A1-061"
FIRE_COLLECTION = "modis-14A2-061"


def _catalog():
    return pystac_client.Client.open(STAC_URL, modifier=planetary_computer.sign_inplace)


def _bbox_wgs84():
    lat_pad = C.BUFFER_KM / 111.32 + 0.3
    return [C.LON_MIN - 0.3, C.BORDER_LAT - lat_pad, C.LON_MAX + 0.3, C.BORDER_LAT + lat_pad]


def _cellid_raster(grid, like):
    """Rasterize cell_id onto the geobox of an odc-loaded array `like`.
    Returns an int32 array (-1 outside any cell) aligned with `like`."""
    transform = like.odc.geobox.transform
    shape = like.odc.geobox.shape  # (rows, cols)
    shapes = ((geom, int(cid)) for geom, cid in zip(grid.geometry, grid.cell_id))
    return rasterize(
        shapes, out_shape=shape, transform=transform, fill=-1,
        dtype="int32", all_touched=False,
    )


def _aggregate(mask, cellid, ncells):
    """Fraction of each cell's pixels where mask is True (ignores -1 pixels)."""
    valid = cellid >= 0
    ids = cellid[valid]
    m = mask[valid].astype(np.float64)
    total = np.bincount(ids, minlength=ncells)
    hit = np.bincount(ids, weights=m, minlength=ncells)
    frac = np.divide(hit, total, out=np.full(ncells, np.nan), where=total > 0)
    return frac, hit, total


def extract_burned(grid, years):
    cat = _catalog()
    bbox = _bbox_wgs84()
    ncells = int(grid.cell_id.max()) + 1
    rows = []
    cellid = None
    for year in years:
        items = cat.search(
            collections=[BURN_COLLECTION], bbox=bbox,
            datetime=f"{year}-01-01/{year}-12-31",
        ).item_collection()
        ds = odc.stac.load(
            items, bands=["Burn_Date"], bbox=bbox,
            crs=C.ALBERS_CRS, resolution=500, chunks={},
        )
        burned = (ds["Burn_Date"] > 0).any("time").compute().values  # (rows, cols) bool
        if cellid is None:
            cellid = _cellid_raster(grid, ds)
        frac, _, total = _aggregate(burned, cellid, ncells)
        for cid in np.where(total > 0)[0]:
            rows.append({"cell_id": int(cid), "year": year, "burned_frac": float(frac[cid])})
        print(f"  burned {year}: {len(items)} items, mean frac={np.nanmean(frac):.5f}")
    return pd.DataFrame(rows)


def extract_fire(grid, years):
    cat = _catalog()
    bbox = _bbox_wgs84()
    ncells = int(grid.cell_id.max()) + 1
    rows = []
    cellid = None
    for year in years:
        items = cat.search(
            collections=[FIRE_COLLECTION], bbox=bbox,
            datetime=f"{year}-01-01/{year}-12-31",
        ).item_collection()
        ds = odc.stac.load(
            items, bands=["FireMask"], bbox=bbox,
            crs=C.ALBERS_CRS, resolution=1000, chunks={},
        )
        fire = (ds["FireMask"] >= 7)                       # fire pixel per 8-day period
        fire_sum = fire.sum("time").compute().values       # fire-pixel-periods per pixel
        if cellid is None:
            cellid = _cellid_raster(grid, ds)
        valid = cellid >= 0
        ids = cellid[valid]
        w = fire_sum[valid].astype(np.float64)
        counts = np.bincount(ids, weights=w, minlength=ncells)
        area = grid.set_index("cell_id")["area_km2"]
        for cid in np.unique(ids):
            rows.append({
                "cell_id": int(cid), "year": year,
                "ignition_density": float(counts[cid] / area.loc[cid]),
            })
        print(f"  fire {year}: {len(items)} items, total fire-periods={fire_sum.sum():.0f}")
    return pd.DataFrame(rows)


def main(years=None):
    grid = gpd.read_file(C.GRID_FILE).to_crs(C.ALBERS_CRS)
    if years is None:
        years = list(range(C.START_YEAR, C.END_YEAR + 1))
    os.makedirs(C.DATA_DIR, exist_ok=True)

    print(f"Burned area ({BURN_COLLECTION}) for {years[0]}-{years[-1]}")
    ba = extract_burned(grid, years)
    ba.to_csv(C.OUTCOME_EE_FILE, index=False)
    print(f"  wrote {C.OUTCOME_EE_FILE} ({len(ba)} rows)")

    print(f"Active fire proxy ({FIRE_COLLECTION}) for {years[0]}-{years[-1]}")
    fire = extract_fire(grid, years)
    fire.to_csv(C.OUTCOME_FIRMS_FILE, index=False)
    print(f"  wrote {C.OUTCOME_FIRMS_FILE} ({len(fire)} rows)")


if __name__ == "__main__":
    yrs = None
    if len(sys.argv) > 1:  # e.g. `python src/02_extract_keyless.py 2020 2020`
        yrs = list(range(int(sys.argv[1]), int(sys.argv[2]) + 1))
    main(yrs)
