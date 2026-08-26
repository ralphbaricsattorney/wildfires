"""
Mechanism test: is US burning INTENTIONAL (dormant-season, managed) or
WILDFIRE (summer peak)? Decompose satellite burned area by SEASON of burn.

Keyless, reuses the MCD64A1 pull. MCD64A1 `Burn_Date` gives the day-of-year a
pixel burned; we bucket burned pixels into seasons per cell:
  spring (Mar-May) + fall (Sep-Nov) = dormant-season -> managed/prescribed-type
  summer (Jun-Aug)                   = fire season    -> wildfire
  winter (Dec-Feb)                   = mostly ag/other
Compare the seasonal COMPOSITION of burned area, US vs Canada, near the border.

Caveat: MODIS 500 m under-detects small low-intensity prescribed burns, so this
UNDERSTATES managed fire. Pair with the MTBS prescribed-fire flag (US) for the
direct label. See README.

Output: data/outcome_burn_season.csv  (cell_id, dist_km, treat, area_km2,
         n_spring, n_summer, n_fall, n_winter, n_total)
"""
import os
import sys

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

# day-of-year season bounds (northern hemisphere)
SEASONS = {
    "spring": (60, 151),   # Mar-May
    "summer": (152, 243),  # Jun-Aug
    "fall":   (244, 334),  # Sep-Nov
    # winter = everything else with burn>0 (DOY <=59 or >=335)
}


def main():
    grid = gpd.read_file(C.GRID_FILE).to_crs(C.ALBERS_CRS)
    ncells = int(grid.cell_id.max()) + 1
    lat_pad = C.BUFFER_KM / 111.32 + 0.3
    bbox = [C.LON_MIN - 0.3, C.BORDER_LAT - lat_pad, C.LON_MAX + 0.3, C.BORDER_LAT + lat_pad]
    cat = pystac_client.Client.open(STAC_URL, modifier=planetary_computer.sign_inplace)

    acc = {k: np.zeros(ncells) for k in ["spring", "summer", "fall", "winter"]}
    cellid = None
    for year in range(C.START_YEAR, C.END_YEAR + 1):
        items = cat.search(collections=["modis-64A1-061"], bbox=bbox,
                           datetime=f"{year}-01-01/{year}-12-31").item_collection()
        ds = odc.stac.load(items, bands=["Burn_Date"], bbox=bbox,
                           crs=C.ALBERS_CRS, resolution=500, chunks={})
        doy = ds["Burn_Date"].max("time").compute().values  # day-of-year, 0 = unburned
        if cellid is None:
            cellid = rasterize(
                ((g, int(c)) for g, c in zip(grid.geometry, grid.cell_id)),
                out_shape=ds.odc.geobox.shape, transform=ds.odc.geobox.transform,
                fill=-1, dtype="int32")
        valid = cellid >= 0
        cid = cellid[valid]
        d = doy[valid]
        burned = d > 0
        for name, (lo, hi) in SEASONS.items():
            m = burned & (d >= lo) & (d <= hi)
            acc[name] += np.bincount(cid[m], weights=np.ones(m.sum()), minlength=ncells)
        wm = burned & ((d < 60) | (d > 334))
        acc["winter"] += np.bincount(cid[wm], weights=np.ones(wm.sum()), minlength=ncells)
        print(f"  {year}: burned pixels {int(burned.sum())}")

    df = grid[["cell_id", "dist_km", "treat", "area_km2"]].copy()
    for k in acc:
        df[f"n_{k}"] = acc[k][df.cell_id.values]
    df["n_total"] = df[[f"n_{k}" for k in acc]].sum(axis=1)

    os.makedirs(C.DATA_DIR, exist_ok=True)
    out = os.path.join(C.DATA_DIR, "outcome_burn_season.csv")
    df.to_csv(out, index=False)
    print(f"Wrote {out}")

    # quick near-border composition summary (<=50 km)
    near = df[(df.dist_km.abs() <= 50) & (df.n_total > 0)]
    for side, t in [("US", 1), ("Canada", 0)]:
        s = near[near.treat == t][[f"n_{k}" for k in acc]].sum()
        tot = s.sum()
        print(f"\n{side} near-border burned-pixel composition:")
        for k in ["spring", "summer", "fall", "winter"]:
            print(f"  {k:7s}: {100*s[f'n_{k}']/tot:5.1f}%")
        print(f"  dormant (spring+fall): {100*(s['n_spring']+s['n_fall'])/tot:.1f}%"
              f"   summer: {100*s['n_summer']/tot:.1f}%")


if __name__ == "__main__":
    main()
