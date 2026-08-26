"""
Fetch prescribed-fire data for BOTH sides of the border, per grid cell.

US:     USFS Hazardous Fuels Treatments (FACTS/NFPORS successor) via ArcGIS REST.
        We keep the prescribed-FIRE activities (broadcast/under/jackpot/pile/
        site-prep burning, wildlife Rx fire) and use polygon centroids + gis_acres.
Canada: CNFDB points flagged PRESCRIBED == 'PB' (SIZE_HA as area).

Output: data/gov/prescribed_by_cell.csv
        cell_id, treat, dist_km, area_km2, rx_acres, rx_count, rx_density
        (rx_density = prescribed acres / km2 / yr; US cells from USFS, CA from CNFDB)

Caveat (documented in README): US uses a dedicated fuels-treatment registry;
Canada uses the wildfire DB's prescribed flag and has no national fuels registry,
so the Canadian side is a lower bound. Not perfectly symmetric.
"""
import os
import sys
import json
import time

import numpy as np
import pandas as pd
import geopandas as gpd
import requests
from shapely.geometry import Polygon

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import config as C

USFS = ("https://apps.fs.usda.gov/arcx/rest/services/EDW/"
        "EDW_HazardousFuelsTreatments_01/MapServer/15/query")
# activity strings that are actual burning (not mechanical thinning/piling-only)
BURN_LIKE = "activity LIKE '%Burn%' OR activity LIKE '%burn%'"
GOV_START, GOV_END = 2012, 2020
NYEARS = GOV_END - GOV_START + 1


def fetch_us_prescribed():
    """Paginated pull of prescribed-burn treatment centroids in the strip."""
    rows, offset, page = [], 0, 2000
    while True:
        params = {
            "where": BURN_LIKE,
            "geometry": f"{C.LON_MIN},47.6,{C.LON_MAX},49.05",
            "geometryType": "esriGeometryEnvelope", "inSR": "4326",
            "spatialRel": "esriSpatialRelIntersects",
            "outFields": "gis_acres,fy_planned_or_accomplished",
            "returnGeometry": "true", "geometryPrecision": "5", "outSR": "4326",
            "resultOffset": offset, "resultRecordCount": page, "f": "json",
        }
        for attempt in range(6):
            r = requests.get(USFS, params=params, timeout=120)
            d = r.json()
            if "error" not in d:
                break
            time.sleep(10)  # back off rate limits
        feats = d.get("features", [])
        for f in feats:
            a = f["attributes"]
            rings = (f.get("geometry") or {}).get("rings")
            if not rings:
                continue
            # exterior ring centroid (adequate for assigning to 10 km cells)
            try:
                cx, cy = Polygon(rings[0]).centroid.coords[0]
            except Exception:
                pts = np.array(rings[0]); cx, cy = pts[:, 0].mean(), pts[:, 1].mean()
            rows.append({"lon": cx, "lat": cy,
                         "acres": a.get("gis_acres") or 0,
                         "fy": a.get("fy_planned_or_accomplished")})
        print(f"  US prescribed: offset {offset}, got {len(feats)} (total {len(rows)})")
        if len(feats) < page:
            break
        offset += page
    df = pd.DataFrame(rows)
    # filter to the study years where a fiscal year is present
    if "fy" in df and df.fy.notna().any():
        df = df[(df.fy.fillna(GOV_START) >= GOV_START) & (df.fy.fillna(GOV_END) <= GOV_END) | df.fy.isna()]
    return gpd.GeoDataFrame(df, geometry=gpd.points_from_xy(df.lon, df.lat), crs=C.WGS84)


def load_ca_prescribed():
    shp = None
    for root, _, files in os.walk(os.path.join(C.DATA_DIR, "gov", "cnfdb_full")):
        for fn in files:
            if fn.endswith(".shp"):
                shp = os.path.join(root, fn)
    g = gpd.read_file(shp, columns=["YEAR", "LATITUDE", "LONGITUDE", "SIZE_HA", "PRESCRIBED"])
    g = g[(g.YEAR >= GOV_START) & (g.YEAR <= GOV_END)]
    pb = g[g.PRESCRIBED.astype(str).str.upper().str.startswith("PB")].copy()
    pb["acres"] = pd.to_numeric(pb.SIZE_HA, errors="coerce").fillna(0) * 2.47105
    return gpd.GeoDataFrame(pb, geometry=gpd.points_from_xy(pb.LONGITUDE, pb.LATITUDE), crs=C.WGS84)


def to_cells(points, grid):
    j = gpd.sjoin(points.to_crs(grid.crs), grid[["cell_id", "geometry"]],
                  predicate="within")
    return j.groupby("cell_id").agg(rx_acres=("acres", "sum"),
                                    rx_count=("acres", "size")).reset_index()


def main():
    grid = gpd.read_file(C.GRID_FILE).to_crs(C.ALBERS_CRS)

    us = fetch_us_prescribed()
    ca = load_ca_prescribed()
    print(f"US prescribed-burn treatments in strip: {len(us)}")
    print(f"CA prescribed burns (CNFDB PB) in strip: {len(ca)}")

    us_c = to_cells(us, grid)
    ca_c = to_cells(ca, grid)

    g = grid[["cell_id", "treat", "dist_km", "area_km2"]].copy()
    merged_us = g.merge(us_c, on="cell_id", how="left")
    merged_ca = g.merge(ca_c, on="cell_id", how="left")
    g["rx_acres"] = np.where(g.treat == 1, merged_us.rx_acres, merged_ca.rx_acres)
    g["rx_count"] = np.where(g.treat == 1, merged_us.rx_count, merged_ca.rx_count)
    g[["rx_acres", "rx_count"]] = g[["rx_acres", "rx_count"]].fillna(0)
    g["rx_density"] = g.rx_acres / g.area_km2 / NYEARS  # prescribed acres / km2 / yr

    os.makedirs(os.path.join(C.DATA_DIR, "gov"), exist_ok=True)
    out = os.path.join(C.DATA_DIR, "gov", "prescribed_by_cell.csv")
    g.to_csv(out, index=False)
    print(f"Wrote {out}")
    for side, t in [("US", 1), ("Canada", 0)]:
        s = g[g.treat == t]
        print(f"  {side}: {int(s.rx_count.sum())} treatments, {s.rx_acres.sum():,.0f} acres, "
              f"{(s.rx_density>0).sum()} cells with prescribed fire")


if __name__ == "__main__":
    main()
