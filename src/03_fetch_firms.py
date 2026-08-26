"""
Step 3 — Fetch VIIRS active-fire detections from NASA FIRMS and aggregate to
ignition density per grid cell. This is the SECOND, separate outcome.

We use FIRMS active fire (VIIRS S-NPP, 375 m) as an *ignition/occurrence*
signal. It is processed identically on both sides of the border, which is
exactly what the RD needs. Note: active-fire detections count fire *presence*
per overpass, not distinct ignitions -- so we reduce to a per-cell-per-year
detection count as the density measure and document the caveat.

FIRMS archive API (CSV), area query:
  https://firms.modaps.eosdis.nasa.gov/api/area/csv/{MAP_KEY}/{SOURCE}/{W,S,E,N}/{DAYRANGE}/{START}
  - SOURCE: VIIRS_SNPP_SP (science-quality archive) or VIIRS_SNPP_NRT (recent)
  - DAYRANGE: max 10 days per request -> we loop.
  - Get a free MAP_KEY at https://firms.modaps.eosdis.nasa.gov/api/map_key/

Output: config.OUTCOME_FIRMS_FILE -> per cell x year: n_detections, ignition_density
"""
import os
import io
import sys
import datetime as dt

import numpy as np
import pandas as pd
import geopandas as gpd
import requests

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import config as C

FIRMS_SOURCE = "VIIRS_SNPP_SP"  # science-quality archive; NRT for <2 months old
BASE = "https://firms.modaps.eosdis.nasa.gov/api/area/csv"


def _map_key():
    return C.FIRMS_MAP_KEY or os.environ.get("FIRMS_MAP_KEY")


def fetch_year(year, west, south, east, north, map_key):
    """Fetch all detections in the bbox for one calendar year (10-day chunks)."""
    frames = []
    start = dt.date(year, 1, 1)
    end = dt.date(year, 12, 31)
    day = start
    while day <= end:
        span = min(10, (end - day).days + 1)
        url = (
            f"{BASE}/{map_key}/{FIRMS_SOURCE}/"
            f"{west},{south},{east},{north}/{span}/{day.isoformat()}"
        )
        r = requests.get(url, timeout=120)
        r.raise_for_status()
        text = r.text.strip()
        # API returns a header-only body when there are no detections.
        if text and not text.lower().startswith("no data") and "\n" in text:
            df = pd.read_csv(io.StringIO(text))
            if len(df):
                frames.append(df)
        day += dt.timedelta(days=span)
    if not frames:
        return pd.DataFrame(columns=["latitude", "longitude", "acq_date"])
    return pd.concat(frames, ignore_index=True)


def assign_to_cells(points_df, grid):
    """Spatial join detection points to grid cells; return counts per cell."""
    if points_df.empty:
        return pd.DataFrame(columns=["cell_id", "n"])
    pts = gpd.GeoDataFrame(
        points_df,
        geometry=gpd.points_from_xy(points_df.longitude, points_df.latitude),
        crs=C.WGS84,
    ).to_crs(grid.crs)
    joined = gpd.sjoin(pts, grid[["cell_id", "geometry"]], how="inner", predicate="within")
    return joined.groupby("cell_id").size().rename("n").reset_index()


def main():
    map_key = _map_key()
    if not map_key:
        raise SystemExit("Set FIRMS_MAP_KEY in config.py or env. Get one at "
                         "https://firms.modaps.eosdis.nasa.gov/api/map_key/")

    grid = gpd.read_file(C.GRID_FILE)
    # Query bbox padded slightly beyond the study window.
    west, east = C.LON_MIN - 0.5, C.LON_MAX + 0.5
    lat_pad = C.BUFFER_KM / 111.32 + 0.5
    south, north = C.BORDER_LAT - lat_pad, C.BORDER_LAT + lat_pad

    records = []
    for year in range(C.START_YEAR, C.END_YEAR + 1):
        pts = fetch_year(year, west, south, east, north, map_key)
        counts = assign_to_cells(pts, grid)
        counts["year"] = year
        records.append(counts)
        print(f"  FIRMS {year}: {int(counts['n'].sum()) if len(counts) else 0} detections")

    out = pd.concat(records, ignore_index=True) if records else pd.DataFrame()
    # Complete the cell x year panel with zeros (no detections = 0, not missing).
    full = (
        pd.MultiIndex.from_product(
            [grid.cell_id.unique(), range(C.START_YEAR, C.END_YEAR + 1)],
            names=["cell_id", "year"],
        ).to_frame(index=False)
    )
    out = full.merge(out, on=["cell_id", "year"], how="left").fillna({"n": 0})
    out = out.merge(grid[["cell_id", "area_km2"]], on="cell_id")
    out = out.rename(columns={"n": "n_detections"})
    out["ignition_density"] = out["n_detections"] / out["area_km2"]

    os.makedirs(C.DATA_DIR, exist_ok=True)
    out.to_csv(C.OUTCOME_FIRMS_FILE, index=False)
    print(f"Wrote {C.OUTCOME_FIRMS_FILE}")


if __name__ == "__main__":
    main()
