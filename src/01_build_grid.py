"""
Step 1 — Build the analysis grid along the 49th parallel and compute the
running variable (signed distance to the border).

Output: config.GRID_FILE, a GeoPackage of square equal-area cells within
+/- BUFFER_KM of the border, each with:
  - cell_id
  - geometry (equal-area polygon, ALBERS_CRS)
  - lon, lat        (centroid, WGS84)
  - dist_km         (signed distance to 49th parallel; + = Canada/N, - = US/S)
  - treat           (1 = US side, 0 = Canada side)  [treatment = US jurisdiction]
  - area_km2        (cell area for density/fraction denominators)

Why signed distance = (lat - 49) * 111.32:
  On the 49th-parallel segment the border IS a line of constant latitude, so
  the geodesic distance to it reduces to the latitude offset. This is exact
  for this segment and far more transparent than distance-to-polyline.
"""
import os
import sys

import numpy as np
import geopandas as gpd
from shapely.geometry import box

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import config as C

KM_PER_DEG_LAT = 111.32


def build_grid():
    # Work in the equal-area CRS so cells are true squares of GRID_CELL_KM.
    cell_m = C.GRID_CELL_KM * 1000.0
    buffer_m = C.BUFFER_KM * 1000.0

    # Bounding box of the study region, expressed in WGS84 then projected.
    lat_pad = C.BUFFER_KM / KM_PER_DEG_LAT + 0.5
    region_wgs = gpd.GeoDataFrame(
        geometry=[box(C.LON_MIN, C.BORDER_LAT - lat_pad, C.LON_MAX, C.BORDER_LAT + lat_pad)],
        crs=C.WGS84,
    )
    region_albers = region_wgs.to_crs(C.ALBERS_CRS)
    minx, miny, maxx, maxy = region_albers.total_bounds

    # Tile the bounding box with square cells.
    xs = np.arange(minx, maxx, cell_m)
    ys = np.arange(miny, maxy, cell_m)
    cells = [box(x, y, x + cell_m, y + cell_m) for x in xs for y in ys]
    grid = gpd.GeoDataFrame(geometry=cells, crs=C.ALBERS_CRS)

    # Centroids -> WGS84 to recover lon/lat and compute the running variable.
    cent = grid.geometry.centroid.to_crs(C.WGS84)
    grid["lon"] = cent.x.values
    grid["lat"] = cent.y.values

    # Signed distance to the 49th parallel (km). North (Canada) positive.
    grid["dist_km"] = (grid["lat"] - C.BORDER_LAT) * KM_PER_DEG_LAT
    # Treatment = being on the US side of the border.
    grid["treat"] = (grid["lat"] < C.BORDER_LAT).astype(int)

    grid["area_km2"] = grid.geometry.area / 1e6

    # Clip to the study window: within longitude range and within +/- buffer.
    m = (
        (grid["lon"] >= C.LON_MIN)
        & (grid["lon"] <= C.LON_MAX)
        & (grid["dist_km"].abs() <= C.BUFFER_KM)
    )
    grid = grid.loc[m].reset_index(drop=True)
    grid["cell_id"] = grid.index

    import os
    os.makedirs(C.DATA_DIR, exist_ok=True)
    grid.to_file(C.GRID_FILE, driver="GPKG")
    print(f"Wrote {len(grid)} cells to {C.GRID_FILE}")
    print(f"  US cells: {(grid.treat == 1).sum()}  |  Canada cells: {(grid.treat == 0).sum()}")
    print(f"  dist_km range: [{grid.dist_km.min():.1f}, {grid.dist_km.max():.1f}]")
    return grid


if __name__ == "__main__":
    build_grid()
