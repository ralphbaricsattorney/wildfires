"""
Step 4 — Assemble the model-ready analysis table.

Collapses the cell x year panels to ONE row per cell (mean over years) and
joins the running variable + covariates. Produces config.ANALYSIS_FILE with,
per cell:
  cell_id, lon, lat, dist_km, treat, area_km2,
  burned_frac, ignition_density,           <- the two separate outcomes
  <all covariates>

Averaging over years gives a cross-sectional RD; keep the panels around if you
later want year fixed effects or a panel RD.
"""
import os
import sys

import pandas as pd
import geopandas as gpd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import config as C


def main():
    grid = gpd.read_file(C.GRID_FILE)[
        ["cell_id", "lon", "lat", "dist_km", "treat", "area_km2"]
    ]

    ba = pd.read_csv(C.OUTCOME_EE_FILE)
    ba_cell = ba.groupby("cell_id")["burned_frac"].mean().reset_index()

    fire = pd.read_csv(C.OUTCOME_FIRMS_FILE)
    fire_cell = fire.groupby("cell_id")["ignition_density"].mean().reset_index()

    cov = pd.read_csv(C.COVARIATES_FILE)

    df = (
        grid.merge(ba_cell, on="cell_id", how="left")
        .merge(fire_cell, on="cell_id", how="left")
        .merge(cov, on="cell_id", how="left")
    )
    df.to_csv(C.ANALYSIS_FILE, index=False)
    print(f"Wrote {C.ANALYSIS_FILE}: {len(df)} cells, {df.shape[1]} columns")
    print(df[["burned_frac", "ignition_density"]].describe())


if __name__ == "__main__":
    main()
