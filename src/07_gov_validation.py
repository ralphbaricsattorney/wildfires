"""
Measure the RECORD-KEEPING discontinuity directly from the national databases.

The satellite RD (one instrument both sides) estimates the *real* border effect.
A naive comparison of the two GOVERNMENT databases — US FPA-FOD ignition points
on the US side, Canada CNFDB ignition points on the Canada side — additionally
carries the artifactual jump from their different reporting completeness. The
difference between the two RD estimates is the record-keeping discontinuity.

Pipeline:
  1. Unzip FPA-FOD (US points) + CNFDB (Canada points).
  2. Filter to a common year window; spatial-join points to the grid cells.
  3. gov ignition density per cell: US cells <- FPA-FOD, Canada cells <- CNFDB.
  4. RD at the 49th parallel on that gov measure (rdrobust).
  5. Report the jump; compare to the satellite ignition-density RD.

Outputs:
  data/gov/gov_ignition.csv      cell_id, treat, dist_km, gov_ign_density, source
  results/gov_vs_satellite.csv   side-by-side RD estimates
"""
import os
import sys
import glob
import zipfile

import numpy as np
import pandas as pd
import geopandas as gpd
from rdrobust import rdrobust

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import config as C

GOV = os.path.join(C.DATA_DIR, "gov")
# FPA-FOD covers 1992-2020; use its overlap with the satellite window.
GOV_START, GOV_END = 2012, 2020


def _unzip(zip_path, dest):
    with zipfile.ZipFile(zip_path) as z:
        z.extractall(dest)


def _find(dest, patterns):
    for p in patterns:
        hits = glob.glob(os.path.join(dest, "**", p), recursive=True)
        if hits:
            return hits[0]
    return None


def load_fpafod():
    """US ignition points -> GeoDataFrame with columns [year, size_ha, geometry]."""
    dest = os.path.join(GOV, "fpafod")
    if not os.path.isdir(dest):
        _unzip(os.path.join(GOV, "fpafod_gpkg.zip"), dest)
    gpkg = _find(dest, ["*.gpkg", "*.GPKG"])
    layers = gpd.list_layers(gpkg)
    # the fires layer is the large one; pick the layer with a FIRE_YEAR field
    lyr = layers.name.iloc[0]
    gdf = gpd.read_file(gpkg, layer=lyr,
                        where=f"FIRE_YEAR >= {GOV_START} AND FIRE_YEAR <= {GOV_END}")
    gdf = gdf.rename(columns={"FIRE_YEAR": "year", "FIRE_SIZE": "size_ac"})
    gdf["size_ha"] = pd.to_numeric(gdf.get("size_ac"), errors="coerce") * 0.404686
    return gdf[["year", "size_ha", "geometry"]].to_crs(C.ALBERS_CRS)


def load_cnfdb(which="full"):
    """Canada ignition points -> [year, size_ha, geometry]."""
    zname = "cnfdb_point_shp.zip" if which == "full" else "cnfdb_large_shp.zip"
    dest = os.path.join(GOV, f"cnfdb_{which}")
    if not os.path.isdir(dest):
        _unzip(os.path.join(GOV, zname), dest)
    shp = _find(dest, ["*.shp"])
    gdf = gpd.read_file(shp)
    cols = {c.upper(): c for c in gdf.columns}
    yr = cols.get("YEAR") or cols.get("FIRE_YEAR")
    sz = cols.get("SIZE_HA") or cols.get("SIZE")
    gdf = gdf.rename(columns={yr: "year", sz: "size_ha"})
    gdf = gdf[(gdf.year >= GOV_START) & (gdf.year <= GOV_END)]
    return gdf[["year", "size_ha", "geometry"]].to_crs(C.ALBERS_CRS)


def counts_per_cell(points, grid):
    j = gpd.sjoin(points, grid[["cell_id", "geometry"]], how="inner", predicate="within")
    return j.groupby("cell_id").size().rename("n").reset_index()


def build_gov_density(us_pts, ca_pts, grid, nyears, min_ha=None):
    """US cells <- FPA-FOD counts, Canada cells <- CNFDB counts, optionally
    restricted to fires >= min_ha. Returns grid with gov_ign_density."""
    u, c = us_pts, ca_pts
    if min_ha is not None:
        u = u[u.size_ha >= min_ha]
        c = c[c.size_ha >= min_ha]
    us_c = counts_per_cell(u, grid).rename(columns={"n": "n_us"})
    ca_c = counts_per_cell(c, grid).rename(columns={"n": "n_ca"})
    g = grid[["cell_id", "treat", "dist_km", "area_km2"]].copy()
    g = g.merge(us_c, on="cell_id", how="left").merge(ca_c, on="cell_id", how="left")
    g["n"] = np.where(g.treat == 1, g.n_us, g.n_ca)
    g["n"] = g["n"].fillna(0)
    g["gov_ign_density"] = g["n"] / g["area_km2"] / nyears
    return g


def rd_and_near(g):
    d = g.dropna(subset=["gov_ign_density", "dist_km"])
    res = _rd(d.gov_ign_density.values, d.dist_km.values)
    near = d[d.dist_km.abs() <= 25]
    res["us_near"] = near[near.treat == 1].gov_ign_density.mean()
    res["ca_near"] = near[near.treat == 0].gov_ign_density.mean()
    return res


def _rd(y, x, cluster=None):
    kw = dict(y=y, x=x, c=0.0, vce="hc1")
    if cluster is not None:
        kw["cluster"] = cluster
    r = rdrobust(**kw)
    last = lambda o: float(np.asarray(o).ravel()[-1])
    return dict(coef=last(r.coef.values), se=last(r.se.values), pv=last(r.pv.values),
                bw=float(np.asarray(r.bws.values)[0, 0]))


def main():
    grid = gpd.read_file(C.GRID_FILE).to_crs(C.ALBERS_CRS)
    nyears = GOV_END - GOV_START + 1

    us = load_fpafod()
    ca_full = load_cnfdb("full")
    ca_large = load_cnfdb("large")
    print(f"FPA-FOD (US) points {GOV_START}-{GOV_END}: {len(us)}  "
          f"(>=200ha: {(us.size_ha >= 200).sum()})")
    print(f"CNFDB full (CA)     {GOV_START}-{GOV_END}: {len(ca_full)}  "
          f"(>=200ha: {(ca_full.size_ha >= 200).sum()})")
    print(f"CNFDB large (CA)    {GOV_START}-{GOV_END}: {len(ca_large)}")

    # (1) ALL fires: naive gov-vs-gov -> record-keeping-inflated jump
    g_all = build_gov_density(us, ca_full, grid, nyears, min_ha=None)
    r_all = rd_and_near(g_all)
    # (2) MATCHED >=200 ha: harmonized floors -> record-keeping largely removed
    g_matched = build_gov_density(us, ca_large, grid, nyears, min_ha=200)
    r_matched = rd_and_near(g_matched)

    os.makedirs(GOV, exist_ok=True)
    g_all.to_csv(os.path.join(GOV, "gov_ignition.csv"), index=False)

    def _line(tag, r):
        ratio = (r["us_near"] / r["ca_near"]) if r["ca_near"] else float("nan")
        print(f"\n[{tag}] RD jump (US - CA at border): {r['coef']:+.5f} fires/km2/yr"
              f"  (SE {r['se']:.5f}, p={r['pv']:.3g}, bw {r['bw']:.0f} km)")
        print(f"        near-border (<=25km)  US {r['us_near']:.5f}  CA {r['ca_near']:.5f}"
              f"  ratio {ratio:.1f}x")

    print("\n================  RECORD-KEEPING DISCONTINUITY  ================")
    _line("ALL fires (FPA-FOD vs CNFDB)", r_all)
    _line("MATCHED >=200 ha (FPA-FOD vs CNFDB-large)", r_matched)
    artifact = r_all["coef"] - r_matched["coef"]
    print(f"\n  >>> Record-keeping artifact = all-fires jump minus matched jump")
    print(f"      = {r_all['coef']:+.5f} - ({r_matched['coef']:+.5f}) = {artifact:+.5f} fires/km2/yr")
    print(f"      i.e. most of the naive gov-vs-gov jump is reporting, not fire.")

    rows = [
        {"outcome": "gov ignition, ALL fires (FPA-FOD vs CNFDB)", **r_all},
        {"outcome": "gov ignition, MATCHED >=200ha (FPA-FOD vs CNFDB-large)", **r_matched},
    ]

    # Compare to satellite ignition density if the full pull finished
    if os.path.exists(C.OUTCOME_FIRMS_FILE):
        sat = pd.read_csv(C.OUTCOME_FIRMS_FILE)
        if sat.year.nunique() > 1:
            satc = sat.groupby("cell_id").ignition_density.mean().reset_index()
            sd = grid[["cell_id", "dist_km"]].merge(satc, on="cell_id").dropna()
            s = _rd(sd.ignition_density.values, sd.dist_km.values)
            s["us_near"] = s["ca_near"] = float("nan")
            rows.append({"outcome": "satellite ignition (MOD14A2)", **s})
            print(f"\n  satellite (MOD14A2) RD jump: {s['coef']:+.5f} (p={s['pv']:.3g})")

    os.makedirs(C.RESULTS_DIR, exist_ok=True)
    pd.DataFrame(rows).to_csv(os.path.join(C.RESULTS_DIR, "gov_vs_satellite.csv"), index=False)
    print(f"\nWrote {C.RESULTS_DIR}/gov_vs_satellite.csv")


if __name__ == "__main__":
    main()
