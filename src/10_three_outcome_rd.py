"""
Run all THREE border discontinuities side by side and tabulate them.

  1. Wildfire burned area   satellite MCD64A1 (real fire, one instrument)
  2. Fire activity          satellite MOD14A2 active fire (real activity)
  3. Prescribed fire        US FACTS + Canada CNFDB (intentional burning)

For each: rdrobust local-linear RD at the 49th parallel, plus the unambiguous
near-border (<=25 km) US and Canada means. Sign note: rdrobust reports
(right - left) = (Canada - US); we also print US-minus-Canada and the ratio.

Output: results/three_outcome_rd.csv
"""
import os
import sys

import numpy as np
import pandas as pd
import geopandas as gpd
from rdrobust import rdrobust

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import config as C

_last = lambda o: float(np.asarray(o).ravel()[-1])


def rd(df, col):
    d = df.dropna(subset=[col, "dist_km"])
    r = rdrobust(y=d[col].values, x=d["dist_km"].values, c=0.0, vce="hc1")
    near = d[d.dist_km.abs() <= 25]
    us = near[near.treat == 1][col].mean()
    ca = near[near.treat == 0][col].mean()
    return {
        "rd_canada_minus_us": _last(r.coef.values),
        "p_value": _last(r.pv.values),
        "bw_km": float(np.asarray(r.bws.values)[0, 0]),
        "us_near": us, "ca_near": ca,
        "us_over_ca": (us / ca) if ca else np.nan,
    }


def main():
    grid = gpd.read_file(C.GRID_FILE)[["cell_id", "treat", "dist_km"]]

    ba = pd.read_csv(C.OUTCOME_EE_FILE).groupby("cell_id").burned_frac.mean().reset_index()
    fire = pd.read_csv(C.OUTCOME_FIRMS_FILE).groupby("cell_id").ignition_density.mean().reset_index()
    rx = pd.read_csv(os.path.join(C.DATA_DIR, "gov", "prescribed_by_cell.csv"))[["cell_id", "rx_density"]]

    df = (grid.merge(ba, on="cell_id", how="left")
              .merge(fire, on="cell_id", how="left")
              .merge(rx, on="cell_id", how="left"))

    specs = [
        ("Wildfire burned-area fraction (satellite MCD64A1)", "burned_frac"),
        ("Fire activity (satellite MOD14A2)", "ignition_density"),
        ("Prescribed-fire density (US FACTS vs CA CNFDB)", "rx_density"),
    ]
    rows = []
    for label, col in specs:
        res = rd(df, col)
        rows.append({"outcome": label, **res})

    out = pd.DataFrame(rows)
    os.makedirs(C.RESULTS_DIR, exist_ok=True)
    out.to_csv(os.path.join(C.RESULTS_DIR, "three_outcome_rd.csv"), index=False)

    print("\n================  THREE BORDER DISCONTINUITIES  ================\n")
    for r in rows:
        sig = "SIGNIFICANT" if r["p_value"] < 0.05 else "not significant"
        print(f"{r['outcome']}")
        print(f"   near-border  US {r['us_near']:.5g}   Canada {r['ca_near']:.5g}   "
              f"US/CA {r['us_over_ca']:.2f}x")
        print(f"   RD jump (US-minus-Canada) {-r['rd_canada_minus_us']:+.5g}   "
              f"p={r['p_value']:.3g}  ({sig}),  bandwidth {r['bw_km']:.0f} km\n")
    print(f"Wrote {C.RESULTS_DIR}/three_outcome_rd.csv")


if __name__ == "__main__":
    main()
