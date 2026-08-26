"""
Government fire-count figure, MATCHED >=200 ha floor.
US cells <- FPA-FOD (>=200 ha), Canada cells <- CNFDB-large (>=200 ha).
Same grid/running variable as the other figures; binned ignition density.

Output: results/fig2b_gov_ignition_200ha.png
"""
import os
import sys
import importlib.util

import numpy as np
import pandas as pd
import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import config as C

US, CA, INK, INK2, GRID, SURF = "#2a78d6", "#008300", "#0b0b0b", "#52514e", "#e1e0d9", "#fcfcfb"

# import the 07 module (name starts with a digit -> importlib)
_spec = importlib.util.spec_from_file_location(
    "gov07", os.path.join(os.path.dirname(__file__), "07_gov_validation.py"))
gov07 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(gov07)


def main():
    grid = gpd.read_file(C.GRID_FILE).to_crs(C.ALBERS_CRS)
    nyears = gov07.GOV_END - gov07.GOV_START + 1

    us = gov07.load_fpafod()
    ca_large = gov07.load_cnfdb("large")
    g = gov07.build_gov_density(us, ca_large, grid, nyears, min_ha=200)  # fires/km²/yr, >=200 ha

    # 15 km bins (same as the all-fires gov figure)
    g["b"] = pd.cut(g.dist_km, np.arange(-150, 151, 15))
    b = (g.groupby("b", observed=True)
           .agg(dist=("dist_km", "mean"), v=("gov_ign_density", "mean")).reset_index(drop=True))

    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    ax.set_facecolor(SURF); fig.patch.set_facecolor(SURF)
    ax.scatter(b[b.dist < 0].dist, b[b.dist < 0].v, s=38, color=US, ec="white", lw=.5, label="US (FPA-FOD ≥200 ha)")
    ax.scatter(b[b.dist > 0].dist, b[b.dist > 0].v, s=38, color=CA, ec="white", lw=.5, label="Canada (CNFDB ≥200 ha)")
    ax.axvline(0, color=INK, lw=1.1, ls=(0, (4, 3)))
    ax.set_title("Government fire records (≥200 ha only)", fontsize=13, fontweight="bold", loc="left", color=INK)
    ax.set_xlabel("Distance to border (km)", color=INK2)
    ax.set_ylabel("Fires /km² /yr", color=INK2)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
    ax.tick_params(colors=INK2); ax.grid(True, color=GRID, lw=.7)
    ax.legend(frameon=False, fontsize=9.5)
    os.makedirs(C.RESULTS_DIR, exist_ok=True)
    out = os.path.join(C.RESULTS_DIR, "fig2b_gov_ignition_200ha.png")
    fig.savefig(out, dpi=200, facecolor=SURF, bbox_inches="tight")
    plt.close(fig)

    near = g[g.dist_km.abs() <= 25]
    us_n = near[near.treat == 1].gov_ign_density.mean()
    ca_n = near[near.treat == 0].gov_ign_density.mean()
    print(f"wrote {out}")
    print(f"near-border (<=25km) US {us_n:.6f}  CA {ca_n:.6f}  ratio {us_n/ca_n:.2f}x")


if __name__ == "__main__":
    main()
