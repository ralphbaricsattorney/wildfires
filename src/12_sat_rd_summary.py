"""
Regression-discontinuity summaries for the two satellite outcomes, plus a
binned RD plot of burned area.

Units are scaled so the rdrobust coefficients print legibly:
  burned area   -> percent of cell burned per year        (burned_frac * 100)
  fire activity -> active-fire detections / 1000 km² / yr  (ignition_density * 1000)

Prints the native rdrobust summary for each outcome and writes:
  results/fig_burned_rdplot.png   binned means + local-linear fit each side
"""
import os
import sys

import numpy as np
import pandas as pd
import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from rdrobust import rdrobust

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import config as C

US, CA, INK, INK2, GRID, SURF = "#2a78d6", "#008300", "#0b0b0b", "#52514e", "#e1e0d9", "#fcfcfb"


def load(csv, col):
    grid = gpd.read_file(C.GRID_FILE)[["cell_id", "dist_km"]]
    d = pd.read_csv(csv).groupby("cell_id")[col].mean().reset_index()
    return grid.merge(d, on="cell_id").dropna(subset=[col, "dist_km"])


def main():
    ba = load(C.OUTCOME_EE_FILE, "burned_frac")
    fa = load(C.OUTCOME_FIRMS_FILE, "ignition_density")
    y_ba = ba.burned_frac.values * 100.0          # percent / yr
    y_fa = fa.ignition_density.values * 1000.0     # detections / 1000 km² / yr

    print("\n" + "#" * 70)
    print("# OUTCOME 1: Burned area — percent of cell burned per year (MCD64A1)")
    print("#" * 70)
    print(rdrobust(y=y_ba, x=ba.dist_km.values, c=0.0))

    print("\n" + "#" * 70)
    print("# OUTCOME 2: Fire activity — detections / 1000 km² / yr (MOD14A2)")
    print("#" * 70)
    print(rdrobust(y=y_fa, x=fa.dist_km.values, c=0.0))

    # ---- binned RD plot for burned area (manual: bins + local-linear fits) ----
    x = ba.dist_km.values
    BW = 40.0  # MSE-optimal bandwidth from the summary above
    # 10 km bins for the dots
    edges = np.arange(-150, 151, 10)
    idx = np.digitize(x, edges)
    bx, by = [], []
    for b in range(1, len(edges)):
        m = idx == b
        if m.sum():
            bx.append(x[m].mean()); by.append(y_ba[m].mean())
    bx, by = np.array(bx), np.array(by)

    fig, ax = plt.subplots(figsize=(6.8, 4.6))
    ax.set_facecolor(SURF); fig.patch.set_facecolor(SURF)
    ax.scatter(bx[bx < 0], by[bx < 0], s=40, color=US, ec="white", lw=.5, zorder=3, label="US (binned mean)")
    ax.scatter(bx[bx > 0], by[bx > 0], s=40, color=CA, ec="white", lw=.5, zorder=3, label="Canada (binned mean)")
    # local-linear fit within the bandwidth on each side
    for side, col in [((x < 0) & (x > -BW), US), ((x > 0) & (x < BW), CA)]:
        b1, b0 = np.polyfit(x[side], y_ba[side], 1)
        xs = np.linspace(x[side].min(), x[side].max(), 20)
        ax.plot(xs, b0 + b1 * xs, color=col, lw=2.2, zorder=4)
    ax.axvline(0, color=INK, lw=1.1, ls=(0, (4, 3)))
    ax.set_title("Burned area at the 49th parallel", fontsize=13, fontweight="bold", loc="left", color=INK)
    ax.set_xlabel("Distance to border (km)   (← US   Canada →)", color=INK2)
    ax.set_ylabel("Burned area per year (%)", color=INK2)
    ax.text(0.5, 0.92, "RD jump n.s.  (p = 0.61)", transform=ax.transAxes,
            ha="center", fontsize=9.5, color=INK2)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
    ax.tick_params(colors=INK2); ax.grid(True, color=GRID, lw=.6)
    ax.legend(frameon=False, fontsize=9.5)
    os.makedirs(C.RESULTS_DIR, exist_ok=True)
    fig.savefig(os.path.join(C.RESULTS_DIR, "fig_burned_rdplot.png"),
                dpi=200, facecolor=SURF, bbox_inches="tight")
    plt.close(fig)
    print("\nwrote results/fig_burned_rdplot.png")


if __name__ == "__main__":
    main()
