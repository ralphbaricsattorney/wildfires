"""
Discrete figures (one chart per image), clean and minimal.

  results/fig1_satellite_burned.png   satellite burned area — continuous at border
  results/fig2_gov_ignition.png       government records — US vs Canada
  results/fig3_recordkeeping_ratio.png  US/Canada ratio: all fires vs >=200 ha
  results/fig4_three_outcomes.png     US/Canada ratio across the three outcomes
"""
import os
import sys

import numpy as np
import pandas as pd
import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import config as C

US, CA, MUTED, INK, INK2, GRID, SURF = (
    "#2a78d6", "#008300", "#898781", "#0b0b0b", "#52514e", "#e1e0d9", "#fcfcfb")


def _style(ax):
    ax.set_facecolor(SURF)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
    ax.tick_params(colors=INK2, labelsize=10)
    ax.title.set_color(INK)


def _save(fig, name):
    os.makedirs(C.RESULTS_DIR, exist_ok=True)
    p = os.path.join(C.RESULTS_DIR, name)
    fig.savefig(p, dpi=200, facecolor=SURF, bbox_inches="tight")
    plt.close(fig)
    print("wrote", p)


def binned(df, val, step=10):
    d = df.dropna(subset=[val, "dist_km"]).copy()
    d["b"] = pd.cut(d.dist_km, np.arange(-150, 151, step))
    return (d.groupby("b", observed=True)
             .agg(dist=("dist_km", "mean"), v=(val, "mean")).reset_index(drop=True))


def main():
    grid = gpd.read_file(C.GRID_FILE)[["cell_id", "treat", "dist_km"]]

    # ---- fig1: satellite burned area ----
    ba = pd.read_csv(C.OUTCOME_EE_FILE).groupby("cell_id").burned_frac.mean().reset_index()
    g = binned(grid.merge(ba, on="cell_id"), "burned_frac")
    fig, ax = plt.subplots(figsize=(6.4, 4.4)); _style(ax)
    ax.scatter(g[g.dist < 0].dist, g[g.dist < 0].v * 100, s=38, color=US, ec="white", lw=.5, label="US")
    ax.scatter(g[g.dist > 0].dist, g[g.dist > 0].v * 100, s=38, color=CA, ec="white", lw=.5, label="Canada")
    ax.axvline(0, color=INK, lw=1.1, ls=(0, (4, 3)))
    ax.set_title("Satellite burned area", fontsize=13, fontweight="bold", loc="left")
    ax.set_xlabel("Distance to border (km)", color=INK2); ax.set_ylabel("Burned area /yr (%)", color=INK2)
    ax.grid(True, color=GRID, lw=.7); ax.legend(frameon=False, fontsize=10)
    _save(fig, "fig1_satellite_burned.png")

    # ---- fig2: government ignition density ----
    gov = pd.read_csv(os.path.join(C.DATA_DIR, "gov", "gov_ignition.csv"))
    g = binned(gov, "gov_ign_density", step=15)
    fig, ax = plt.subplots(figsize=(6.4, 4.4)); _style(ax)
    ax.scatter(g[g.dist < 0].dist, g[g.dist < 0].v, s=38, color=US, ec="white", lw=.5, label="US (FPA-FOD)")
    ax.scatter(g[g.dist > 0].dist, g[g.dist > 0].v, s=38, color=CA, ec="white", lw=.5, label="Canada (CNFDB)")
    ax.axvline(0, color=INK, lw=1.1, ls=(0, (4, 3)))
    ax.set_title("Government fire records", fontsize=13, fontweight="bold", loc="left")
    ax.set_xlabel("Distance to border (km)", color=INK2); ax.set_ylabel("Fires /km² /yr", color=INK2)
    ax.grid(True, color=GRID, lw=.7); ax.legend(frameon=False, fontsize=10)
    _save(fig, "fig2_gov_ignition.png")

    # ---- fig3: record-keeping ratio (all vs matched) ----
    res = pd.read_csv(os.path.join(C.RESULTS_DIR, "gov_vs_satellite.csv"))
    ratios = [res.iloc[0].us_near / res.iloc[0].ca_near, res.iloc[1].us_near / res.iloc[1].ca_near]
    fig, ax = plt.subplots(figsize=(5.2, 4.4)); _style(ax)
    ax.bar([0, 1], ratios, width=.55, color=[MUTED, CA])
    ax.axhline(1, color=INK, lw=1, ls=(0, (4, 3)))
    for x, r in zip([0, 1], ratios):
        ax.text(x, r + .1, f"{r:.1f}×", ha="center", color=INK, fontsize=13, fontweight="bold")
    ax.set_xticks([0, 1]); ax.set_xticklabels(["All fires", "≥200 ha"], fontsize=11, color=INK)
    ax.set_ylim(0, 4.4); ax.set_ylabel("US ÷ Canada", color=INK2)
    ax.set_title("Matching the size floor removes the gap", fontsize=13, fontweight="bold", loc="left")
    ax.grid(True, axis="y", color=GRID, lw=.7)
    _save(fig, "fig3_recordkeeping_ratio.png")

    # ---- fig4: three outcomes, US/Canada ----
    t = pd.read_csv(os.path.join(C.RESULTS_DIR, "three_outcome_rd.csv"))
    labels = ["Wildfire\nburned area", "Fire\nactivity", "Prescribed\nfire"]
    vals = t.us_over_ca.tolist()
    fig, ax = plt.subplots(figsize=(5.6, 4.4)); _style(ax)
    ax.bar([0, 1, 2], vals, width=.6, color=[US, US, CA])
    ax.axhline(1, color=INK, lw=1, ls=(0, (4, 3)))
    for x, v in zip([0, 1, 2], vals):
        ax.text(x, v + .1, f"{v:.1f}×", ha="center", color=INK, fontsize=12, fontweight="bold")
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(labels, fontsize=10, color=INK)
    ax.set_ylabel("US ÷ Canada (near border)", color=INK2)
    ax.set_ylim(0, max(vals) * 1.25)
    ax.set_title("Only prescribed fire differs", fontsize=13, fontweight="bold", loc="left")
    ax.grid(True, axis="y", color=GRID, lw=.7)
    _save(fig, "fig4_three_outcomes.png")


if __name__ == "__main__":
    main()
