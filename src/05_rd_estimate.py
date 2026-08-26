"""
Step 5 — The two Regression Discontinuity estimates.

TWO SEPARATE ANALYSES (as specified):
  (A) burned_frac        ~ RD at the 49th parallel
  (B) ignition_density   ~ RD at the 49th parallel

Running variable: dist_km (signed distance to the border; cutoff = 0).
By construction dist_km > 0 is Canada and < 0 is US, and treat=1 is US, so the
RD "jump" is estimated as (US side) - (Canada side) at the border.

Method:
  - Local-polynomial RD with data-driven MSE-optimal bandwidth and robust
    bias-corrected inference (Calonico, Cattaneo & Titiunik 2014), via rdrobust.
  - Spatial autocorrelation: rdrobust's plug-in SEs assume independence, which
    OVERSTATES precision here. We (i) cluster by longitude bins along the border
    as a first correction, and (ii) flag that a proper Conley (1999) spatial-HAC
    SE should be computed for the final estimate (see conley_se() stub + README).

This is a 1D (distance) specification. The 2D (lat/lon boundary-point) spec of
Keele & Titiunik (2015) is the recommended complement -- see 2d_boundary_rd()
stub at the bottom.

  pip install rdrobust
"""
import os
import sys

import numpy as np
import pandas as pd
from rdrobust import rdrobust, rdplot

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import config as C

OUTCOMES = {
    "burned_frac": "Burned-area fraction (MCD64A1 500 m)",
    "ignition_density": "Ignition density (FIRMS VIIRS 375 m detections / km^2)",
}


def _cluster_ids(df, bin_km=25.0):
    """Crude spatial clusters: bins of longitude along the border."""
    lon_bin = ((df["lon"] - C.LON_MIN) / (bin_km / 78.0)).astype(int)  # ~78 km/deg lon @49N
    return lon_bin.values


def run_rd(df, outcome, cutoff=0.0, bandwidth=None):
    d = df.dropna(subset=[outcome, "dist_km"]).copy()
    y = d[outcome].values
    x = d["dist_km"].values
    clust = _cluster_ids(d)
    kwargs = dict(y=y, x=x, c=cutoff, vce="hc1", cluster=clust)
    if bandwidth is not None:
        kwargs["h"] = bandwidth
    res = rdrobust(**kwargs)
    return res


def _last(obj):
    """rdrobust returns 1-col DataFrames indexed [Conventional, Bias-Corrected,
    Robust]; take the Robust (last) row's scalar value."""
    return float(np.asarray(obj).ravel()[-1])


def summarize(res, label):
    coef = _last(res.coef.values)
    se = _last(res.se.values)
    pv = _last(res.pv.values)
    ci = np.asarray(res.ci.values)[-1].tolist()
    bw = float(np.asarray(res.bws.values)[0, 0])
    n = int(np.asarray(res.N_h.values).sum()) if hasattr(res, "N_h") else None
    print(f"\n=== {label} ===")
    print(f"  RD estimate (US - Canada at border): {coef:.5g}")
    print(f"  Robust SE: {se:.5g}   p = {pv:.4g}   95% CI: [{ci[0]:.5g}, {ci[1]:.5g}]")
    print(f"  MSE-optimal bandwidth: {bw:.1f} km   effective N: {n}")
    return {"outcome": label, "coef": coef, "se": se, "pv": pv,
            "ci_lo": ci[0], "ci_hi": ci[1], "bw_km": bw, "n_eff": n}


def conley_se(df, outcome, cutoff=0.0):
    """
    TODO: proper Conley (1999) spatial-HAC standard errors.
    Recommended path: export residuals + coordinates and use the R package
    `conleyreg`, or `spatial_hac` in Python, with a distance cutoff ~ the RD
    bandwidth. Left as a stub because the choice of spatial kernel bandwidth is
    a modeling decision (Lehner, "A Note on Spatial RDDs").
    """
    raise NotImplementedError("See README: compute Conley SE for the final estimate.")


def main():
    df = pd.read_csv(C.ANALYSIS_FILE)
    rows = []
    for var, label in OUTCOMES.items():
        res = run_rd(df, var)
        rows.append(summarize(res, label))
        try:
            rdplot(y=df[var].values, x=df["dist_km"].values, c=0.0,
                   title=label, x_label="Signed distance to 49th parallel (km)")
        except Exception as e:
            print(f"  (rdplot skipped: {e})")

    import os
    os.makedirs(C.RESULTS_DIR, exist_ok=True)
    out = pd.DataFrame(rows)
    out.to_csv(f"{C.RESULTS_DIR}/rd_estimates.csv", index=False)
    print(f"\nWrote {C.RESULTS_DIR}/rd_estimates.csv")


# ---------------------------------------------------------------------------
def two_d_boundary_rd():
    """
    Complement (Keele & Titiunik 2015): treat the border as a set of points,
    estimate a local effect at each boundary point using 2D coordinates, then
    map/aggregate the curve of effects. Implement with rdrobust at discrete
    longitudes (subset to a lon window around each point) or a bivariate local
    polynomial. Left as a documented extension.
    """
    raise NotImplementedError


if __name__ == "__main__":
    main()
