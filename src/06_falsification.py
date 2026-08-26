"""
Step 6 — Falsification & robustness. This is where a border RD lives or dies.

Runs, for BOTH outcomes:
  1. Covariate continuity ("balance") tests -- each covariate as a placebo
     OUTCOME. Natural covariates jumping => broken design. Human covariates
     jumping => the human landscape is part of the compound treatment.
  2. Placebo cutoffs -- fake borders N/S of the real one; effects should vanish.
  3. Bandwidth sensitivity -- sweep manual bandwidths.
  4. Donut RD -- drop units within DONUT_KM of the line.

Outputs CSVs under results/.
"""
import os
import sys

import numpy as np
import pandas as pd
from rdrobust import rdrobust

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import config as C


def _rd_point(y, x, c=0.0, h=None, cluster=None):
    kw = dict(y=y, x=x, c=c, vce="hc1")
    if h is not None:
        kw["h"] = h
    if cluster is not None:
        kw["cluster"] = cluster
    r = rdrobust(**kw)
    last = lambda o: float(np.asarray(o).ravel()[-1])
    return last(r.coef.values), last(r.se.values), last(r.pv.values)


def covariate_balance(df):
    rows = []
    covs = C.COVARIATES_NATURAL + C.COVARIATES_HUMAN
    for cov in covs:
        if cov not in df or df[cov].dropna().empty:
            continue
        d = df.dropna(subset=[cov, "dist_km"])
        coef, se, pv = _rd_point(d[cov].values, d["dist_km"].values)
        rows.append({
            "covariate": cov,
            "kind": "natural" if cov in C.COVARIATES_NATURAL else "human",
            "jump": coef, "se": se, "pv": pv,
            "flag": "JUMP" if pv < 0.05 else "",
        })
    return pd.DataFrame(rows)


def placebo_cutoffs(df, outcome):
    rows = [{"offset_km": 0, **_named(_rd_point(*_yx(df, outcome)))}]
    for off in C.PLACEBO_OFFSETS_KM:
        # Restrict to the side of the real border so we don't straddle treatment.
        side = df[df["dist_km"] > 0] if off > 0 else df[df["dist_km"] < 0]
        d = side.dropna(subset=[outcome, "dist_km"])
        if len(d) < 40:
            continue
        try:
            rows.append({"offset_km": off,
                         **_named(_rd_point(d[outcome].values, d["dist_km"].values, c=off))})
        except Exception as e:
            rows.append({"offset_km": off, "coef": np.nan, "se": np.nan, "pv": np.nan})
    return pd.DataFrame(rows)


def bandwidth_sweep(df, outcome):
    rows = []
    y, x = _yx(df, outcome)
    for h in C.BANDWIDTHS_KM:
        try:
            rows.append({"bandwidth_km": h, **_named(_rd_point(y, x, h=h))})
        except Exception:
            rows.append({"bandwidth_km": h, "coef": np.nan, "se": np.nan, "pv": np.nan})
    return pd.DataFrame(rows)


def donut_rd(df, outcome):
    d = df[df["dist_km"].abs() >= C.DONUT_KM]
    y, x = _yx(d, outcome)
    return pd.DataFrame([{"donut_km": C.DONUT_KM, **_named(_rd_point(y, x))}])


def _yx(df, outcome):
    d = df.dropna(subset=[outcome, "dist_km"])
    return d[outcome].values, d["dist_km"].values


def _named(t):
    return {"coef": t[0], "se": t[1], "pv": t[2]}


def main():
    df = pd.read_csv(C.ANALYSIS_FILE)
    os.makedirs(C.RESULTS_DIR, exist_ok=True)

    bal = covariate_balance(df)
    bal.to_csv(f"{C.RESULTS_DIR}/covariate_balance.csv", index=False)
    print("\nCovariate balance (jumps at the real border):")
    print(bal.to_string(index=False))
    jumped = bal[(bal.kind == "natural") & (bal.flag == "JUMP")]
    if len(jumped):
        print("\n  WARNING: natural covariates jump at the border -> continuity "
              "assumption in doubt for:", list(jumped.covariate))

    for var in ["burned_frac", "ignition_density"]:
        pc = placebo_cutoffs(df, var)
        pc.to_csv(f"{C.RESULTS_DIR}/placebo_{var}.csv", index=False)
        bw = bandwidth_sweep(df, var)
        bw.to_csv(f"{C.RESULTS_DIR}/bandwidth_{var}.csv", index=False)
        dn = donut_rd(df, var)
        dn.to_csv(f"{C.RESULTS_DIR}/donut_{var}.csv", index=False)
        print(f"\n[{var}] placebo cutoffs:\n{pc.to_string(index=False)}")
        print(f"[{var}] bandwidth sweep:\n{bw.to_string(index=False)}")
        print(f"[{var}] donut:\n{dn.to_string(index=False)}")


if __name__ == "__main__":
    main()
