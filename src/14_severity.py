"""
EFFECTIVENESS TEST: do wildfires burn at LOWER severity on ground that was
prescribe-burned beforehand?

For each MTBS wildfire (2012-2018, the MTBS-severity coverage window) that
overlaps a PRIOR FACTS prescribed burn (fy < fire year), pull the MTBS thematic
burn-severity raster (Planetary Computer, 30 m, keyless) and compare, WITHIN
that same fire (terrain/weather held ~constant):
    burned pixels INSIDE the prior treatment   vs   burned pixels OUTSIDE.

MTBS thematic classes: 1 unburned-to-low, 2 low, 3 moderate, 4 high,
5 increased greenness, 6 non-mapping. Burned = {1,2,3,4}; high = 4; mod+high = {3,4}.

Output: results/severity_treated_vs_untreated.csv  (per fire + pooled)
"""
import os
import sys
import importlib.util

os.environ.setdefault("GDAL_HTTP_MAX_RETRY", "5")
os.environ.setdefault("GDAL_HTTP_RETRY_DELAY", "2")

import time

import numpy as np
import pandas as pd
import geopandas as gpd
import requests
import pystac_client
import planetary_computer as pc
import odc.stac
from rasterio.features import rasterize

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import config as C

# reuse REST endpoints + geometry helper from 11_reburn
_spec = importlib.util.spec_from_file_location(
    "reburn11", os.path.join(os.path.dirname(__file__), "11_reburn.py"))
rb = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(rb)

BBOX = f"{C.LON_MIN},47.6,{C.LON_MAX},49.05"


def robust_fetch(url, where, out_fields, cache):
    """Paginated REST fetch, resilient to 504/HTML/timeouts, cached to disk."""
    if os.path.exists(cache):
        print(f"  (cache) {cache}")
        return gpd.read_file(cache)
    rows, offset, page = [], 0, 1000
    while True:
        params = {"where": where, "geometry": BBOX, "geometryType": "esriGeometryEnvelope",
                  "inSR": "4326", "spatialRel": "esriSpatialRelIntersects",
                  "outFields": out_fields, "returnGeometry": "true", "geometryPrecision": "5",
                  "outSR": "4326", "resultOffset": offset, "resultRecordCount": page, "f": "json"}
        d = None
        for attempt in range(8):
            try:
                r = requests.get(url, params=params, timeout=180)
                if r.status_code == 200 and r.headers.get("content-type", "").startswith("application/json"):
                    d = r.json()
                    if "error" not in d:
                        break
            except Exception:
                pass
            time.sleep(5 * (attempt + 1))  # backoff for 504 / overload
        if d is None or "error" in d:
            raise RuntimeError(f"REST fetch failed after retries at offset {offset}")
        feats = d.get("features", [])
        for f in feats:
            g = rb.rings_to_geom((f.get("geometry") or {}).get("rings", []))
            if g is not None:
                rows.append({**f["attributes"], "geometry": g})
        if len(feats) < page:
            break
        offset += page
    gdf = gpd.GeoDataFrame(rows, geometry="geometry", crs=C.WGS84)
    gdf.to_file(cache, driver="GPKG")
    return gdf

STAC = "https://planetarycomputer.microsoft.com/api/stac/v1"
SEV_CRS = "EPSG:5070"   # MTBS mosaics are CONUS Albers
YEAR0, YEAR1 = 2012, 2018


def severity_for_fire(cat, fire_geom_wgs, year):
    """Load MTBS thematic severity clipped to the fire bbox for `year`."""
    b = fire_geom_wgs.bounds  # minx,miny,maxx,maxy (lon/lat)
    items = cat.search(collections=["mtbs"], bbox=list(b),
                       datetime=f"{year}-01-01/{year}-12-31").item_collection()
    if not items:
        return None
    ds = odc.stac.load(items, bands=["burn-severity"], bbox=list(b),
                       crs=SEV_CRS, resolution=30, chunks={})
    da = ds[list(ds.data_vars)[0]].isel(time=0)
    return da


def main():
    cat = pystac_client.Client.open(STAC, modifier=pc.sign_inplace)

    print("Fetching wildfires 2012-2018 + prior prescribed burns (cached) ...")
    gov = os.path.join(C.DATA_DIR, "gov")
    wf = robust_fetch(rb.MTBS, f"fire_type='Wildfire' AND year>={YEAR0} AND year<={YEAR1}",
                      "year,acres", os.path.join(gov, "sev_wildfires.gpkg"))
    tr = robust_fetch(rb.FACTS, "(activity LIKE '%Burn%' OR activity LIKE '%burn%') "
                                f"AND fy_planned_or_accomplished>=2005 AND fy_planned_or_accomplished<={YEAR1}",
                      "fy_planned_or_accomplished,gis_acres", os.path.join(gov, "sev_treatments.gpkg"))
    tr = tr.rename(columns={"fy_planned_or_accomplished": "fy"})
    print(f"  {len(wf)} wildfires, {len(tr)} treatments")

    tr_alb = tr.to_crs(SEV_CRS)
    tr_sind = tr_alb.sindex

    rows = []
    for _, w in wf.iterrows():
        wgeom_wgs = gpd.GeoSeries([w.geometry], crs=C.WGS84).iloc[0]
        wgeom_alb = gpd.GeoSeries([w.geometry], crs=C.WGS84).to_crs(SEV_CRS).iloc[0]
        # prior treatments intersecting this fire
        cand = list(tr_sind.query(wgeom_alb, predicate="intersects"))
        prior = tr_alb.iloc[cand]
        prior = prior[prior.fy < w.year]
        if len(prior) == 0:
            continue
        da = severity_for_fire(cat, wgeom_wgs, int(w.year))
        if da is None:
            continue
        sev = da.values.astype("int16")
        gb = da.odc.geobox
        fire_mask = rasterize([(wgeom_alb, 1)], out_shape=gb.shape,
                              transform=gb.transform, fill=0, dtype="uint8").astype(bool)
        tr_mask = rasterize([(g, 1) for g in prior.geometry], out_shape=gb.shape,
                            transform=gb.transform, fill=0, dtype="uint8").astype(bool)
        burned = fire_mask & np.isin(sev, [1, 2, 3, 4])
        bt = burned & tr_mask      # burned + prior-treated
        bu = burned & ~tr_mask     # burned + untreated
        if bt.sum() < 50 or bu.sum() < 50:  # need both groups present in this fire
            continue

        def stats(mask):
            s = sev[mask]
            return dict(n=int(mask.sum()),
                        high=float(np.mean(s == 4)),
                        modhigh=float(np.mean(s >= 3)),
                        mean_class=float(s.mean()))
        st, su = stats(bt), stats(bu)
        rows.append({"year": int(w.year), "n_treated_px": st["n"], "n_untreated_px": su["n"],
                     "high_treated": st["high"], "high_untreated": su["high"],
                     "modhigh_treated": st["modhigh"], "modhigh_untreated": su["modhigh"]})
        print(f"  fire {w.year}: treated {st['n']}px high {st['high']:.2f} | "
              f"untreated {su['n']}px high {su['high']:.2f}")

    if not rows:
        print("No fires with both treated and untreated burned pixels found.")
        return
    df = pd.DataFrame(rows)
    os.makedirs(C.RESULTS_DIR, exist_ok=True)
    df.to_csv(os.path.join(C.RESULTS_DIR, "severity_treated_vs_untreated.csv"), index=False)

    # pooled, pixel-weighted
    tw = (df.high_treated * df.n_treated_px).sum() / df.n_treated_px.sum()
    uw = (df.high_untreated * df.n_untreated_px).sum() / df.n_untreated_px.sum()
    twm = (df.modhigh_treated * df.n_treated_px).sum() / df.n_treated_px.sum()
    uwm = (df.modhigh_untreated * df.n_untreated_px).sum() / df.n_untreated_px.sum()
    # within-fire paired difference (treated - untreated), fire-weighted equally
    paired_high = (df.high_treated - df.high_untreated).mean()
    print("\n================  SEVERITY: TREATED vs UNTREATED (within wildfires)  ================")
    print(f"  fires compared: {len(df)}   treated px {df.n_treated_px.sum():,}   untreated px {df.n_untreated_px.sum():,}")
    print(f"  HIGH-severity fraction   treated {tw:.3f}   untreated {uw:.3f}   (treated - untreated = {tw-uw:+.3f})")
    print(f"  MOD+HIGH fraction        treated {twm:.3f}   untreated {uwm:.3f}   ({twm-uwm:+.3f})")
    print(f"  within-fire mean paired diff (high): {paired_high:+.3f}")
    print("  (negative = prescribed burning associated with LOWER wildfire severity)")


if __name__ == "__main__":
    main()
