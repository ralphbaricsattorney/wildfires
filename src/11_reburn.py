"""
Does US prescribed burning have a chance to prevent catastrophe? The precondition
is ENCOUNTER: a fuel treatment only matters if a later wildfire actually burns
through it. This measures the treatment x subsequent-wildfire overlap near the
border (keyless, ArcGIS REST).

  MTBS wildfire perimeters (fire_type='Wildfire', 2012-2023)  [layer 63]
  FACTS prescribed-burn treatments (burning activities, w/ fiscal year) [layer 15]

Reports:
  - encounter rate = (wildfire area that overlaps a PRIOR treatment) / wildfire area
  - treatment exposure = (treatment area later reburned by wildfire) / treatment area

NOTE: this tests encounter, not severity reduction. A full "treatments burn at
lower severity" test needs MTBS/Landsat dNBR severity rasters (GEE or raster
download), which are not cleanly keyless here — flagged as the remaining gap.

Output: results/reburn_overlap.csv
"""
import os
import sys
import time

import numpy as np
import pandas as pd
import geopandas as gpd
import requests
from shapely.geometry import Polygon
from shapely.ops import unary_union

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import config as C

MTBS = "https://apps.fs.usda.gov/arcx/rest/services/EDW/EDW_MTBS_01/MapServer/63/query"
FACTS = ("https://apps.fs.usda.gov/arcx/rest/services/EDW/"
         "EDW_HazardousFuelsTreatments_01/MapServer/15/query")
BBOX = f"{C.LON_MIN},47.6,{C.LON_MAX},49.05"


def rings_to_geom(rings):
    try:
        polys = [Polygon(r) for r in rings if len(r) >= 4]
        g = unary_union(polys).buffer(0)
        return g if not g.is_empty else None
    except Exception:
        return None


def fetch(url, where, out_fields):
    rows, offset, page = [], 0, 2000
    while True:
        params = {
            "where": where, "geometry": BBOX, "geometryType": "esriGeometryEnvelope",
            "inSR": "4326", "spatialRel": "esriSpatialRelIntersects",
            "outFields": out_fields, "returnGeometry": "true",
            "geometryPrecision": "5", "outSR": "4326",
            "resultOffset": offset, "resultRecordCount": page, "f": "json",
        }
        for _ in range(6):
            d = requests.get(url, params=params, timeout=120).json()
            if "error" not in d:
                break
            time.sleep(10)
        feats = d.get("features", [])
        for f in feats:
            g = rings_to_geom((f.get("geometry") or {}).get("rings", []))
            if g is not None:
                rows.append({**f["attributes"], "geometry": g})
        if len(feats) < page:
            break
        offset += page
    return gpd.GeoDataFrame(rows, geometry="geometry", crs=C.WGS84)


def main():
    print("Fetching MTBS wildfire perimeters 2012-2023 ...")
    wf = fetch(MTBS, "fire_type='Wildfire' AND year>=2012 AND year<=2023", "year,acres")
    print(f"  {len(wf)} wildfire perimeters")
    print("Fetching FACTS prescribed-burn treatments ...")
    tr = fetch(FACTS, "(activity LIKE '%Burn%' OR activity LIKE '%burn%') "
                      "AND fy_planned_or_accomplished>=2005 AND fy_planned_or_accomplished<=2023",
               "fy_planned_or_accomplished,gis_acres")
    tr = tr.rename(columns={"fy_planned_or_accomplished": "fy"})
    print(f"  {len(tr)} treatment polygons")

    wf = wf.to_crs(C.ALBERS_CRS); tr = tr.to_crs(C.ALBERS_CRS)
    wf["wf_area"] = wf.geometry.area

    # For each wildfire, area overlapping treatments completed BEFORE it.
    reburn_area = 0.0
    tr_sind = tr.sindex
    for _, w in wf.iterrows():
        cand = list(tr_sind.query(w.geometry, predicate="intersects"))
        if not cand:
            continue
        prior = tr.iloc[cand]
        prior = prior[prior.fy < w.year]
        if len(prior):
            inter = prior.geometry.intersection(w.geometry)
            reburn_area += inter.area.sum()

    total_wf = wf.wf_area.sum()
    KM2 = 1e6
    enc = reburn_area / total_wf if total_wf else 0
    print("\n================  REBURN / ENCOUNTER  ================")
    print(f"  total US near-border wildfire area 2012-2023: {total_wf/KM2:,.0f} km²")
    print(f"  of which overlapped a PRIOR fuel treatment:   {reburn_area/KM2:,.0f} km²")
    print(f"  >>> encounter rate = {100*enc:.2f}% of wildfire area had prior treatment")
    print(f"  (treatment polygons: {len(tr)}, wildfires: {len(wf)})")

    os.makedirs(C.RESULTS_DIR, exist_ok=True)
    pd.DataFrame([{
        "wildfire_km2": total_wf / KM2, "reburn_treated_km2": reburn_area / KM2,
        "encounter_rate_pct": 100 * enc, "n_wildfires": len(wf), "n_treatments": len(tr),
    }]).to_csv(os.path.join(C.RESULTS_DIR, "reburn_overlap.csv"), index=False)
    print(f"\nWrote {C.RESULTS_DIR}/reburn_overlap.csv")


if __name__ == "__main__":
    main()
