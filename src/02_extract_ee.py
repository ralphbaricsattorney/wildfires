"""
Step 2 — Extract the burned-area outcome AND the raster covariates from Google
Earth Engine, aggregated to the grid cells. One consistent global product per
variable, applied identically on both sides of the border (the whole point).

Outputs:
  config.OUTCOME_EE_FILE  -> per cell x year: burned_area_km2, burned_frac
  config.COVARIATES_FILE  -> per cell (time-averaged): climate, terrain, human

Prereqs:
  pip install earthengine-api geemap
  earthengine authenticate
  set config.EE_PROJECT

Products (all single-method, cross-border-consistent):
  Burned area   MODIS/061/MCD64A1        500 m
  Climate       NASA/ORNL/DAYMET_V4      1 km   (covers all of North America)
  Aridity/VPD   IDAHO_EPSCOR/TERRACLIMATE ~4 km
  Elevation     COPERNICUS/DEM/GLO30     30 m
  Land cover    MODIS/061/MCD12Q1        500 m
  Population    JRC GHSL / CIESIN GPWv411 ~1 km  (GHS-POP preferred)
  Nightlights   NOAA VIIRS DNB annual    ~500 m
  Lightning:    NOT in EE with cross-border coverage -> pulled separately
                (Vaisala NALDN is commercial; see README). Left as TODO here.
"""
import os
import sys

import ee
import numpy as np
import pandas as pd
import geopandas as gpd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import config as C


def init_ee():
    ee.Initialize(project=C.EE_PROJECT)


def grid_to_featurecollection():
    """Load the grid and convert to an EE FeatureCollection (WGS84)."""
    grid = gpd.read_file(C.GRID_FILE).to_crs(C.WGS84)
    feats = []
    for _, row in grid.iterrows():
        geom = ee.Geometry(row.geometry.__geo_interface__)
        feats.append(ee.Feature(geom, {"cell_id": int(row.cell_id)}))
    return ee.FeatureCollection(feats), grid


def extract_burned_area(fc):
    """Per cell x year: burned area (km2). MCD64A1 BurnDate>0 => burned pixel."""
    records = []
    for year in range(C.START_YEAR, C.END_YEAR + 1):
        img = (
            ee.ImageCollection("MODIS/061/MCD64A1")
            .filterDate(f"{year}-01-01", f"{year}-12-31")
            .select("BurnDate")
            .max()  # a pixel burned this year if any month has BurnDate>0
        )
        burned = img.gt(0).multiply(ee.Image.pixelArea()).rename("burned_m2")
        stats = burned.reduceRegions(
            collection=fc, reducer=ee.Reducer.sum(), scale=500
        )
        for f in stats.getInfo()["features"]:
            p = f["properties"]
            records.append(
                {"cell_id": p["cell_id"], "year": year,
                 "burned_area_km2": p.get("sum", 0) / 1e6}
            )
        print(f"  burned area {year} done")
    return pd.DataFrame(records)


def extract_covariates(fc):
    """Time-averaged covariates per cell (natural + human)."""
    yr0, yr1 = C.START_YEAR, C.END_YEAR

    daymet = (
        ee.ImageCollection("NASA/ORNL/DAYMET_V4")
        .filterDate(f"{yr0}-01-01", f"{yr1}-12-31")
    )
    tmean = daymet.select("tmax").merge(daymet.select("tmin")).mean().rename("tmean")
    precip = daymet.select("prcp").mean().rename("precip")

    terra = (
        ee.ImageCollection("IDAHO_EPSCOR/TERRACLIMATE")
        .filterDate(f"{yr0}-01-01", f"{yr1}-12-31")
    )
    vpd = terra.select("vpd").mean().rename("vpd")

    elevation = ee.Image("COPERNICUS/DEM/GLO30").select("DEM").rename("elevation")

    # Land cover: fraction of cell that is forest (IGBP classes 1-5).
    lc = ee.ImageCollection("MODIS/061/MCD12Q1").filterDate(
        f"{yr0}-01-01", f"{yr0}-12-31"
    ).first().select("LC_Type1")
    forest = lc.lte(5).And(lc.gte(1)).rename("landcover_forest_frac")

    # Human: population (GHS-POP), nightlights (VIIRS DNB annual).
    pop = ee.Image("JRC/GHSL/P2023A/GHS_POP/2020").rename("population")
    lights = (
        ee.ImageCollection("NOAA/VIIRS/DNB/ANNUAL_V22")
        .filterDate(f"{yr0}-01-01", f"{yr1}-12-31")
        .select("average").mean().rename("nightlights")
    )

    stack = (
        tmean.addBands([precip, vpd, elevation, forest, pop, lights])
    )
    stats = stack.reduceRegions(
        collection=fc, reducer=ee.Reducer.mean(), scale=1000
    )
    rows = []
    for f in stats.getInfo()["features"]:
        p = f["properties"]
        rows.append({
            "cell_id": p["cell_id"],
            "tmean": p.get("tmean"), "precip": p.get("precip"),
            "vpd": p.get("vpd"), "elevation": p.get("elevation"),
            "landcover_forest_frac": p.get("landcover_forest_frac"),
            "population": p.get("population"), "nightlights": p.get("nightlights"),
        })
    df = pd.DataFrame(rows)
    # road_density (GRIP4) and wui_frac (Global WUI 2020) are not EE-native;
    # join them in 03_assemble.py from downloaded rasters. See README.
    df["road_density"] = np.nan
    df["wui_frac"] = np.nan
    df["lightning"] = np.nan
    return df


if __name__ == "__main__":
    init_ee()
    fc, _ = grid_to_featurecollection()
    ba = extract_burned_area(fc)
    grid = gpd.read_file(C.GRID_FILE)[["cell_id", "area_km2"]]
    ba = ba.merge(grid, on="cell_id")
    ba["burned_frac"] = ba["burned_area_km2"] / ba["area_km2"]
    ba.to_csv(C.OUTCOME_EE_FILE, index=False)
    print(f"Wrote {C.OUTCOME_EE_FILE}")

    cov = extract_covariates(fc)
    cov.to_csv(C.COVARIATES_FILE, index=False)
    print(f"Wrote {C.COVARIATES_FILE}")
