# Wildfire prevalence at the US/Canada border — a Geographic Regression Discontinuity

Estimate the effect of the US-vs-Canada jurisdiction/policy regime on wildfire by
treating the **49th parallel** as a spatial regression discontinuity (RD). The
study now runs **three separate outcomes** side by side:

1. **Wildfire burned-area fraction** — satellite MODIS MCD64A1 (500 m)
2. **Fire activity** — satellite MODIS MOD14A2 active fire (1 km)
3. **Prescribed-fire density** — intentional burning (US FACTS vs Canada CNFDB)

plus a **government-record comparison** (US FPA-FOD vs Canada CNFDB) used to
*measure* the record-keeping bias that would otherwise contaminate a naive
cross-border comparison.

> **Headline (see [Results summary](#results-summary)):** measured with one
> consistent satellite instrument, the two sides burn **about the same amount of
> real fire** at the border. The dramatic "US burns more" signal in the national
> databases is **~entirely a record-keeping artifact**. The one genuine US>Canada
> difference is **intentional prescribed burning** — real, but modest, and
> geographically concentrated.

## Acquisition path: keyless, via Microsoft Planetary Computer

Everything here pulls from **Planetary Computer + open government APIs with no
credentials** (no Earth Engine login, no FIRMS key). The Earth-Engine / FIRMS-API
scripts (`src/02_extract_ee.py`, `src/03_fetch_firms.py`) are kept as a
higher-fidelity alternative if you authenticate.

**Why MOD14A2 instead of FIRMS VIIRS for fire activity:** FIRMS VIIRS (375 m)
needs a personal map key emailed to the requester. To stay keyless we substitute
MODIS MOD14A2 8-day active fire (1 km) from Planetary Computer. Tradeoff: coarser
(1 km, 8-day) so it detects fewer small/short fires. The measure is
*fire-pixel-periods per km² per year* — a fire-activity density, not a literal
ignition count.

## Why the 49th parallel, and why satellite data

- The 49th parallel is an **arbitrary astronomical line** (Convention of 1818 /
  Oregon Treaty 1846) that ignores terrain — it cuts through continuous ecosystems,
  so *only jurisdiction changes at the cut*. The eastern water boundary (Great
  Lakes, St. Lawrence) follows natural features that create their own ecological
  discontinuities and is **excluded**.
- The US and Canada measure fire with **different instruments and reporting
  floors**, so comparing their national databases across the border makes the
  *measurement method* jump at the line and manufactures a fake discontinuity
  (we quantify this — see Results). Outcomes 1–2 therefore use a **single global
  satellite product applied identically on both sides**.

## The compound-treatment caveat (read before interpreting)

The "treatment" is a **bundle** that all switches at the border: federal vs.
provincial Crown land tenure, suppression intensity, response zoning, human-vs-
lightning ignition mix, **and prescribed-burning policy**. An RD estimates the net
effect of the whole bundle, not any one channel. Running the three outcomes
separately is how we begin to unbundle it.

---

## Data elements

Every column used in the analysis, its source, and how it is built. "PC" =
Microsoft Planetary Computer STAC collection (anonymous). All spatial units are
10 km equal-area grid cells within ±150 km of the 49th parallel.

### Design variables — `src/01_build_grid.py`
| Column | Meaning | Unit | How built |
|---|---|---|---|
| `dist_km` | **running variable**: signed distance to 49° N | km | `(lat − 49) × 111.32`; + = Canada, − = US |
| `treat` | treatment indicator | 0/1 | 1 if US side (`lat < 49`) |
| `area_km2` | cell area | km² | equal-area polygon area (≈100) |
| `lon`,`lat` | cell centroid | ° | centroid in WGS84 |

### Outcome 1 — Wildfire burned area (satellite) — `src/02_extract_keyless.py`
- **Source:** MODIS **MCD64A1** v6.1, band `Burn_Date`, 500 m, monthly.
  [PC: `modis-64A1-061`](https://planetarycomputer.microsoft.com/dataset/modis-64A1-061) ·
  [product](https://lpdaac.usgs.gov/products/mcd64a1v061/)
- **Cell value `burned_frac`:** per year, fraction of cell pixels with `Burn_Date>0`, averaged over 2012–2023.

### Outcome 2 — Fire activity (satellite) — `src/02_extract_keyless.py`
- **Source:** MODIS **MOD14A2** v6.1, band `FireMask` (fire = value ≥ 7), 1 km, 8-day.
  [PC: `modis-14A2-061`](https://planetarycomputer.microsoft.com/dataset/modis-14A2-061) ·
  [product](https://lpdaac.usgs.gov/products/mod14a2v061/)
- **Cell value `ignition_density`:** fire-pixel-periods summed per year ÷ area, averaged over years. Keyless proxy for FIRMS VIIRS.

### Outcome 3 — Prescribed fire (intentional burning) — `src/09_prescribed_fetch.py`
- **US:** [USFS Hazardous Fuels Treatments (FACTS)](https://apps.fs.usda.gov/arcx/rest/services/EDW/EDW_HazardousFuelsTreatments_01/MapServer/15) — ArcGIS REST; keep burning activities (broadcast/under/jackpot/pile/site-prep burning, wildlife Rx fire); polygon centroid + `gis_acres`. [Hub page](https://data-usfs.hub.arcgis.com/datasets/f89c9d566f204df899835b2737621458)
- **Canada:** [CNFDB point](https://cwfis.cfs.nrcan.gc.ca/datamart) records flagged `PRESCRIBED == 'PB'` (`SIZE_HA` → acres).
- **Cell value `rx_density`:** prescribed acres ÷ area ÷ years (US cells from FACTS, Canada cells from CNFDB).
- **Asymmetry caveat:** US = dedicated fuels registry; Canada = wildfire DB's prescribed flag (no national Canadian fuels registry), so the Canadian side is a **lower bound**. Not perfectly symmetric.

### Government-record comparison (measures the record-keeping bias) — `src/07_gov_validation.py`
| Dataset | Link | Content used |
|---|---|---|
| **FPA-FOD** 6th ed. (US) | [RDS-2013-0009.6](https://doi.org/10.2737/RDS-2013-0009.6) | ignition points 1992–2020; `FIRE_YEAR`, `FIRE_SIZE`, `NWCG_GENERAL_CAUSE`, `DISCOVERY_DOY` |
| **CNFDB** points (Canada) | [CWFIS Datamart](https://cwfis.cfs.nrcan.gc.ca/datamart) | fire points; `YEAR`, `SIZE_HA`, `CAUSE`, `FIRE_TYPE`, `PRESCRIBED` |
| **CNFDB** large-fire subset (≥200 ha) | same | harmonized-threshold comparison |
| **MTBS** (attempted) | [mtbs.gov](https://www.mtbs.gov/) | national perimeters + `FIRE_TYPE` (download not completed — USGS server throttling) |

### Covariates (harmonized, keyless) — `src/03_covariates_keyless.py`
| Column | Source · PC collection | Res. | Cell value |
|---|---|---|---|
| `elevation` | [Copernicus GLO-30 DEM](https://planetarycomputer.microsoft.com/dataset/cop-dem-glo-30) | 30 m | mean |
| `landcover_forest_frac` | [ESA WorldCover](https://planetarycomputer.microsoft.com/dataset/esa-worldcover) | 10 m | fraction class 10 (tree) |
| `tmean`, `precip` | [Daymet v4 annual](https://planetarycomputer.microsoft.com/dataset/daymet-annual-na) | 1 km | window mean |
| `vpd` | [TerraClimate](https://planetarycomputer.microsoft.com/dataset/terraclimate) | ~4 km | window mean |

**Not available keyless → left as NaN (documented):** `population`
([GHS-POP](https://ghsl.jrc.ec.europa.eu/)), `nightlights`
([VIIRS DNB](https://eogdata.mines.edu/products/vnl/)), `road_density`
([GRIP4](https://www.globio.info/download-grip-dataset)), `wui_frac`
([Global WUI 2020](https://doi.org/10.1038/s41586-023-06320-0)), `lightning`
([Vaisala NALDN](https://www.vaisala.com/), commercial).

> **Avoid these US-only products** (they jump at the border for measurement
> reasons): LANDFIRE fuels, SILVIS US WUI, SRTM (stops at 60°N), GOES-GLM lightning.

### Seasonality decomposition — `src/08_seasonality.py`
MCD64A1 `Burn_Date` day-of-year bucketed into spring/summer/fall/winter per cell,
to test dormant-season (managed-type) vs summer (wildfire) burning.

---

## Results summary

All figures are the border strip (±150 km of the 49th parallel), 2012–2023
(satellite) / 2012–2020 (government). "Near-border" = cells within ≤25 km. RD =
`rdrobust` local-linear estimate at the 49th parallel. Discrete figures:
`results/fig1_satellite_burned.png`, `fig2_gov_ignition.png`,
`fig3_recordkeeping_ratio.png`, `fig4_three_outcomes.png`; tables in `results/*.csv`.

### 1. Real fire is about the SAME on both sides (no significant discontinuity)
| Outcome (near-border) | US | Canada | US/CA | RD p-value |
|---|---|---|---|---|
| Wildfire burned-area fraction | 0.00181 | 0.00171 | **1.06×** | 0.61 (n.s.) |
| Fire activity (MOD14A2) | 0.0106 | 0.0115 | **0.92×** | 0.47 (n.s.) |

Measured with one consistent instrument, the two sides burn essentially the same
amount of detectable fire at the border. There is **no real "US burns more"**
signal in burned area or activity.

### 2. The government-database gap is a RECORD-KEEPING artifact, not fire
| Ignition density (near-border) | US | Canada | US/CA |
|---|---|---|---|
| National databases, **all fires** | 0.0067 | 0.0018 | **3.8×** |
| Restricted to **≥200 ha** (matched floor) | 0.00009 | 0.00007 | **1.2×** |

The raw FPA-FOD-vs-CNFDB comparison shows the US 3.8× higher — but that **collapses
to ~1.2× (parity) once both sides use the same size floor**. The gap is the US
logging small fires Canada doesn't record, not more fire. The small US fires are
**unplanned**: 79% human (arson 20%, debris burning 18%, campfires 7%…), 20%
lightning, 0% prescribed (FPA-FOD excludes prescribed fire by design), and
summer-peaked (51%) — the wildfire signature, not managed burning.

### 3. Seasonality: similar on both sides (not a distinctive US management signal)
Dormant-season (spring+fall) share of satellite burned area: **US 69.9% vs Canada
67.1%** — nearly identical, and likely the shared grassland/agricultural regime of
the northern Great Plains, not fuel-management prescribed fire.

### 4. Prescribed fire: the one genuine US>Canada difference — real but modest
| Prescribed burning, border strip 2012–2020 | US | Canada |
|---|---|---|
| Treatments / burns | 2,200 | 17 |
| Acres | 124,842 | 4,416 |
| Near-border density ratio | — | **US 5.15×** |

The US does real intentional burning near the border (~28× Canada's strip acres,
5.15× near-border density) — concentrated on **western national-forest land (WA,
MT, ID); essentially none in the eastern agricultural strip (ND/MN)**. Canada does
a little (17 burns), so it is **"far less," not "none."** The prescribed-fire RD is
**not statistically significant (p=0.31)** because the data are sparse and lumpy —
treat the ratio as descriptive, not a clean causal estimate.

### 5. Does the prescribed burning prevent catastrophe? Encounter rate ≈ 1.3%
A fuel treatment can only prevent a wildfire if a later wildfire actually burns
through it. Overlaying 294 MTBS wildfire perimeters (2012–2023, 15,568 km²) on
5,993 prior FACTS burn treatments near the border (`src/11_reburn.py`):

| | value |
|---|---|
| US near-border wildfire area 2012–2023 | 15,568 km² |
| …that overlapped a **prior** fuel treatment | 200 km² |
| **Encounter rate** | **1.29%** |

Only ~1.3% of wildfire area near the border had been treated beforehand. So even
if treatments reduce severity *where applied*, they **cannot materially change
landscape wildfire outcomes here** — treatments and wildfires rarely coincide
(consistent with the low treatment–wildfire encounter rates in the fuels
literature). This bounds the landscape-scale prevention effect at ≲1.3% of
wildfire area, independent of per-treatment effectiveness.

> **Still not measured:** whether that 1.3% burned at *lower severity*. That needs
> MTBS/Landsat dNBR severity rasters (GEE auth or large raster downloads) — not
> cleanly keyless. The encounter rate, however, already caps the achievable effect.

### Bottom line
- The two sides burn **about the same real fire** at the border → little "US burns
  more" to attribute to policy on wildfire.
- The eye-catching database gap is **measurement, not fire.**
- The genuine policy difference is **intentional prescribed burning** (US ≫ Canada),
  but it is modest in absolute scale, geographically concentrated, statistically
  noisy, and — with a ~1.3% wildfire-encounter rate — **cannot be preventing
  catastrophe at landscape scale near this border**, whatever its per-treatment
  effect.

### Caveats
- **Sign convention:** `rdrobust` reports (Canada − US); results above are stated as
  near-border US/Canada ratios (unambiguous) with RD p-values.
- **Spatial autocorrelation:** `rdrobust` SEs assume independence and overstate
  precision; a Conley (1999) spatial-HAC SE is the TODO for final estimates.
- **Prescribed data:** asymmetric sources (US FACTS registry vs Canada CNFDB flag);
  US pagination may truncate (lower bound); Canada likely undercounts.
- **Satellite floors:** MODIS misses fires below ~120 ha, so the satellite nulls
  concern *detectable* fire; the small-fire question is settled by the government/
  cause analysis, not the satellite.

---

## Pipeline

| Step | Script | Does |
|------|--------|------|
| 1 | `src/01_build_grid.py`         | Grid ±150 km of 49° N; signed-distance running variable |
| 2 | `src/02_extract_keyless.py`    | PC: burned area (MCD64A1) + fire activity (MOD14A2) |
| 3 | `src/03_covariates_keyless.py` | PC: elevation, forest fraction, climate, VPD |
| 4 | `src/04_assemble.py`           | Merge to model-ready table |
| 5 | `src/05_rd_estimate.py`        | RD estimates (`rdrobust`) |
| 6 | `src/06_falsification.py`      | Covariate balance, placebo cutoffs, bandwidth, donut |
| 7 | `src/07_gov_validation.py`     | Record-keeping discontinuity (FPA-FOD vs CNFDB, all vs ≥200 ha) |
| 8 | `src/08_seasonality.py`        | Burn-date season decomposition (managed vs wildfire) |
| 9 | `src/09_prescribed_fetch.py`   | Prescribed-fire per cell (US FACTS + Canada CNFDB) |
| 10 | `src/10_three_outcome_rd.py`  | **All three discontinuities side by side** → `results/three_outcome_rd.csv` |
| 11 | `src/11_reburn.py`            | Treatment × subsequent-wildfire encounter rate (prevention precondition) → `results/reburn_overlap.csv` |
| — | `src/viz_validation.py`        | Discrete figures → `results/fig1…fig4_*.png` |

## Setup & run

```bash
pip install -r requirements.txt          # geopandas, odc-stac, rdrobust, matplotlib, requests …
python src/01_build_grid.py              # no credentials, anywhere below either
python src/02_extract_keyless.py         # keyless (Planetary Computer)
python src/03_covariates_keyless.py
python src/07_gov_validation.py          # downloads FPA-FOD + CNFDB (~1.4 GB total)
python src/08_seasonality.py
python src/09_prescribed_fetch.py
python src/10_three_outcome_rd.py
python src/viz_validation.py
```

## Methodology notes & open TODOs
- **Estimator:** local-polynomial RD, MSE-optimal bandwidth, robust bias-corrected
  inference (Calonico, Cattaneo & Titiunik 2014), via `rdrobust`.
- **Spatial-HAC SEs** (Conley 1999) and the **2D boundary-point spec** (Keele &
  Titiunik 2015) remain stubs (`conley_se()`, `two_d_boundary_rd()` in `src/05`).
- **Prescribed-fire prevention:** the *encounter* precondition is built
  (`src/11_reburn.py`, ~1.3%); the *severity-reduction* step (does the treated
  1.3% burn less severely?) still needs MTBS/Landsat dNBR rasters (GEE or raster
  download) and is the remaining gap.

## Key references
- Keele & Titiunik (2015), *Political Analysis* 23(1):127–155.
- Calonico, Cattaneo & Titiunik (2014), *Econometrica* 82(6):2295–2326.
- Dell (2010), *Econometrica* 78(6).
- Conley (1999), *J. Econometrics* 92(1):1–45.
- Parisien et al. (2020), *Nature Communications* 11 (suppression / fire deficit).
