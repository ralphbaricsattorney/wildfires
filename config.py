"""
Central configuration for the US/Canada border wildfire RD study.

Every study-design knob lives here so the analysis is reproducible and the
sensitivity checks in src/05_falsification.py can sweep these values.
"""

# ---------------------------------------------------------------------------
# Geography: restrict the PRIMARY analysis to the 49th-parallel segment.
# This is the arbitrary astronomical border (Convention of 1818 / Oregon
# Treaty 1846) that cuts through continuous terrain -> only jurisdiction
# changes at the cut. We deliberately EXCLUDE the eastern water boundary
# (Great Lakes / St. Lawrence), where the border follows natural features
# that create their own hydrological/ecological discontinuities.
# ---------------------------------------------------------------------------
BORDER_LAT = 49.0                 # degrees N; the discontinuity
LON_MIN, LON_MAX = -123.2, -95.2  # Strait of Georgia (BC/WA) -> Lake of the Woods (MN/ON)

# Study buffer on either side of the border, in km. All analysis units fall
# within +/- BUFFER_KM of the 49th parallel. Bandwidth selection later works
# INSIDE this window; keep it generous so rdrobust can pick its own bandwidth.
BUFFER_KM = 150.0

# Analysis grid cell size (km). Units are square cells in an equal-area CRS.
# 10 km balances sample size against the 500 m outcome resolution.
GRID_CELL_KM = 10.0

# Equal-area projection centered on the border region (custom Albers).
# Used for building the grid and computing areas; lat/lon recovered for the
# running variable and 2D spec.
ALBERS_CRS = (
    "+proj=aea +lat_1=45 +lat_2=53 +lat_0=49 +lon_0=-109 "
    "+x_0=0 +y_0=0 +datum=NAD83 +units=m +no_defs"
)
WGS84 = "EPSG:4326"

# ---------------------------------------------------------------------------
# Time window. VIIRS active fire starts 2012; MODIS MCD64A1 starts Nov 2000.
# Default window = overlap so ignition-density and burned-area analyses share
# the same years. Widen START_YEAR to 2001 for a MODIS-only long series.
# ---------------------------------------------------------------------------
START_YEAR = 2012
END_YEAR = 2023

# ---------------------------------------------------------------------------
# Falsification / robustness knobs (see src/05_falsification.py)
# ---------------------------------------------------------------------------
PLACEBO_OFFSETS_KM = [-100, -50, 50, 100]  # fake borders N/S of the real one
DONUT_KM = 5.0                              # drop units within this of the line
BANDWIDTHS_KM = [50, 75, 100, 125]          # manual bandwidth sweep

# Covariates treated as PLACEBO OUTCOMES for the continuity test. A significant
# jump in a natural covariate (climate/terrain) => broken design. A jump in a
# human covariate (pop/lights/wui) => the human landscape is part of the
# compound treatment, not a smooth confounder. Interpret accordingly.
COVARIATES_NATURAL = ["tmean", "precip", "vpd", "elevation", "lightning", "landcover_forest_frac"]
COVARIATES_HUMAN = ["population", "nightlights", "road_density", "wui_frac"]

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
DATA_DIR = "data"
GRID_FILE = f"{DATA_DIR}/grid.gpkg"                 # cells + running variable
OUTCOME_EE_FILE = f"{DATA_DIR}/outcome_burnedarea.csv"
OUTCOME_FIRMS_FILE = f"{DATA_DIR}/outcome_ignition.csv"
COVARIATES_FILE = f"{DATA_DIR}/covariates.csv"
ANALYSIS_FILE = f"{DATA_DIR}/analysis_table.csv"    # merged, model-ready
RESULTS_DIR = "results"

# Earth Engine project id (set to your cloud project after `earthengine authenticate`)
EE_PROJECT = None  # TODO: e.g. "my-ee-project"

# NASA FIRMS API map key (https://firms.modaps.eosdis.nasa.gov/api/map_key/)
FIRMS_MAP_KEY = None  # TODO: paste your key or set env var FIRMS_MAP_KEY
