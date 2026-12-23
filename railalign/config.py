"""Fixed inputs of the study. Changing anything here changes the results files.

All paths are relative to the repository root.
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

# ---------------------------------------------------------------- OSM snapshot
OVERPASS_ENDPOINT = "https://overpass-api.de/api/interpreter"
# (south, west, north, east) in WGS84 degrees: EWL from Tuas Link (EW33) to Pioneer (EW28)
BBOX = (1.312, 103.630, 1.346, 103.705)
OVERPASS_QUERY = (
    "[out:json][timeout:90][bbox:1.312,103.630,1.346,103.705];\n"
    "(\n"
    '  way["railway"="subway"][!"service"];\n'
    '  node["railway"="station"]["station"="subway"];\n'
    '  way["railway"="platform"];\n'
    '  way["public_transport"="platform"];\n'
    ");\n"
    "out body geom;\n"
)
RAW_OSM = "data/raw/osm_ewl_tuas.json"
RAW_OSM_META = "data/raw/osm_ewl_tuas.meta.json"

# ---------------------------------------------------------------- segment
LINE_NAME_REGEX = r"^East.?West Line"      # OSM names seen: "East West Line", "East-West Line", "East West Line (EW)"
START_STATION_REF = "EW33"                 # Tuas Link (end of line)
END_STATION_REF = "EW28"                   # Pioneer
END_EXTENSION_M = 400.0                    # stop this far past the Pioneer station node (back on plain line)
CRS_SOURCE = "EPSG:4326"
CRS_TARGET = "EPSG:3414"                   # SVY21 / Singapore TM
STATION_SNAP_MAX_M = 40.0                  # a station node must lie within this distance of the track

# ---------------------------------------------------------------- reconstruction
SEG_STEP_M = 2.0               # resampling step for the curvature diagram
SEG_SIGMA_M = 25.0             # Gaussian smoothing of heading (std, metres) for segmentation
SEG_KAPPA_MIN = 1.0 / 4000.0   # |curvature| above this marks a curved region (1/m)
SEG_MERGE_GAP_M = 30.0         # same-sign regions closer than this are merged
SEG_DEFLECTION_MIN_DEG = 1.5   # regions turning less than this are treated as straight
MAJOR_DEFLECTION_DEG = 10.0    # transition (clothoid) lengths are fitted only for curves turning at least this much
SPIRAL_MAX_M = 150.0           # upper bound for a fitted clothoid length
LS_START_M = 40.0             # clothoid length held while the skeleton (PIs + radii) is fitted
LS_GRID_M = tuple(range(0, 150, 10))   # clothoid lengths tried per major curve (local profile)
R_MINOR_ASSUMED_M = 1000.0    # ASSUMPTION: radius of curves turning < MAJOR_DEFLECTION_DEG (not identifiable from OSM)
R_MINOR_SENSITIVITY_M = (2000.0,)
PROFILE_WINDOW_M = 60.0       # local profile uses data from TS(prev curve) - w to ST(next curve) + w
RADIUS_BOUNDS_M = (100.0, 50000.0)
PI_MOVE_MAX_M = 25.0           # a PI may move at most this far (per axis) from its initial position
FIT_DATA_STEP_M = 0.0          # 0: fit the OSM vertices (mapped points); > 0: the OSM line densified to this spacing
SAMPLE_STEP_M = 1.0            # dense sampling of the alignment for distance evaluation
FIT_TOL = 1e-10                # least-squares stopping tolerance (xtol = ftol = gtol), baseline and variants
PROFILE_MAX_NFEV = 3000        # evaluation limit of one local profile re-fit (the C9 valley needs over 1000)
OVERLAP_TOL_M = 0.005          # neighbouring elements may overlap by up to this in an accepted re-fit (1 % of the
                               # vertex RMS; the overlap penalty is soft and leaves micrometres to fractions of a mm)
MC_TOL = 1e-6                  # ... for the Monte Carlo re-fits (start from the baseline solution; radii need ~0.1 m)

# sensitivity study
SENS_SIGMAS_M = (15.0, 25.0, 50.0)       # segmentation smoothing choices
SENS_RESAMPLE_M = (10.0,)           # variants: fit the OSM line densified to these spacings (chord points)
MONTE_CARLO_RUNS = 8                       # reduced for time (see README limitations)
MC_PERCENTILES = (2.5, 97.5)               # reported Monte Carlo range
PROFILE_CONFIDENCE = 0.95                  # chi-square (1 dof) level for the clothoid-length profile
RESIDUAL_PERCENTILE = 95                   # reported percentile of |vertex offset|
POORLY_DETERMINED_REL = 0.10               # a radius is 'poorly determined' if it moves more than this over the plausible clothoid
                                           # lengths, or in any re-fit variant (segmentation, data points, minor radius, other track)
MONTE_CARLO_SEED = 20261109

# ---------------------------------------------------------------- design check
SPEEDS_KMH = (40, 50, 60, 70, 80, 90, 100)
SETOUT_STEP_M = 20.0
START_CHAINAGE_M = 0.0
TRACK_FORMS = ("concrete", "ballasted")   # track form of the viaduct is not known from OSM: both are reported
PRIMARY_TRACK_FORM = "concrete"

# ---------------------------------------------------------------- outputs
RESULTS = "results"
EXPORTS = "exports"
FIGURES = "figures"
CRITERIA = "data/criteria/lta_cdc_a3_ch2.json"
XSD = "data/schema/LandXML-1.2.xsd"
XSD_META = "data/schema/LandXML-1.2.meta.json"
