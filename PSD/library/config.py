"""
PSD/library/config.py

Central configuration for the PSD pipeline.

Conventions:
- All paths are relative to the *project root* (iEEG/), not PSD/.
  The runner (PSD/run_psd.py) computes the project root and passes it down.

Conditions:
- "all"   : no ipsi/contra filtering
- "ipsi"  : (side,effector) aligned (left/left or right/right)
- "contra": misaligned
"""


# Data discovery
DATA_SUBDIR = "data/data_unfiltered"
PARQUET_GLOB = "iEEG_long_S*.parquet"

# Bands to run (Hz) and their directory tags
RUNS = [
    ((4.0, 30.0),   "4_30"),
    ((30.0, 200.0), "30_200"),
    ((4.0, 200.0),  "4_200"),
]

# Categories included
CATEGORIES = ("Abstract", "EffectorSelective")

# Fixed analysis parameters
FS = 512.0              # Hz
TAU = 0.1               # decision window is [0, RT - TAU]
MIN_WIN = 0.6           # require RT - TAU >= MIN_WIN

# Welch parameters (MNE psd_array_welch)
WELCH_WIN_SEC = 0.5
WELCH_OVERLAP = 0.5
N_FFT = 512             # must be >= n_per_seg

# QC thresholds
MIN_TRIALS_PER_CONTACT = 10
MIN_R2 = 0.5

# Plot defaults (normalization frequency)
DEFAULT_F0_BY_BAND = {
    "4_30": 30.0,
    "30_200": 80.0,
    "4_200": 80.0,
}

# Output folder names inside PSD/
RESULTS_DIRNAME = "results"
PLOTS_DIRNAME = "plots"
