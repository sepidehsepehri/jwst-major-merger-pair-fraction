# config.py

# Fields to analyze
FIELDS = ["CEERS", "Abell2744", "NGDEEP", "Primer-Cosmos", "Primer-UDS", "Jades-GN", "Jades-GS"]

# Binning
Z_BINS = list(range(0, 12, 1))  # 0-11, Δz=1
MASS_BINS = [(8.0, 8.5), (8.5, 9.0), (9.0, 10.0)]

# Bootstrap
N_BOOTSTRAP = 50

# Data paths (mock/sample placeholders)
BASE_PATH = "data/"
RED_MAJOR_PAIRS_PATHS = {f"{field}": f"{BASE_PATH}{field}_red_companion_pairs.fits" for field in FIELDS}
VALID_RED_PATHS = {f"{field}": f"{BASE_PATH}{field}_valid_red.fits" for field in FIELDS}
MASS_PATHS = {f"{field}": f"{BASE_PATH}{field}_mass_mock.dat" for field in FIELDS}

# Output
OUTPUT_PLOT = "example_major_merger_result.png"
