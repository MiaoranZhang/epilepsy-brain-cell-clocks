import os
from pathlib import Path

ROOT = Path(os.environ["CLOCK_DATA_ROOT"])
RESULTS = ROOT / "full_nuclei_fig123_20261123/results"
FROZEN_NETWORK = Path(os.environ.get("CLOCK_NETWORK_TABLES", ROOT / "clock_target_enrichment/networks"))
OUTPUT = ROOT / "clock_target_enrichment"
OUTPUT.mkdir(exist_ok=True, parents=True)
