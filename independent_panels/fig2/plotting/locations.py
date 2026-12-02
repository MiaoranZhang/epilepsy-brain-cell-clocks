"""Public input and temporary output locations for the individual panels."""
import os
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
WORK = Path(os.environ.get("PANEL_WORKDIR", REPO / "panel_work")).resolve()
DATA = WORK / "results" / "Figure2"
RESULTS = DATA / "full_nuclei" / "inputs"
FROZEN_NETWORK = DATA / "networks"
OUTPUT = Path(os.environ["FIGURE2_OUTPUT"])
