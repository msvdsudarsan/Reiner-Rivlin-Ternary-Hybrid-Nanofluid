"""Regenerates every table and figure of the study from a clean checkout."""
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
STEPS = ["primary_results.py", "make_primary_figures.py", "application_example.py", "rheometry_workflow.py", "pdms_flow.py"]
# Long checks (tens of minutes to about an hour each); run with: python python/run_all.py --full
FULL = ["local_wall_analysis.py", "wall_min_onset.py", "wall_minimum_grid.py", "wall_minimum_followup.py", "make_wall_minimum_figure.py", "verification_checks.py", "parameter_continuation.py"]
if "--full" in sys.argv:
    STEPS = STEPS + FULL

for step in STEPS:
    print("running", step, flush=True)
    subprocess.run([sys.executable, str(HERE / step)], cwd=HERE, check=True)
