"""Default workflow: primary tables, primary figures (regularity, design envelope inputs), application example, rheometry workflow, PDMS flow, contracting-disk torque.

Not called here, run separately:
  literature_benchmark.py                  (benchmark at K=1.5, lambda=-2.4, S=5.6)
  make_design_envelope.py                  (Fig. 2)
  make_stability_uncertainty_figures.py    (Figs. 3 and 4 and data/growth_rate_curves_extended.csv; several minutes)
  stability_extension.py                   (data/stability_extension.csv)
--full adds the long wall-minimum and verification scripts.
"""
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
STEPS = ["primary_results.py", "make_primary_figures.py", "application_example.py", "rheometry_workflow.py", "pdms_flow.py", "make_torque_figure.py", "torque_reversal.py"]
# Long checks (tens of minutes to about an hour each); run with: python python/run_all.py --full
FULL = ["local_wall_analysis.py", "wall_min_onset.py", "wall_minimum_grid.py", "wall_minimum_followup.py", "make_wall_minimum_figure.py", "verification_checks.py", "parameter_continuation.py"]
if "--full" in sys.argv:
    STEPS = STEPS + FULL

for step in STEPS:
    print("running", step, flush=True)
    subprocess.run([sys.executable, str(HERE / step)], cwd=HERE, check=True)
