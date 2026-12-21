# Reproducibility report

Everything below was run from the repository root with Python 3.13.18, NumPy 2.5.3, SciPy 1.18.1, Matplotlib 3.11.2 and SymPy 1.14.0 (4 CPU cores). The default run, `python python/run_all.py`, executes seven scripts in this order: `primary_results.py`, `make_primary_figures.py`, `application_example.py`, `rheometry_workflow.py`, `pdms_flow.py`, `make_torque_figure.py` and `torque_reversal.py`. `logs/run_all.log` is the complete output of one such run (exit code 0, wall time 338 s). The extended run `python python/run_all.py --full` was not repeated for this report; the long checks it adds are listed below with their own results.

| Item | Command | Result |
|---|---|---|
| Default workflow | `python python/run_all.py` | all seven scripts completed without error (output in `logs/run_all.log`); every CSV file in `data/` that it writes agrees with the archived file to rounding (largest difference 7e-16) |
| Tests | `python -m pytest tests` | 7 passed (Newtonian limit, coincidence of closures at K = 0, closures differ at K > 0, minimum of 1 - 2KF at the wall for K < 0, local wall scaling, Newtonian torque sign change at lambda = -0.4861 with domain lengths 30 and 45, PDMS 600 torque sign change at lambda = -0.213) |
| Symbolic check | `python python/symbolic_derivation/pressure_compatibility.py` | radial numerator F^2 - G^2 + HF' + K(F'^2 + 3G'^2); axial component fixes P_0 |
| Newtonian limit | tests | F'(0) = 0.5102, -G'(0) = 0.6159, -H(inf) = 0.8845 within 5e-5 |

Comparison with the manuscript: the wall derivatives, the eleven critical rates, the stability rows, the disk example (torque +0.17 %, entrainment +1.78 %, rim shear rate 905 1/s), the rheometry intervals, the PDMS flow and the torque sign changes printed in `logs/run_all.log` are the values quoted in the manuscript and the Supplementary Material.

Limits. A recheck at tolerance 1e-10 converged for only one of eleven compatible cases near termination, so those values are quoted at 1e-8; the gap to 1/(2K) reflects the continuation step. Wall attainment and the absence of a fold are numerical evidence, not proofs. No published solution of the compatible problem exists to compare with; at K = 1.5, lambda = -2.4, S = 5.6 the problem has more than one solution. From the standard exponential starting profile (L = 25) the zero-gradient system gives F'(0) = 2.5190, the published first branch, and the compatible system gives 0.6390; continuation in lambda from 0 takes the zero-gradient system to a different solution with F'(0) = 4.0383. Run python/literature_benchmark.py to print all three. The numerical stack is pinned in requirements-lock.txt (SymPy, pytest and pandas are given as minimum versions). The Chebyshev stability computation uses strict decaying conditions; earlier thresholds obtained with a relaxed far-field condition are withdrawn.

Verification checks (python/verification_checks.py, outputs in data/verification/). These checks supplement the main tables and figures.
- Near-boundary offsets: lambda = (1 - eps) lambda_c with eps from 1e-1 to 1e-5 for the eleven cases. All eleven converged to eps = 3e-5 or 1e-5 (tolerance 1e-8, else 1e-6); six cases did not converge at eps = 1e-5. F'(0) scales as eps^(-0.50 to -0.51) between eps = 1e-3 and the smallest offset, so the wall shear resultant decreases roughly as eps^(1/2). The exponent agrees with the local analysis in python/local_wall_analysis.py (data/verification/local_wall_scaling.csv): F'(0) ~ eps^(-1/2), wall shear resultant ~ eps^(1/2).
- Profile check: at lambda = 0.99 lambda_c the minimum of F - F(0) is zero at the wall in all eleven cases, for L = 25 and L = 35 (tolerance 1e-8).
- Momentum residual (K = -0.2, S = 1.5, lambda = -1): all three components below 1e-15 for the compatible closure; the axial residual of the zero-gradient closure is 0.213, 0.852 and 3.41 at eta = 0.3 for r = 0.5, 1, 2.
- These checks are numerical. They do not prove the wall-minimum property and do not exclude a fold. The 1e-10 recheck still converged for one of eleven cases.
Run time of the optional script is about an hour on two cores.

- Parameter switching (python/parameter_continuation.py, data/verification/parameter_switch_continuation.csv): F'(0) imposed and lambda unknown, for the eleven cases. |lambda| increased monotonically with F'(0) in all cases (58-90 steps; F'(0) up to 125-625; eps down to 5e-5-1.6e-3). No fold over this range; a turning point beyond it is not excluded.
- Design envelope (python/make_design_envelope.py, figures/design_envelope.pdf): necessary wall-screen condition Omega|lambda| < 1/(2 tau_2); passing this screen alone does not establish regularity of the whole profile.

## Added checks

| Check | Command | Result |
|---|---|---|
| Flow for the four PDMS-derived inputs at 300 rpm, S = 0 | `python python/pdms_flow.py` | `data/pdms_flow.csv`; PDMS 20, 30, 100 within 0.25 per cent of the Newtonian G'(0); PDMS 600 reaches lambda = -0.23 |
| Wall-minimum grid, 56 cases of (K, S) | `python python/wall_minimum_grid.py` (about 10 minutes) | `data/verification/wall_minimum_grid.csv`; 43 cases reach 0.99 lambda_c with the wall as minimum of F; the other 13 stopped early and are followed up below |
| Onset of the interior minimum | `python python/wall_min_onset.py` | `data/verification/wall_min_onset.csv` |
| Follow-up of the 13 early-stopped cases | `python python/wall_minimum_followup.py` (about 30 minutes) | `data/verification/wall_minimum_followup.csv`; 12 reach 0.99 lambda_c, K = -0.02, S = 1 reaches 0.981 (time limit); wall is the minimum at the last point in all 13 |
| Interior dip for K = -0.02, S = 0 | `python python/make_wall_minimum_figure.py` (about 5 minutes) | `figures/wall_minimum.pdf`, `data/verification/wall_dip_K002_S0.csv`; wall is not the minimum for 0.16 to 0.64 lambda_c (depth at most 0.19), and is the minimum again beyond |

`python python/run_all.py --full` adds the long checks of this table.

Regeneration. Four scripts are run separately (see the table in README.md): `literature_benchmark.py`, `make_design_envelope.py` (Supplementary Fig. S2), `make_stability_uncertainty_figures.py` (Fig. 2 and Supplementary Fig. S3, about 70 s on four cores) and `stability_extension.py`. Run from `python/`, `make_stability_uncertainty_figures.py` reproduced the archived Fig. 2 and Supplementary Fig. S3 for this report; the extended growth rates agree with `data/growth_rate_curves_extended.csv` to 1e-4. `make_primary_figures.py` writes its quick-look stability curves on the default grid to `figures/stability_default_grid.pdf` and leaves Fig. 2 unchanged. requirements.txt gives minimum versions; an exact-version file for the numerical stack is in requirements-lock.txt.

Contracting-disk torque with PDMS-derived inputs: `python python/make_torque_figure.py` (part of the default run) writes `data/torque_contracting.csv` and `figures/torque_contracting.pdf`. The torque coefficient C_M = -(1 - 2K lambda) G'(0) is positive when the fluid resists the rotation; for PDMS 600 it changes sign at lambda = -0.213.

Torque sign change against K: `python python/torque_reversal.py` (part of the default run) writes `data/torque_reversal.csv`. Newtonian value lambda = -0.4861; all nine values agree to four decimals for domain lengths 30 and 45. `tests/test_torque_reversal.py` checks the Newtonian and PDMS 600 values.
