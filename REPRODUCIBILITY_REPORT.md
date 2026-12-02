# Reproducibility report

Everything below was run from the repository root with Python 3.13, NumPy, SciPy, Matplotlib and SymPy. Raw output of the full run is in `logs/run_all.log`.

| Item | Command | Result |
|---|---|---|
| Full workflow | `python python/run_all.py` | completed without error; regenerates `data/compatible_*.csv`, the figures, the disk example and the rheometry workflow |
| Tests | `python -m pytest tests` | 4 passed (Newtonian limit, coincidence of closures at K = 0, closures differ at K > 0, minimum of 1 - 2KF at the wall for K < 0) |
| Symbolic check | `python python/symbolic_derivation/pressure_compatibility.py` | radial numerator F^2 - G^2 + HF' + K(F'^2 + 3G'^2); axial component fixes P_0 |
| Newtonian limit | tests | F'(0) = 0.5102, -G'(0) = 0.6159, -H(inf) = 0.8845 within 5e-5 |

Comparison with the manuscript: the wall derivatives, the eleven critical rates, the stability rows, the disk example (torque +0.17 %, entrainment +1.78 %, rim shear rate 905 1/s) and the rheometry intervals printed in `logs/run_all.log` are the values quoted in the manuscript and the Supplementary Material.

Limits. A recheck at tolerance 1e-10 converged for only one of eleven compatible cases near termination, so those values are quoted at 1e-8; the gap to 1/(2K) reflects the continuation step. Wall attainment and the absence of a fold are numerical evidence, not proofs. No published solution of the compatible problem exists to compare with; the zero-gradient limit reproduces the published first branch at K = 1.5, lambda = -2.4, S = 5.6 (F'(0) = 2.5190). The environment was not pinned to a lock file. The Chebyshev stability computation uses strict decaying conditions; earlier thresholds obtained with a relaxed far-field condition are withdrawn.

Verification checks (python/verification_checks.py, outputs in data/verification/). These checks supplement the main tables and figures.
- Near-boundary offsets: lambda = (1 - eps) lambda_c with eps from 1e-1 to 1e-5 for the eleven cases. All eleven converged to eps = 3e-5 or 1e-5 (tolerance 1e-8, else 1e-6); six cases did not converge at eps = 1e-5. F'(0) scales as eps^(-0.50 to -0.51) between eps = 1e-3 and the smallest offset, so the wall shear resultant decreases roughly as eps^(1/2). The exponent agrees with the local analysis in python/local_wall_analysis.py (data/verification/local_wall_scaling.csv): F'(0) ~ eps^(-1/2), wall shear resultant ~ eps^(1/2).
- Profile check: at lambda = 0.99 lambda_c the minimum of F - F(0) is zero at the wall in all eleven cases, for L = 25 and L = 35 (tolerance 1e-8).
- Momentum residual (K = -0.2, S = 1.5, lambda = -1): all three components below 1e-15 for the compatible closure; the axial residual of the zero-gradient closure is 0.213, 0.852 and 3.41 at eta = 0.3 for r = 0.5, 1, 2.
- These checks are numerical. They do not prove the wall-minimum property and do not exclude a fold. The 1e-10 recheck still converged for one of eleven cases.
Run time of the optional script is about an hour on two cores.

- Parameter switching (python/parameter_continuation.py, data/verification/parameter_switch_continuation.csv): F'(0) imposed and lambda unknown, for the eleven cases. |lambda| increased monotonically with F'(0) in all cases (58-90 steps; F'(0) up to 125-625; eps down to 5e-5-1.6e-3). No fold over this range; a turning point beyond it is not excluded.
- Design envelope (python/make_design_envelope.py, figures/design_envelope.pdf): admissible product Omega|lambda| < 1/(2 tau_2).
- Tests: python3 -m pytest -q tests
