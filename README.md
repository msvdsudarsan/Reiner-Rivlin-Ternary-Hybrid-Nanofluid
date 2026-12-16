# Reiner-Rivlin rotating-disk computational archive

Code and data for the manuscript "Wall impasse and early torque reversal in pressure-compatible cross-viscous swirling flow over a contracting disk".

Repository: https://github.com/msvdsudarsan/Reiner-Rivlin-Ternary-Hybrid-Nanofluid
Archive (Zenodo DOI): https://doi.org/10.5281/zenodo.24757000

## What is computed

The steady von Karman flow of a Reiner-Rivlin fluid over a rotating, permeable, shrinking disk, with the pressure field that satisfies all three momentum components (compatible closure) and with the common zero-gradient closure for comparison. The dimensionless cross-viscosity is K = Psi_2 Omega / eta_0.

| Quantity | Script | Output |
|---|---|---|
| Wall shear, both closures | `python/primary_results.py` | `data/compatible_closure_comparison.csv`, `data/compatible_baseline_and_positive_K.csv` |
| Continuation samples approaching 1/(2K), eleven cases (the last gap is the prescribed stopping step, not an error estimate) | `python/primary_results.py` | `data/compatible_critical_rates.csv` |
| Verification: near-boundary offsets, F(eta)-F(0) profile check, momentum residual of the three original equations | `python/verification_checks.py` (optional, about an hour) | `data/verification/*.csv` |
| Local wall analysis (exponents of F'(0) and wall shear near lambda_c) | `python/local_wall_analysis.py` | `data/verification/local_wall_scaling.csv` |
| Parameter-switching continuation (fold check) | `python/parameter_continuation.py` (optional, long) | `data/verification/parameter_switch_continuation.csv` |
| Design envelope for disk devices | `python/make_design_envelope.py` | `figures/design_envelope.pdf` |
| Stability to similarity-preserving perturbations | `python/primary_results.py`, `python/make_primary_figures.py` | `data/compatible_stability.csv`, `data/compatible_growth_rate_curves.csv` |
| Comparison of the reduced equations with the corrected two-disk equations of Noor-e-Sakha and Mustafa (2025) | `python python/check_literature_mapping.py` | printed identities (axial r^2 term, radial equation, difference to the zero-gradient numerator) |
| Fig. 1 and quick-look figures | `python/make_primary_figures.py` | `figures/negative_K_boundary.pdf`, `figures/regime_map.pdf`, `figures/regularity_collapse.pdf`, `figures/stability_default_grid.pdf` |
| Assumed laboratory disk | `python/application_example.py` | printed |
| Rheometry workflow (synthetic inputs) | `python/rheometry_workflow.py` | printed |
| Flow for the measured PDMS inputs at 300 rpm | `python/pdms_flow.py` | `data/pdms_flow.csv` |
| Wall-minimum check on a 56-case (K, S) grid | `python/wall_minimum_grid.py` (optional, about 10 minutes) | `data/verification/wall_minimum_grid.csv` |
| Onset of the interior minimum of F for small \|K\| without suction | `python/wall_min_onset.py` (optional) | `data/verification/wall_min_onset.csv` |
| Follow-up of the 13 grid cases that stopped early (all reach 0.99 lambda_c, or 0.981 for one) | `python/wall_minimum_followup.py` (optional, about 30 minutes) | `data/verification/wall_minimum_followup.csv` |
| Wall-minimum figure for K = -0.02, S = 0 (interior dip between 0.16 and 0.64 lambda_c) | `python/make_wall_minimum_figure.py` (optional, about 5 minutes) | `figures/wall_minimum.pdf`, `data/verification/wall_dip_K002_S0.csv` |
| Torque on a contracting disk with measured PDMS inputs (torque table and Fig. 6) | `python/make_torque_figure.py` | `data/torque_contracting.csv`, `figures/torque_contracting.pdf` |
| Contraction rate of torque sign change against K | `python/torque_reversal.py` | `data/torque_reversal.csv` |
| Symbolic derivation | `python/symbolic_derivation/pressure_compatibility.py`, `second_order_check.py` | printed |

`python/compatible_model.py` holds the solver (`solve_bvp` with continuation) and the Chebyshev stability computation.

## Run

```
pip install -r requirements.txt
python python/run_all.py
python -m pytest tests
```

The default run executes seven scripts and takes about six minutes on four cores; `logs/run_all.log` is the output of one such run. `python python/run_all.py --full` adds the long checks.

## Notes

`REPRODUCIBILITY_REPORT.md` lists what was run and what agreed. `REFERENCE_VERIFICATION.md` and `data/reference_audit_ledger.csv` record how the citations were checked. The code is released under the MIT licence.

## Archive

This release is archived on Zenodo: https://doi.org/10.5281/zenodo.24757000


## Stability extension for K = 0.3 (added for the International Journal of Non-Linear Mechanics version)

`python/stability_extension.py` sweeps the compatible branch at K = 0.3, S = 1.5 towards its termination near lambda = -3.5 at several Chebyshev resolutions.
A positive eigenvalue appears close to termination, but its onset moves with N (first grid point of step 0.02 with a positive eigenvalue: -3.34, -3.36, -3.38, -3.42, -3.44 for N = 80, 100, 140, 200, 260),
so it is treated as a discretisation artefact. The converged result is quoted only for lambda >= -3.40 (N = 200, eta_inf = 40). Output: `data/stability_extension.csv`, `data/growth_rate_curves_extended.csv`.

## Where each table and figure of the manuscript comes from

| Manuscript item | Script |
|---|---|
| Table 1 (eleven continuation samples) | `python/primary_results.py` |
| Table 3 (chi = -N2/N1 values) | literature values, no script |
| Table 4 and Fig. 2 (design envelope) | `python/make_design_envelope.py`, `python/pdms_flow.py` |
| Table 5 (wall shear, two closures) | `python/primary_results.py` |
| Table 6 (assumed laboratory disk) | `python/application_example.py` |
| Fig. 1 (regularity boundary) | `python/make_primary_figures.py` |
| Fig. 3 (uncertainty propagation) | `python/make_stability_uncertainty_figures.py` (`make_primary_figures.py` writes the earlier `regularity_collapse.pdf`, which is not used in the paper) |
| Fig. 4 (stability) | `python/make_stability_uncertainty_figures.py` (writes `stability_corrected.pdf` and `data/growth_rate_curves_extended.csv`; several minutes) |
| Literature benchmark, K = 1.5, lambda = -2.4, S = 5.6 | `python/literature_benchmark.py` (2.5190 / 4.0383 / 0.6390, see REPRODUCIBILITY_REPORT.md) |
| Fig. 5 (wall minimum, K = -0.02, S = 0) | `python/make_wall_minimum_figure.py` |
| Table 7 and Fig. 6 (torque on a contracting disk, PDMS inputs) | `python/make_torque_figure.py` |
| Table 8 (contraction rate of torque sign change) | `python/torque_reversal.py` |

Note on the repository name: it refers to an earlier project. Everything in this archive belongs to the manuscript named above.
