# Pressure-compatible similarity reduction for Reiner–Rivlin flow over a contracting rotating disk: regularity and wall-torque reversal

Python code, data and figures for the research article of the same title by
S. V. D. S. Madhyannapu, K. Subbarao, T. Prasanna Kumar, P. K. Cintaginjala, P. Dhanalakshmi and G. Shireesha.
The manuscript has been prepared for submission to Applied Mathematics and Mechanics (English Edition); it is not included here and will be linked after publication.

Source repository (GitHub): https://github.com/msvdsudarsan/Reiner-Rivlin-Ternary-Hybrid-Nanofluid

Archived versions (Zenodo): release v5.0.0, which matches the manuscript above, is https://doi.org/10.5281/zenodo.25501371; the earlier release v4.0.0 is https://doi.org/10.5281/zenodo.25428829

## What the paper is about

The paper studies steady swirling flow of a Reiner-Rivlin fluid above a rotating disk whose surface stretches or contracts radially (parameter lambda, negative for contraction) and may carry suction S.
The Reiner-Rivlin law adds a cross-viscosity term to the Newtonian stress; its size is measured by the dimensionless group K = Psi_2 Omega / eta_0, where Psi_2 is the second normal-stress coefficient, Omega the rotation rate and eta_0 the zero-shear viscosity.
Measured second normal-stress coefficients are mostly negative, so K < 0 is the physically indicated case.

Two questions are examined.

1. **Momentum balance.** In the two semi-infinite disk formulations examined, the pressure depends on the axial coordinate only, and the axial momentum equation is then not satisfied. The paper derives a von Karman reduction with a radial pressure gradient that satisfies all three momentum components (the *compatible* closure) and compares it with the earlier *zero-gradient* closure.
2. **Existence.** In the reduced equations a factor 1 - 2KF multiplies the highest derivatives. For K < 0 it vanishes at the wall when lambda = 1/(2K). The paper shows what this means for the wall shear, the torque and the stability of the flow.

## Main results

- The two closures give different wall stresses: the radial wall shear differs by a factor of 1.85 at K = 0.3, lambda = 0.5, S = 0.5, and near the boundary at K = -0.2, S = 1.5 the wall shear resultant is up to 3.4 times the zero-gradient value.
- For K < 0, the branch connected to Newtonian flow is regular for lambda > lambda_c = 1/(2K) under a wall-minimum condition F(eta) >= F(0). The condition was verified on approach to lambda_c in the eleven continuation cases and a wider grid of 56 cases, but it is not proved in general; at intermediate contraction it fails for K = -0.02, S = 0, where an interior minimum occurs. Near lambda_c the wall derivative F'(0) grows as (1 - 2K lambda)^(-1/2), confirmed in eleven continuation cases.
- Without suction, the computed torque on a contracting disk changes sign at lambda = -0.486 in the Newtonian limit. Negative cross-viscosity brings this sign change forward in every computed case; for inputs derived from published rheological data on the most viscous of four PDMS samples (K = -2.1677, lambda_c = -0.231) it occurs at lambda = -0.213.
- At K = 0.3, S = 1.5, the compatible branch shows no crossing down to lambda = -3.32 at all five resolutions (the single grid N = 200, eta_inf = 40 is clean to -3.40), whereas the zero-gradient closure, which leaves an axial residual in the full momentum balance, loses stability to similarity-preserving perturbations at lambda = -1.605.
- A necessary wall-screen bound, Omega |lambda| < 1/(2 tau_2), limits the product of rotation rate and contraction rate for PDMS-derived inputs, two other fluid classes and the assumed laboratory fluid; lying below it does not by itself prove regularity of the whole profile.
- An assumed laboratory disk (K = -0.0314) shows that a second normal-stress coefficient of this size changes the torque by about 0.17 per cent and the axial entrainment by about 1.78 per cent.

The PDMS inputs are derived from published rheological data (Di Landro et al. 2003): |Psi_2| is taken from their tables and eta_0 is estimated from the low-frequency plateau of their complex-viscosity curves; the polymeric and wormlike-micellar class values are literature-based estimates from the survey of Maklad and Poole (2021), and the laboratory-disk example uses assumed inputs. No torque in this flow has been measured, so the examples are model predictions, not experimental validation.

## Repository contents

| Folder | Contents |
|---|---|
| `python/` | solver, result scripts, figure scripts, symbolic derivation |
| `data/` | CSV output behind every table and figure; `data/verification/` holds the longer checks |
| `figures/` | figures as produced by the scripts (PDF) |
| `tests/` | automated tests (`pytest`) |
| `logs/` | output of one full default run |

`python/compatible_model.py` holds the solver (`scipy.integrate.solve_bvp` with continuation in lambda) and the Chebyshev collocation used for the stability computation.

## What each script computes

| Quantity | Script | Output |
|---|---|---|
| Wall shear, both closures | `python/primary_results.py` | `data/compatible_closure_comparison.csv`, `data/compatible_baseline_and_positive_K.csv` |
| Continuation samples approaching 1/(2K), eleven cases (the last gap is the prescribed stopping step, not an error estimate) | `python/primary_results.py` | `data/compatible_critical_rates.csv` |
| Verification: near-boundary offsets, F(eta)-F(0) profile check, momentum residual of the three original equations | `python/verification_checks.py` (optional, about an hour) | `data/verification/*.csv` |
| Local wall analysis (exponents of F'(0) and wall shear near lambda_c) | `python/local_wall_analysis.py` | `data/verification/local_wall_scaling.csv` |
| Parameter-switching continuation (fold check) | `python/parameter_continuation.py` (optional, long) | `data/verification/parameter_switch_continuation.csv` |
| Design envelope for disk devices | `python/make_design_envelope.py` | `figures/design_envelope.pdf` |
| Stability to similarity-preserving perturbations | `python/primary_results.py`, `python/make_primary_figures.py` | `data/compatible_stability.csv`, `data/compatible_growth_rate_curves.csv` |
| Sensitivity of the growth rate to the Jacobian difference step (Supplementary S4) | `python/jacobian_step_check.py` | `data/verification/jacobian_step_check.csv` |
| Comparison of the reduced equations with the corrected two-disk equations of Noor-e-Sakha and Mustafa (2025) | `python python/check_literature_mapping.py` | printed identities (axial r^2 term, radial equation, difference to the zero-gradient numerator) |
| Fig. 1 and quick-look figures | `python/make_primary_figures.py` | `figures/negative_K_boundary.pdf`, `figures/regime_map.pdf`, `figures/regularity_collapse.pdf`, `figures/stability_default_grid.pdf` |
| Assumed laboratory disk | `python/application_example.py` | printed |
| Rheometry workflow (synthetic inputs) | `python/rheometry_workflow.py` | printed |
| Flow for the PDMS-derived inputs at 300 rpm | `python/pdms_flow.py` | `data/pdms_flow.csv` |
| Wall-minimum check on a 56-case (K, S) grid | `python/wall_minimum_grid.py` (optional, about 10 minutes) | `data/verification/wall_minimum_grid.csv` |
| Onset of the interior minimum of F for small \|K\| without suction | `python/wall_min_onset.py` (optional) | `data/verification/wall_min_onset.csv` |
| Follow-up of the 13 grid cases that stopped early (all reach 0.99 lambda_c, or 0.981 for one) | `python/wall_minimum_followup.py` (optional, about 30 minutes) | `data/verification/wall_minimum_followup.csv` |
| Wall-minimum figure for K = -0.02, S = 0 (interior dip between 0.16 and 0.64 lambda_c) | `python/make_wall_minimum_figure.py` (optional, about 5 minutes) | `figures/wall_minimum.pdf`, `data/verification/wall_dip_K002_S0.csv` |
| Torque on a contracting disk with PDMS-derived inputs (Fig. 3 and Supplementary Table S7) | `python/make_torque_figure.py` | `data/torque_contracting.csv`, `figures/torque_contracting.pdf` |
| Contraction rate of torque sign change against K | `python/torque_reversal.py` | `data/torque_reversal.csv` |
| Symbolic derivation | `python/symbolic_derivation/pressure_compatibility.py`, `second_order_check.py` | printed |

## Where each table and figure of the manuscript comes from

The manuscript has three figures and three tables; the other items are in the Supplementary Material.

| Manuscript item | Script |
|---|---|
| Fig. 1 (regularity boundary) | `python/make_primary_figures.py` |
| Fig. 2 (stability to similarity-preserving perturbations) | `python/make_stability_uncertainty_figures.py` (writes `stability_corrected.pdf` and `data/growth_rate_curves_extended.csv`; several minutes) |
| Fig. 3 (torque on a contracting disk, PDMS inputs) | `python/make_torque_figure.py` |
| Table 1 (eleven continuation samples and wall-offset runs) | `python/primary_results.py`, `python/verification_checks.py` |
| Table 2 (contraction rate of torque sign change) | `python/torque_reversal.py` |
| Table 3 (necessary wall-screen bound) | `python/make_design_envelope.py`, `python/pdms_flow.py` |
| Supplementary Table S2 (wall shear, two closures) | `python/primary_results.py` |
| Supplementary Fig. S4 and Table S5 (design envelope, chi = -N2/N1 values) | `python/make_design_envelope.py`; literature values, no script |
| Supplementary Fig. S5 (uncertainty propagation) | `python/make_stability_uncertainty_figures.py` |
| Supplementary Fig. S6 (wall minimum, K = -0.02, S = 0) | `python/make_wall_minimum_figure.py` |
| Supplementary Tables S6 and S7 (assumed laboratory disk, PDMS torque) | `python/application_example.py`, `python/make_torque_figure.py` |
| Literature benchmark, K = 1.5, lambda = -2.4, S = 5.6 | `python/literature_benchmark.py` (2.5190 / 4.0383 / 0.6390, see REPRODUCIBILITY_REPORT.md) |

## Stability extension for K = 0.3

`python/stability_extension.py` sweeps the compatible branch at K = 0.3, S = 1.5 towards its termination near lambda = -3.5 at several Chebyshev resolutions.
A positive eigenvalue appears close to termination, but its onset moves with the resolution N (first grid point with a positive eigenvalue: -3.34, -3.36, -3.38, -3.42, -3.44 for N = 80, 100, 140, 200, 260), and a single collocation scheme cannot tell a discretisation effect from a genuine instability, so this eigenvalue is left unresolved. The stability result is stated for lambda >= -3.32, where none of the five resolutions (N = 80 to 260) shows a crossing. Output: `data/stability_extension.csv`, `data/growth_rate_curves_extended.csv`.

## How to run

The archived results were produced with Python 3.13 (exact versions in `ENVIRONMENT_USED.txt` and `requirements-lock.txt`).

```
pip install -r requirements.txt
python python/run_all.py
python -m pytest tests
```

The default run executes seven scripts and takes about six minutes on four cores; `logs/run_all.log` is the output of one such run. `python python/run_all.py --full` adds the long wall-minimum and verification checks, which take from about ten minutes to about an hour each.

## Checks

`REPRODUCIBILITY_REPORT.md` lists what was run and what agreed: the Newtonian limit, the residual of the three momentum equations for both closures, the wall-minimum grid of 56 (K, S) cases, the torque sign change and the literature benchmark. The term-by-term agreement of the reduction with the corrected two-disk equations of Noor-e-Sakha and Mustafa (2025) is shown in the article.
`REFERENCE_VERIFICATION.md` and `data/reference_audit_ledger.csv` record how the cited values were checked.

## How to cite

Please cite the archived version:

Madhyannapu, S. V. D. S., Subbarao, K., Prasanna Kumar, T., Cintaginjala, P. K., Dhanalakshmi, P., & Shireesha, G. (2026). Code and data for: Pressure-compatible similarity reduction for Reiner–Rivlin flow over a contracting rotating disk: regularity and wall-torque reversal (version v5.0.0). Zenodo. https://doi.org/10.5281/zenodo.25501371

`CITATION.cff` gives the same entry in machine-readable form.

## Licence

MIT License (see `LICENSE`).
