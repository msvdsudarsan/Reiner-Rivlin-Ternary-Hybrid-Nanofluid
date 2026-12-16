"""Where does the wall stop being the minimum of F? Fine lambda scan for small |K|, compatible closure."""
import csv, os, sys
import numpy as np
from compatible_model import solve
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "verification")
rows = [("K", "S", "lambda_c", "lambda_dip_onset", "ratio_to_lambda_c", "lambda_last_converged")]
for K, S in [(-0.02, 0.0), (-0.02, 0.5), (-0.03, 0.0), (-0.05, 0.0), (-0.1, 0.0), (-0.2, 0.0)]:
    lc = 1 / (2 * K); sol = None; onset = None; last = None
    for lam in np.arange(-0.25, lc * 0.99, -0.25) if lc < -0.25 else []:
        t = solve(K, S, float(lam), "compatible", sol, 1e-8, L=30.0)
        if t.status: break
        sol, last = t, float(lam)
        g = np.linspace(0, 30, 3001); F = t.sol(g)[0]
        if onset is None and F.min() < F[0] - 1e-6: onset = float(lam); break
    rows.append((K, S, lc, onset, "" if onset is None else onset / lc, last))
    print(rows[-1], flush=True)
csv.writer(open(os.path.join(OUT, "wall_min_onset.csv"), "w", newline="")).writerows(rows)
