"""Wall-minimum check of F(eta) on a wider (K, S) grid, K<0, compatible closure.
For each case: continue in lambda to 0.99*lambda_c and test min_eta F(eta) = F(0)."""
import csv, os
import numpy as np
from compatible_model import solve
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "verification")
Ks = [-0.02, -0.05, -0.1, -0.2, -0.3, -0.4, -0.6, -1.0]
Ss = [0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0]
rows = [("K", "S", "lambda_c", "lambda_tested_frac", "F0", "min_F", "wall_is_min", "converged")]
for K in Ks:
    for S in Ss:
        lc = 1 / (2 * K); sol = None; last = None
        for f in list(np.arange(0.05, 0.9, 0.05)) + [0.9, 0.95, 0.98, 0.99]:
            t = solve(K, S, f * lc, "compatible", sol, 1e-8, L=30.0)
            if t.status: break
            sol, last = t, f
        if sol is None: rows.append((K, S, lc, "", "", "", "", "no")); continue
        g = np.linspace(0, 30, 6001); Fv = sol.sol(g)[0]
        rows.append((K, S, lc, last, Fv[0], Fv.min(), bool(Fv.min() >= Fv[0] - 1e-9), "yes" if last == 0.99 else "partial"))
        print(rows[-1], flush=True)
csv.writer(open(os.path.join(OUT, "wall_minimum_grid.csv"), "w", newline="")).writerows(rows)
bad = [r for r in rows[1:] if r[6] is False]
print("cases", len(rows)-1, "reached0.99", sum(r[7]=="yes" for r in rows[1:]), "wall-min violations", len(bad))
