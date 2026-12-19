"""Pressure-compatible Reiner-Rivlin flow for the PDMS-derived inputs (published rheological data) of Table 'design' at 300 rpm, S = 0."""
import csv, os
import numpy as np
from compatible_model import solve
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data")
OMEGA = 300 * 2 * np.pi / 60
FLUIDS = [("PDMS 20", 3.2e-4), ("PDMS 30", 3.75e-4), ("PDMS 100", 1.45e-3), ("PDMS 600", 0.069)]
LAMS = [0.0, -0.05, -0.1, -0.15, -0.2, -0.22, -0.23]
def cont(K, lams):
    sol, out = None, {}
    for k in np.linspace(0.0, K, 60):          # reach K at lambda = 0 first
        t = solve(float(k), 0.0, 0.0, "compatible", sol, 1e-8, L=30.0)
        if t.status: return out
        sol = t
    for lam in lams:
        t = solve(K, 0.0, lam, "compatible", sol, 1e-8, L=30.0)
        if t.status: break
        sol = t; out[lam] = (t.y[1, 0], t.y[3, 0], t.y[4, -1])
    return out
rows = [("fluid", "tau2_s", "K", "lambda_c", "lambda", "Fp0", "Gp0", "wall_shear_resultant", "Gp0_over_newtonian_same_lambda", "converged")]
newt = cont(0.0, LAMS)
for name, tau in FLUIDS:
    K = -tau * OMEGA; lc = 1 / (2 * K)
    res = cont(K, [l for l in LAMS if abs(l) < abs(lc) * 0.999])
    for lam in LAMS:
        if lam in res:
            fp, gp, h = res[lam]
            rows.append((name, tau, round(K, 5), round(lc, 3), lam, fp, gp, (1 - 2 * K * lam) * np.hypot(fp, gp), gp / newt[lam][1], "yes"))
        else:
            rows.append((name, tau, round(K, 5), round(lc, 3), lam, "", "", "", "", "no (beyond lambda_c)" if abs(lam) >= abs(lc) else "no"))
csv.writer(open(os.path.join(OUT, "pdms_flow.csv"), "w", newline="")).writerows(rows)
for r in rows: print(r)
