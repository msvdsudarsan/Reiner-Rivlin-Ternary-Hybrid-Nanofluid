"""Extension of the K = 0.3 compatible-branch stability sweep towards termination.

Reports the largest real part of the spectrum for several Chebyshev resolutions N.
The onset of a positive eigenvalue near termination depends on N; whether it is a
discretisation effect or a genuine instability is left unresolved. No grid shows a
crossing for lambda >= -3.32; the single grid N = 200, eta_inf = 40 is clean to -3.40.
"""
import csv, os
import numpy as np
from compatible_model import solve, growth_rate

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "data")
K, S = 0.3, 1.5
rows = [("N", "eta_inf", "lambda", "sigma_max")]
for N, L in ((80, 30.0), (100, 40.0), (140, 40.0), (200, 40.0), (260, 40.0)):
    sol = None
    for lam in np.arange(0, -3.47, -0.02):
        lam = float(round(lam, 3))
        s = solve(K, S, lam, "compatible", sol, 1e-9, L=L)
        if s.status != 0:
            break
        sol = s
        if lam <= -3.0 or abs(lam * 10 - round(lam * 10)) < 1e-9:
            rows.append((N, L, lam, growth_rate(K, "compatible", sol, N=N, L=L)))
csv.writer(open(os.path.join(DATA, "stability_extension.csv"), "w", newline="")).writerows(rows)
print("written", len(rows) - 1, "rows")
