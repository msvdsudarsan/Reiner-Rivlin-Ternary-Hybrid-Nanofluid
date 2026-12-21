"""Sensitivity of the largest growth rate to the finite-difference step used for the Jacobian.

The stability computation in compatible_model.growth_rate forms J by central differences
with step 1e-6. This script repeats it with steps 1e-5, 1e-6 and 1e-7 at three base states
(S = 1.5, N = 100, eta_inf = 30) and writes data/verification/jacobian_step_check.csv.
"""
import csv
import os
import sys

import numpy as np
import scipy.linalg as sl

sys.path.insert(0, os.path.dirname(__file__))
import compatible_model as cm

OUT = os.path.join(os.path.dirname(__file__), "..", "data", "verification", "jacobian_step_check.csv")


def growth_rate_step(K, kind, sol, N, L, step):
    D, x = cm.cheb(N)
    eta = L * (1 - x) / 2
    D1 = -2 / L * D
    D2 = D1 @ D1
    n = N + 1
    Y = sol.sol(eta)
    q0 = np.hstack([Y[0], Y[2], Y[4]])

    def R(q):
        f, g, h = q[:n], q[n:2 * n], q[2 * n:]
        Dn = 1 - 2 * K * f
        nr, ng = cm.numerators(f, D1 @ f, g, D1 @ g, h, K, kind)
        return np.hstack([Dn * (D2 @ f) - nr, Dn * (D2 @ g) - ng, D1 @ h + 2 * f])

    J = np.zeros((3 * n, 3 * n))
    for j in range(3 * n):
        qp = q0.copy(); qp[j] += step
        qm = q0.copy(); qm[j] -= step
        J[:, j] = (R(qp) - R(qm)) / (2 * step)
    M = np.zeros((3 * n, 3 * n))
    M[:2 * n, :2 * n] = np.eye(2 * n)
    for k, rows in enumerate(([0, N], [0, N], [0])):
        for r in rows:
            row = k * n + r
            J[row, :] = 0
            J[row, row] = 1
            M[row, :] = 0
    w = sl.eig(J, M, right=False)
    w = w[np.isfinite(w)]
    return float(np.max(w.real))


def main():
    S, N, L = 1.5, 100, 30.0
    cases = [(0.3, "compatible", -3.0), (0.3, "zero-gradient", -1.5), (-0.3, "compatible", -1.5)]
    rows = []
    for K, kind, lam_end in cases:
        sol = None
        for lam in np.round(np.arange(0.0, lam_end - 1e-9, -0.05), 4):
            sol = cm.solve(K, S, lam, kind, prev=sol, L=L)
        if sol.status != 0:
            raise RuntimeError(f"continuation failed at K={K}, {kind}: {sol.message}")
        vals = {step: growth_rate_step(K, kind, sol, N, L, step) for step in (1e-5, 1e-6, 1e-7)}
        spread = max(vals.values()) - min(vals.values())
        rows.append([K, kind, lam_end, vals[1e-5], vals[1e-6], vals[1e-7], spread])
        print(K, kind, lam_end, ["%.6f" % v for v in vals.values()], "spread %.1e" % spread)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["K", "closure", "lambda", "sigma_max_step_1e-5", "sigma_max_step_1e-6", "sigma_max_step_1e-7", "spread"])
        w.writerows(rows)


if __name__ == "__main__":
    main()
