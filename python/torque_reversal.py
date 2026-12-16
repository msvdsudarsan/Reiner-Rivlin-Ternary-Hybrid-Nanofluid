"""Shrinking rate lambda_T at which the wall torque of the contracting disk (S = 0, compatible closure) changes sign,
i.e. G'(0) = 0, for a range of cross-viscosity groups K <= 0. Writes data/torque_reversal.csv.
Each case is computed with two domain lengths."""
import csv, os
import numpy as np
from compatible_model import solve

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")

def reversal(K, L, step=0.01, lam_min=-1.2, tol=1e-8):
    sol = None
    for k in np.linspace(0.0, K, max(2, int(abs(K) * 40) + 1)):
        sol = solve(float(k), 0.0, 0.0, "compatible", sol, tol, L=L)
        if sol.status:
            return None, "no convergence in K"
    floor = max(lam_min, 0.985 / (2 * K)) if K < 0 else lam_min
    prev = (0.0, sol)
    while prev[0] > floor + 1e-12:
        lam = max(prev[0] - step, floor)
        s = solve(K, 0.0, lam, "compatible", prev[1], tol, L=L)
        if s.status:
            return None, "continuation stopped at lambda=%.3f" % prev[0]
        if s.y[3, 0] > 0:
            a, b = prev, (lam, s)
            for _ in range(14):
                m = 0.5 * (a[0] + b[0])
                sm = solve(K, 0.0, m, "compatible", a[1], tol, L=L)
                if sm.y[3, 0] > 0:
                    b = (m, sm)
                else:
                    a = (m, sm)
            return a[0], "sign change"
        prev = (lam, s)
    return None, "no sign change down to lambda=%.3f" % prev[0]

if __name__ == "__main__":
    rows = [("K", "L", "lambda_T", "lambda_T_over_lambda_c", "status")]
    for K in (0.0, -0.1, -0.25, -0.5, -1.0, -1.5, -2.0, -2.5, -3.0):
        for L in (30.0, 45.0):
            lam, status = reversal(K, L)
            rows.append((K, L, "" if lam is None else "%.4f" % lam,
                         "" if lam is None or K == 0 else "%.3f" % (lam * 2 * K), status))
            print(*rows[-1], flush=True)
    with open(os.path.join(ROOT, "data", "torque_reversal.csv"), "w", newline="") as fh:
        csv.writer(fh).writerows(rows)
