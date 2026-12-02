"""Parameter-switching continuation with the wall derivative a = F'(0) as control parameter.

The shrinking rate lambda is an unknown of the boundary-value problem and F'(0) = a is imposed.
A fold of the branch in lambda (a turning point of lambda(a)) would appear as a
non-monotone lambda(a), which natural continuation in lambda cannot represent.
Output: ../data/verification/parameter_switch_continuation.csv
Run from the python directory:  python parameter_continuation.py
"""
import csv, os, sys, time
import numpy as np
from scipy.integrate import solve_bvp
from compatible_model import solve, rhs

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "verification")
CASES = [(-.05, 1.5), (-.1, .5), (-.1, 1.5), (-.15, 1), (-.2, .5), (-.2, 1.5),
         (-.2, 3), (-.3, .5), (-.3, 1.5), (-.3, 2), (-.4, 1.5)]
A_MAX = 600.0


def switch(K, S, a_max=A_MAX, tol=1e-6, L=25.0):
    lam0 = 0.05 / (2 * K) * 2          # lam = 0.1/(2K) = 0.05/K  (|lam| << |lam_c|)
    sol = solve(K, S, lam0, "compatible", None, tol)
    assert sol.success
    x, y = sol.x, sol.y
    a = y[1][0]
    rows = []
    p = np.array([lam0])
    fac = 1.10
    t0 = time.time()
    lc = 1 / (2 * K)
    while a < a_max and fac > 1.0005 and time.time() - t0 < 240:
        an = a * fac
        def f(t, u, par):
            return rhs(t, u, K, "compatible")
        def bc(ya, yb, par, an=an):
            return np.array([ya[0] - par[0], ya[2] - 1, ya[4] + S, yb[0], yb[2], ya[1] - an])
        s = solve_bvp(f, bc, x, y, p=p, tol=tol, max_nodes=300000)
        if not s.success:
            fac = 1 + (fac - 1) / 2
            continue
        x, y, p, a = s.x, s.y, s.p, an
        lam = float(p[0])
        rows.append((K, S, a, lam, 1 - lam / lc, a * np.sqrt(1 - lam / lc)))
    return rows


if __name__ == "__main__":
    part = int(sys.argv[1]) if len(sys.argv) > 1 else -1
    cases = CASES if part < 0 else CASES[part::2]
    out = [("K", "S", "Fp0", "lambda", "eps", "Fp0_sqrt_eps")]
    for K, S in cases:
        r = switch(K, S)
        lam = np.array([q[3] for q in r])
        mono = bool(np.all(np.diff(np.abs(lam)) > 0))
        out.extend(r)
        print(K, S, len(r), "Fp0_max=%.1f" % r[-1][2], "eps_min=%.2e" % r[-1][4], "|lambda| increasing with F'(0):", mono, flush=True)
    name = "parameter_switch_continuation.csv" if part < 0 else "parameter_switch_part%d.csv" % part
    with open(os.path.join(OUT, name), "w", newline="") as fh:
        csv.writer(fh).writerows(out)
