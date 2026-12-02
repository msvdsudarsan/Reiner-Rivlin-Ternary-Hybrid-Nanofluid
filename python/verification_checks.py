"""Verification checks for the wall-singularity value lambda_c = 1/(2K) on the branch K < 0.

1. Near-boundary behaviour at geometric offsets eps = 1 - lambda/lambda_c (not a prescribed
   stopping fraction): F'(0), G'(0), wall-shear resultant, and eps*F'(0).
2. Profile check F(eta) - F(0) over the whole truncated domain, with two domain lengths.
3. Momentum residual of the three original (Cartesian, full-tensor) momentum equations
   evaluated on a computed profile.
Outputs go to ../data/verification/. Existing results and figures are not modified.
Run from the python directory:  python verification_checks.py
"""
import csv
import os
import numpy as np
import sympy as sp
from compatible_model import solve, numerators

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "verification")
os.makedirs(OUT, exist_ok=True)
CASES = [(-.05, 1.5), (-.1, .5), (-.1, 1.5), (-.15, 1), (-.2, .5), (-.2, 1.5),
         (-.2, 3), (-.3, .5), (-.3, 1.5), (-.3, 2), (-.4, 1.5)]
EPS = [1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5]


def wall_shear(K, lam, Fp, Gp):
    return (1 - 2 * K * lam) * np.hypot(Fp, Gp)


def offsets(cases=None, fname='near_boundary_offsets.csv'):
    cases = CASES if cases is None else cases
    rows = [("K", "S", "eps_target", "lambda", "converged", "tol_used", "Fp0", "Gp0",
             "wall_shear_resultant", "eps_times_Fp0", "min_D_over_eps")]
    sols = {}
    for K, S in cases:
        lc = 1 / (2 * K)
        sol = None
        for f in list(np.arange(0.05, 0.9, 0.05)):
            t = solve(K, S, float(f * lc), "compatible", sol, 1e-8)
            if t.status:
                break
            sol = t
        for eps in EPS:
            lam = (1 - eps) * lc
            ok = False
            for tol in (1e-8, 1e-6):
                t = solve(K, S, float(lam), "compatible", sol, tol, max_nodes=120000)
                if t.status == 0:
                    ok = True
                    break
            if not ok:
                rows.append((K, S, eps, lam, 0, "", "", "", "", "", ""))
                print(rows[-1], flush=True)
                break
            sol = t
            g = np.linspace(0, 25, 4001)
            D = 1 - 2 * K * sol.sol(g)[0]
            rows.append((K, S, eps, lam, 1, tol, sol.y[1, 0], sol.y[3, 0],
                         wall_shear(K, lam, sol.y[1, 0], sol.y[3, 0]), eps * sol.y[1, 0],
                         float(D.min() / eps)))
            print(rows[-1], flush=True)
        sols[(K, S)] = sol
        csv.writer(open(os.path.join(OUT, fname), 'w', newline='')).writerows(rows)
    csv.writer(open(os.path.join(OUT, fname), "w", newline="")).writerows(rows)


def profile_check():
    rows = [("K", "S", "lambda", "L", "tol", "min_F_minus_F0", "eta_at_min", "wall_is_minimum")]
    for K, S in CASES:
        lc = 1 / (2 * K)
        for L, tol in ((25.0, 1e-8), (35.0, 1e-8)):
            sol = None
            lam_t = 0.99 * lc
            for f in list(np.arange(0.05, 0.951, 0.05)) + [0.99]:
                t = solve(K, S, float(f * lc), "compatible", sol, tol, L=L, max_nodes=600000)
                if t.status:
                    break
                sol = t
            else:
                g = np.linspace(0, L, 20001)
                d = sol.sol(g)[0] - sol.sol(0)[0]
                i = int(np.argmin(d))
                rows.append((K, S, lam_t, L, tol, float(d[i]), float(g[i]), int(d[i] >= -1e-9)))
                print(rows[-1], flush=True)
                continue
            rows.append((K, S, "", L, tol, "failed", "", ""))
    csv.writer(open(os.path.join(OUT, "profile_check.csv"), "w", newline="")).writerows(rows)


def residual_check(K=-0.2, S=1.5, lam=-1.0):
    """Residuals of the three momentum components from the full Cartesian tensor divergence."""
    x, y, z, k = sp.symbols("x y z k", real=True)
    F = sp.Function("F")(z); G = sp.Function("G")(z); H = sp.Function("H")(z)
    u = sp.Matrix([x * F - y * G, y * F + x * G, H]); X = sp.Matrix([x, y, z])
    Lg = u.jacobian(X); A1 = Lg + Lg.T
    T = A1 + k * A1 * A1
    divT = sp.Matrix([sum(sp.diff(T[i, j], X[j]) for j in range(3)) for i in range(3)])
    mom = divT - Lg * u                     # equals grad p for an admissible flow
    f0, f1, f2, g0, g1, g2, h0 = sp.symbols("f0 f1 f2 g0 g1 g2 h0")
    r = sp.symbols("r", positive=True)
    rep = {sp.Derivative(F, (z, 2)): f2, sp.Derivative(G, (z, 2)): g2,
           sp.Derivative(F, z): f1, sp.Derivative(G, z): g1}
    comp = []
    for m in mom:
        e = m.subs(y, 0).doit().subs(sp.Derivative(H, (z, 2)), -2 * f1).subs(sp.Derivative(H, z), -2 * f0)
        e = e.subs(rep).subs({F: f0, G: g0, H: h0})
        comp.append(sp.lambdify((x, f0, f1, f2, g0, g1, g2, h0, k), e.subs(x, r).subs(r, x), "numpy"))
    rows = [("closure", "r", "eta", "radial_residual", "azimuthal_residual", "axial_residual")]
    for kind in ("compatible", "zero-gradient"):
        sol = None
        for l in np.arange(-0.1, lam - 1e-9, -0.1):
            sol = solve(K, S, float(l), kind, sol, 1e-9)
        for eta in (0.3, 1.0, 2.5):
            F0, F1, G0, G1, H0 = sol.sol(eta)
            nr, ng = numerators(F0, F1, G0, G1, H0, K, kind)
            Dn = 1 - 2 * K * F0
            F2, G2 = nr / Dn, ng / Dn
            for rr in (0.5, 1.0, 2.0):
                mx, my, mz = [c(rr, F0, F1, F2, G0, G1, G2, H0, K) for c in comp]
                # pressure gradient implied by the closure
                if kind == "compatible":
                    pr = 2 * K * rr * (F1 ** 2 + G1 ** 2)
                    P0p = 28 * K * F0 * F1 + 2 * F0 * H0 - 2 * F1
                    pz = P0p + rr ** 2 * K * 2 * (F1 * F2 + G1 * G2)
                else:
                    pr = 0.0
                    P0p = 28 * K * F0 * F1 + 2 * F0 * H0 - 2 * F1
                    pz = P0p
                rows.append((kind, rr, eta, float(mx - pr), float(my), float(mz - pz)))
    csv.writer(open(os.path.join(OUT, "momentum_residual.csv"), "w", newline="")).writerows(rows)
    print("residual rows", len(rows) - 1)
    for rw in rows[1:]:
        print(rw)


if __name__ == "__main__":
    residual_check()
    profile_check()
    offsets()
