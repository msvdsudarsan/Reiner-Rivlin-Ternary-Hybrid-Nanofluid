"""Torque coefficient C = -(1 - 2 K lambda) G'(0) on a contracting disk (S = 0) for Newtonian fluid and two PDMS-derived inputs (published rheological data)
at 300 rpm. Writes data/torque_contracting.csv, figures/torque_contracting.pdf and prints the values quoted in the manuscript."""
import csv, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import brentq
from compatible_model import solve

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
OMEGA = 300 * 2 * np.pi / 60

def branch(K, lam_end, n=115, tol=1e-8, L=30.0):
    """Continuation in K at lambda = 0, then in lambda; returns [(lambda, sol), ...]."""
    sol = None
    for k in np.linspace(0.0, K, 80):
        sol_new = solve(float(k), 0.0, 0.0, "compatible", sol, tol, L=L)
        assert sol_new.status == 0
        sol = sol_new
    out = [(0.0, sol)]
    for lam in np.linspace(0.0, lam_end, n + 1)[1:]:
        sol = solve(K, 0.0, float(lam), "compatible", sol, tol, L=L)
        assert sol.status == 0, (K, lam)
        out.append((float(lam), sol))
    return out

cases = [("Newtonian", 0.0), ("PDMS 100", -1.45e-3 * OMEGA), ("PDMS 600", -0.069 * OMEGA)]
rows = [("fluid", "K", "lambda", "Gp0", "torque_coefficient")]
plt.rcParams.update({"font.family": "serif", "font.size": 9, "pdf.fonttype": 42})
fig, ax = plt.subplots(figsize=(3.5, 2.6))
for (name, K), st in zip(cases, ["k-", "C0--", "C3-."]):
    br = branch(K, -0.22)
    lam = np.array([b[0] for b in br]); gp = np.array([b[1].y[3, 0] for b in br])
    C = -(1 - 2 * K * lam) * gp
    rows += [(name, K, l, g, c) for l, g, c in zip(lam, gp, C)]
    ax.plot(lam, C, st, label=name)
    for target in (0.0, -0.05, -0.1, -0.2):
        i = int(np.argmin(abs(lam - target))); print(name, "K=%.5f lambda=%.3f C=%.5f" % (K, lam[i], C[i]))
    j = np.where(np.diff(np.sign(C)) != 0)[0]
    if len(j):
        i = int(j[0]); base = br[i][1]
        z = brentq(lambda l: solve(K, 0.0, float(l), "compatible", base, 1e-9, L=30.0).y[3, 0], lam[i + 1], lam[i])
        print(name, "torque changes sign at lambda=%.4f, lambda/lambda_c=%.3f" % (z, z * 2 * K))
ax.axhline(0, color="0.6", lw=0.6)
ax.set_xlabel(r"$\lambda$"); ax.set_ylabel(r"$C_M=-(1-2K\lambda)\,G'(0)$")
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig(os.path.join(ROOT, "figures", "torque_contracting.pdf"), metadata={"CreationDate": None})
with open(os.path.join(ROOT, "data", "torque_contracting.csv"), "w", newline="") as fh:
    csv.writer(fh).writerows(rows)

print("\nTable values at exact lambda (C_M):")
for name, K in cases:
    br = branch(K, -0.2, n=40)
    print(name, " ".join("%.0e:%.5f" % (b[0], -(1 - 2 * K * b[0]) * b[1].y[3, 0]) for b in br if min(abs(b[0] - t) for t in (0, -0.05, -0.1, -0.15, -0.2)) < 1e-9))
