"""Wall-minimum figure: K=-0.02, S=0 (the case where the wall is temporarily not the minimum of F).
Natural continuation in lambda with small steps. Writes ../figures/wall_minimum.pdf and
../data/verification/wall_dip_K002_S0.csv.   Run from the python directory (about 3-4 minutes)."""
import csv, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from compatible_model import solve

HERE = os.path.dirname(os.path.abspath(__file__))
FIG, DATA = os.path.join(HERE, "..", "figures"), os.path.join(HERE, "..", "data", "verification")
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9.5, "legend.fontsize": 8, "xtick.labelsize": 8.5,
                     "ytick.labelsize": 8.5, "axes.spines.top": False, "axes.spines.right": False,
                     "font.family": "serif", "mathtext.fontset": "stix"})
BLUE, ORANGE, GRAY = "#1f5fa8", "#d1661c", "#555555"
K, S = -0.02, 0.0
lc = 1 / (2 * K)
g = np.linspace(0, 30, 3001)
show = [0.20, 0.43, 0.60, 0.87]            # fractions of lambda_c for the profiles
prof, rows, prev, lam, step = {}, [], None, -0.01, 0.25
t = solve(K, S, lam, "compatible", None, 1e-7, L=30.0); prev = t
while lam > 0.99 * lc:
    l2 = max(lam - step, 0.99 * lc)
    t = solve(K, S, l2, "compatible", prev, 1e-7, L=30.0, max_nodes=300000)
    if t.status:
        step /= 2
        assert step > 1e-3, "continuation stalled"
        continue
    prev, lam, step = t, l2, min(step * 1.5, 1.0)
    F = t.sol(g)[0]
    rows.append((lam / lc, lam, float(F[0] - F.min()), float((1 - 2 * K * F).min()), float(t.y[1][0])))
    for f in show:
        if f not in prof and lam / lc >= f - 1e-12 and lam / lc <= f + step / abs(lc) + 1e-9:
            prof[f] = (lam, F.copy())
with open(os.path.join(DATA, "wall_dip_K002_S0.csv"), "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["lambda_over_lambda_c", "lambda", "F0_minus_minF", "min_1_minus_2KF", "Fp0"]); w.writerows(rows)
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9))
cols = ["#7a9cc6", BLUE, ORANGE, "k"]
for c, f in zip(cols, show):
    if f in prof:
        l, F = prof[f]; m = g <= 0.8
        ax[0].plot(g[m], F[m] - F[0], color=c, lw=1.2, label=r"$\lambda/\lambda_c=%.2f$" % (l / lc))
ax[0].axhline(0, color=GRAY, lw=0.6, ls=":")
ax[0].set_ylim(-0.25, 1.5)
ax[0].set_xlabel(r"$\eta$"); ax[0].set_ylabel(r"$F(\eta)-F(0)$"); ax[0].set_title("(a) profiles, $K=-0.02$, $S=0$", fontsize=9)
ax[0].legend(frameon=False, loc="upper left")
r = np.array(rows)
ax[1].plot(r[:, 0], r[:, 2], color=BLUE, lw=1.3)
ax[1].axhline(0, color=GRAY, lw=0.6, ls=":")
ax[1].set_xlabel(r"$\lambda/\lambda_c$"); ax[1].set_ylabel(r"$F(0)-\min_\eta F$")
ax[1].set_title("(b) depth of the interior dip", fontsize=9)
fig.tight_layout(); fig.savefig(os.path.join(FIG, "wall_minimum.pdf")); print("ok", len(rows), r[:, 2].max())
