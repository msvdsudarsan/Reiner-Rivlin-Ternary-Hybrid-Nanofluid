"""Design envelope: admissible region Omega*|lambda| < 1/(2 tau2) for the fluids of Section 4.
tau2 values: PDMS from eta_0 (estimated from the published viscosity curves) and the tabulated |Psi_2| quoted in the text (Di Landro et al. 2003),
class estimates from chi*Psi1/eta0, assumed fluid from the worked example."""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figures")
os.makedirs(OUT, exist_ok=True)
fluids = [("PDMS 20", 3.2e-4, "-"), ("PDMS 100", 1.4e-3, "-"), ("PDMS 600", 0.069, "-"),
          ("Concentrated polymer solution (class estimate)", 0.025, "--"),
          ("Micellar CPyCl/NaSal (class estimate)", 0.70, "--"),
          ("Assumed laboratory fluid", 1.0e-3, ":")]
om = np.logspace(-1, 3, 200)
plt.rcParams.update({"font.size": 8, "font.family": "serif"})
fig, ax = plt.subplots(figsize=(3.4, 3.9))
cols = ["#1b6ca8", "#2a9d8f", "#c0392b", "#7a5195", "#e07a1f", "#555555"]
for (n, t2, ls), c in zip(fluids, cols):
    ax.plot(om, 1 / (2 * t2 * om), ls, color=c, lw=1.3, label=n)
ax.axvline(300 * 2 * np.pi / 60, color="k", lw=0.8, ls="-.")
ax.text(31.4 * 1.1, 2e-2, "300 rpm", rotation=90, fontsize=7, va="bottom")
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlim(0.1, 1e3); ax.set_ylim(1e-2, 1e3)
ax.set_xlabel(r"$\Omega$ (rad s$^{-1}$)"); ax.set_ylabel(r"$|\lambda|$")
ax.legend(fontsize=5.6, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, frameon=False)
ax.grid(alpha=0.25, lw=0.4)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "design_envelope.pdf"), bbox_inches="tight")
print("saved")
