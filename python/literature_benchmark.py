"""Benchmark at the operating point of Puspanathan et al. (2024): K=1.5, lambda=-2.4, S=5.6.

The reduced problem has more than one solution here, so the branch has to be named.
 1. direct solve from the standard exponential starting profile (L = 25);
 2. continuation in lambda from the Newtonian flow (lambda = 0) in 13 steps.
Expected output: zero-gradient 2.5190 (direct) and 4.0383 (continuation); compatible 0.6390 (direct).
"""
import warnings
import numpy as np
from compatible_model import solve

warnings.filterwarnings("ignore")
K, S, LAM = 1.5, 5.6, -2.4
for kind in ("zero-gradient", "compatible"):
    s = solve(K, S, LAM, kind, tol=1e-8, L=25.0)
    print(f"{kind:14s} direct       status={s.status}  F'(0)={s.y[1][0]:.4f}")
prev = None
for lam in np.linspace(0, LAM, 13):
    prev = solve(K, S, lam, "zero-gradient", prev=prev, tol=1e-8, L=25.0)
print(f"{'zero-gradient':14s} continuation status={prev.status}  F'(0)={prev.y[1][0]:.4f}")
