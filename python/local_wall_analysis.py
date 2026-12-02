"""Compare the leading-order wall relations with the computed near-boundary solutions.

Leading order near the wall singularity (K < 0, delta = 1 - 2KF -> 0):
    F'(0) = C eps^(-1/2),   F'(0) G'(0) -> 1/K^2,   eps = 1 - lambda/lambda_c.
Input : ../data/verification/near_boundary_offsets.csv   Output: local_wall_scaling.csv
Run from the python directory:  python local_wall_analysis.py
"""
import csv, os
import numpy as np
import pandas as pd

D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "verification")
d = pd.read_csv(os.path.join(D, "near_boundary_offsets.csv"))
d = d[d.converged == 1]
rows = [("K", "S", "n_points", "eps_min", "slope_Fp0_last4", "slope_wallshear_last4",
         "C_at_eps_1e-3", "C_at_eps_min", "K2_Fp0_Gp0_at_eps_min")]
for (K, S), g in d.groupby(["K", "S"]):
    g = g.sort_values("eps_target", ascending=False)
    e = g.eps_target.values
    sF = np.polyfit(np.log(e[-4:]), np.log(g.Fp0.values[-4:]), 1)[0]
    sW = np.polyfit(np.log(e[-4:]), np.log(g.wall_shear_resultant.values[-4:]), 1)[0]
    C = g.Fp0.values * np.sqrt(e)
    i3 = int(np.argmin(abs(e - 1e-3)))
    prod = K * K * g.Fp0.values[-1] * g.Gp0.values[-1]
    rows.append((K, S, len(e), e[-1], round(sF, 3), round(sW, 3), round(C[i3], 3), round(C[-1], 3), round(prod, 3)))
with open(os.path.join(D, "local_wall_scaling.csv"), "w", newline="") as fh:
    csv.writer(fh).writerows(rows)
for r in rows[1:]:
    print(r)
