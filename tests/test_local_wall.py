import os

import pandas as pd

D = os.path.join(os.path.dirname(__file__), "..", "data", "verification")


def test_local_wall_exponents():
    d = pd.read_csv(os.path.join(D, "local_wall_scaling.csv"))
    assert len(d) == 11
    assert d.slope_Fp0_last4.between(-0.52, -0.48).all()
    assert d.slope_wallshear_last4.between(0.48, 0.52).all()
    assert d.K2_Fp0_Gp0_at_eps_min.between(0.95, 1.15).all()
