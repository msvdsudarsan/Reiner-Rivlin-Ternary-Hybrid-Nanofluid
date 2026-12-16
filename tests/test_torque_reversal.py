"""Regression test for the contracting-disk torque sign change (S = 0, compatible closure).

The shrinking rate lambda_T at which G'(0) = 0 is checked against the values reported in
the manuscript: -0.4861 for a Newtonian fluid and about -0.213 for the measured PDMS 600
inputs (K = -2.1677). The Newtonian value is also required to agree for domain lengths
eta_inf = 30 and 45.
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "python"))
from torque_reversal import reversal


def test_newtonian_torque_reversal_and_domain_length():
    lam30, status30 = reversal(0.0, 30.0)
    lam45, status45 = reversal(0.0, 45.0)
    assert status30 == "sign change" and status45 == "sign change"
    assert abs(lam30 + 0.4861) < 5e-4
    assert abs(lam30 - lam45) < 1e-4


def test_pdms600_torque_reversal():
    lam, status = reversal(-2.1677, 30.0)
    assert status == "sign change"
    assert abs(lam + 0.213) < 1e-3
    # the sign change lies inside the admissible range lambda > lambda_c = 1/(2K)
    assert lam > 1.0 / (2 * -2.1677)
