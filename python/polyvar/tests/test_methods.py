"""Numerical correctness tests: Python implementations."""
import pytest
import numpy as np
from polyvar import polyvar_omni, polyvar_kw, polyvar_f, levene, bf_rint
from polyvar.core import rint_transform, excess_kurtosis

np.random.seed(42)
N = 5000

def make_data(seed=1, maf=0.25, beta=0.0):
    rng = np.random.default_rng(seed)
    p = maf; q = 1-p
    G = rng.choice([0,1,2], size=N, p=[q**2, 2*p*q, p**2])
    y = beta * G + rng.standard_normal(N)
    return y, G

def test_rint_approx_normal():
    y = np.random.normal(size=1000)
    yr = rint_transform(y)
    assert abs(yr.mean()) < 0.05
    assert abs(yr.std() - 1.0) < 0.05

def test_kurtosis_gaussian():
    assert abs(excess_kurtosis(np.random.normal(size=10000))) < 0.3

def test_kurtosis_heavy():
    u = np.random.uniform(0.01, 1, 10000)
    y = (1/u**2); y = (y - y.mean())/y.std()
    assert excess_kurtosis(y) > 50

@pytest.mark.parametrize("fn,name", [
    (lambda y,G: polyvar_omni(y,G)["p_var"],  "omni"),
    (lambda y,G: polyvar_kw(y,G)["p_var"],    "kw"),
    (lambda y,G: polyvar_f(y,G)["p_var"],     "f"),
    (lambda y,G: levene(y,G)["p_var"],         "levene"),
    (lambda y,G: bf_rint(y,G)["p_var"],        "bf"),
])
def test_fpr_calibration(fn, name):
    pvals = [fn(*make_data(s)) for s in range(200)]
    fpr = np.mean(np.array(pvals) < 0.05)
    assert 0.02 <= fpr <= 0.09, f"{name}: FPR={fpr:.3f}"

def test_omni_selects_kw_for_heavy():
    u = np.random.uniform(0.01,1,N); y = 1/u**2; y=(y-y.mean())/y.std()
    G = np.random.choice([0,1,2], N)
    assert polyvar_omni(y, G)["method_used"] == "KW"

def test_omni_selects_f_for_gaussian():
    y = np.random.normal(size=N)
    G = np.random.choice([0,1,2], N)
    assert polyvar_omni(y, G)["method_used"] == "F"

def test_adaptive_collapse_rare_maf():
    rng = np.random.default_rng(99)
    G = rng.choice([0,1,2], N, p=[0.9801, 0.0198, 0.0001])
    y = rng.standard_normal(N)
    r = polyvar_kw(y, G)
    assert r["collapsed"] is True and r["df"] == 1

def test_no_collapse_common_maf():
    y, G = make_data(maf=0.25)
    r = polyvar_f(y, G)
    assert r["collapsed"] is False and r["df"] == 2
