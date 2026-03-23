"""
Six variance test methods — pure NumPy/SciPy implementations
mirroring the Rcpp kernels in polyvar_core.cpp.

All functions accept:
    y_raw : np.ndarray (n,) — raw LOCO residuals (pre-RINT)
    G     : np.ndarray (n,) int — genotype counts {0, 1, 2}

All functions return a dict with keys:
    p_var  : variance test p-value
    p_mean : mean association p-value (linear OLS t-test)
"""

import numpy as np
from scipy import stats
from .core import (
    rint_transform, excess_kurtosis, _ols_adaptive,
    _f_on_abs, _kw_binned, _kw_exact, _bartlett
)

__all__ = ["polyvar_omni","polyvar_kw","polyvar_f","levene","bf_rint","bartlett"]

# ── Levene ────────────────────────────────────────────────────────────────────
def levene(y_raw: np.ndarray, G: np.ndarray) -> dict:
    """
    Levene's test on RINT(y): center by within-group mean, F-test on |z_i|.
    Three genotype groups always used (no adaptive collapse).
    """
    yr   = rint_transform(y_raw)
    grps = [yr[G == g] for g in range(3)]
    # group-mean centering
    z    = np.abs(yr - np.array([np.mean(grps[g]) for g in range(3)])[G])
    stat, pv = stats.f_oneway(*[z[G == g] for g in range(3)])
    # mean test (linear OLS)
    pm = _linear_mean_p(yr, G)
    return {"p_var": float(pv), "p_mean": pm}

# ── Brown-Forsythe + RINT ─────────────────────────────────────────────────────
def bf_rint(y_raw: np.ndarray, G: np.ndarray) -> dict:
    """
    Brown-Forsythe test: center by within-group median of linear OLS residuals.
    More robust to skewness than mean centering; slower due to per-group sort.
    """
    yr    = rint_transform(y_raw)
    gs, _ = _standardise_g(G)
    bhat  = np.dot(gs, yr) / np.dot(gs, gs)
    e     = yr - bhat * gs
    medians = np.array([np.median(e[G == g]) for g in range(3)])
    z     = np.abs(e - medians[G])
    stat, pv = stats.f_oneway(*[z[G == g] for g in range(3)])
    pm = _linear_mean_p(yr, G)
    return {"p_var": float(pv), "p_mean": pm}

# ── Bartlett ──────────────────────────────────────────────────────────────────
def bartlett(y_raw: np.ndarray, G: np.ndarray) -> dict:
    """
    Bartlett's test on linear OLS residuals.
    Assumes Gaussian within-group residuals — FPR inflated under non-normality.
    """
    yr    = rint_transform(y_raw)
    gs, _ = _standardise_g(G)
    bhat  = np.dot(gs, yr) / np.dot(gs, gs)
    e     = yr - bhat * gs
    stat, pv = stats.bartlett(*[e[G == g] for g in range(3)])
    pm = _linear_mean_p(yr, G)
    return {"p_var": float(pv), "p_mean": pm}

# ── PolyVAR-KW ────────────────────────────────────────────────────────────────
def polyvar_kw(y_raw: np.ndarray, G: np.ndarray,
               min_group: int = 100, K: int = 50) -> dict:
    """
    PolyVAR-KW: adaptive OLS + Kruskal-Wallis on |e_aug|.
    Adaptive binary collapse when min(n_g) < min_group.
    Quantile-bin approximation (K bins) or exact KW for rare-MAF fallback.
    """
    yr  = rint_transform(y_raw)
    ols = _ols_adaptive(yr, G, min_group)
    ae, grp, df = ols["ae"], ols["grp"], ols["df"]
    n_carriers = np.sum(grp == 1) if ols["collapsed"] else None

    # exact KW if collapsed and few carriers
    if ols["collapsed"] and n_carriers < 200:
        pv = _kw_exact(ae, grp, df)
    else:
        boundaries = np.quantile(np.abs(yr), np.arange(1, K) / K)
        pv = _kw_binned(ae, grp, df, boundaries, K)

    pm = _mean_p_from_ols(ols)
    return {"p_var": float(pv), "p_mean": pm,
            "beta_hat": ols["bhat"], "delta_hat": ols["dhat"],
            "collapsed": ols["collapsed"], "df": df}

# ── PolyVAR-F ─────────────────────────────────────────────────────────────────
def polyvar_f(y_raw: np.ndarray, G: np.ndarray, min_group: int = 100) -> dict:
    """
    PolyVAR-F: adaptive OLS + F-test on |e_aug|.
    Equivalent to Levene's test at common MAF (Proposition 1 in paper).
    Faster than PolyVAR-KW; preferred for near-Gaussian phenotypes.
    """
    yr  = rint_transform(y_raw)
    ols = _ols_adaptive(yr, G, min_group)
    ae, grp, df = ols["ae"], ols["grp"], ols["df"]
    pv = _f_on_abs(ae, grp, df + 1)
    pm = _mean_p_from_ols(ols)
    return {"p_var": float(pv), "p_mean": pm,
            "beta_hat": ols["bhat"], "delta_hat": ols["dhat"],
            "collapsed": ols["collapsed"], "df": df}

# ── PolyVAR-Omni ──────────────────────────────────────────────────────────────
def polyvar_omni(y_raw: np.ndarray, G: np.ndarray,
                 min_group: int = 100, K: int = 50,
                 kurt_thresh: float = 3.0) -> dict:
    """
    PolyVAR-Omni: kurtosis-adaptive selector (primary recommended method).

    Selects KW if excess_kurtosis(y_raw) > kurt_thresh, else F.
    Selection is made on the raw (pre-RINT) residuals — RINT erases all
    distributional information so kurtosis of RINT(y) ≈ -0.007 always.

    For genome-wide scans, the selection is fixed once per phenotype
    (see PolyVAR.scan) so all variant p-values share a uniform null.

    For post-vQTL analysis, use polyvar_kw or polyvar_f directly.
    """
    kurt = excess_kurtosis(y_raw)
    if kurt > kurt_thresh:
        result = polyvar_kw(y_raw, G, min_group=min_group, K=K)
        result["method_used"] = "KW"
    else:
        result = polyvar_f(y_raw, G, min_group=min_group)
        result["method_used"] = "F"
    result["kurt"] = float(kurt)
    return result

# ── Internal helpers ──────────────────────────────────────────────────────────
def _standardise_g(G: np.ndarray):
    paf   = G.mean() / 2.0
    denom = np.sqrt(2 * paf * (1 - paf))
    gs    = (G - 2 * paf) / denom
    return gs, paf

def _linear_mean_p(yr: np.ndarray, G: np.ndarray) -> float:
    gs, _ = _standardise_g(G)
    s11   = np.dot(gs, gs)
    bhat  = np.dot(gs, yr) / s11
    e     = yr - bhat * gs
    n     = len(yr)
    se2   = np.dot(e, e) / ((n - 2) * s11)
    t     = bhat / np.sqrt(se2)
    return float(2 * stats.t.sf(np.abs(t), df=n - 2))

def _mean_p_from_ols(ols: dict) -> float:
    n, df = ols["n"], ols["df"]
    se2   = ols["ssr"] / ((n - df - 1) * ols["s11"])
    t     = ols["bhat"] / np.sqrt(se2)
    return float(2 * stats.t.sf(np.abs(t), df=n - df - 1))
