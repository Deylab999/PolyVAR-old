"""
PolyVAR core: preprocessing utilities and PolyVAR class.
NumPy/SciPy implementations mirroring the Rcpp kernels.
"""

import warnings
import numpy as np
from scipy import stats
from typing import Literal, Optional

__all__ = [
    "PolyVAR", "rint_transform", "excess_kurtosis",
    "compute_bin_boundaries",
    "_ols_adaptive", "_f_on_abs", "_kw_binned", "_kw_exact", "_bartlett"
]

# ═══════════════════════════════════════════════════════════════════════
#  Preprocessing
# ═══════════════════════════════════════════════════════════════════════

def rint_transform(y: np.ndarray) -> np.ndarray:
    """Rank-based inverse normal transform (Blom approximation).
    Maps marginal distribution to approximate N(0,1).
    Computed on raw LOCO residuals before any variance test.
    """
    n    = len(y)
    rank = stats.rankdata(y, method="average")
    return stats.norm.ppf((rank - 0.375) / (n + 0.25))

def excess_kurtosis(x: np.ndarray) -> float:
    """(1/n) sum z_i^4 - 3  where z_i = (x_i - mean) / std.
    Used by PolyVAR-Omni to select KW vs F.
    Computed on raw (pre-RINT) residuals — RINT erases distributional info.
    """
    z = (x - x.mean()) / x.std()
    return float(np.mean(z**4) - 3.0)

def compute_bin_boundaries(abs_resid: np.ndarray, K: int = 50) -> np.ndarray:
    """K-1 quantile boundaries from pooled |RINT(y)|.
    Precomputed once per phenotype; shared across all variants.
    """
    q = np.arange(1, K) / K
    return np.quantile(abs_resid, q)

# ═══════════════════════════════════════════════════════════════════════
#  Single-SNP variance test kernels
# ═══════════════════════════════════════════════════════════════════════

def _f_on_abs(ae: np.ndarray, grp: np.ndarray, K_g: int) -> float:
    """F-test on absolute deviations across K_g groups."""
    groups = [ae[grp == g] for g in range(K_g)]
    groups = [g for g in groups if len(g) > 0]
    if len(groups) < 2:
        return 1.0
    stat, pv = stats.f_oneway(*groups)
    return float(pv) if np.isfinite(pv) else 1.0

def _kw_binned(ae: np.ndarray, grp: np.ndarray, df: int,
               boundaries: np.ndarray, K: int) -> float:
    """KW with quantile-bin approximation: O(n log K) per variant."""
    n = len(ae)
    bins  = np.searchsorted(boundaries, ae, side="right")   # O(n log K)
    bcnt  = np.bincount(bins, minlength=K)
    cumul = np.concatenate([[0], np.cumsum(bcnt[:-1])])
    mid_ranks = cumul + (bcnt + 1.0) / 2.0
    rk = mid_ranks[bins]  # approximate ranks

    Kg  = df + 1
    Rbar = (n + 1.0) / 2.0
    H = 0.0
    for g in range(Kg):
        mask = grp == g
        ng   = mask.sum()
        if ng > 0:
            d  = rk[mask].mean() - Rbar
            H += ng * d * d
    H = H * 12.0 / (n * (n + 1))
    return float(stats.chi2.sf(max(H, 0), df=df))

def _kw_exact(ae: np.ndarray, grp: np.ndarray, df: int) -> float:
    """Exact KW with full sort: O(n log n) — fallback for rare MAF."""
    Kg = df + 1
    groups = [ae[grp == g] for g in range(Kg) if (grp == g).any()]
    if len(groups) < 2:
        return 1.0
    stat, pv = stats.kruskal(*groups)
    return float(pv)

def _bartlett(groups: list) -> float:
    """Bartlett likelihood-ratio test on per-group variances."""
    stat, pv = stats.bartlett(*groups)
    return float(pv)

# ═══════════════════════════════════════════════════════════════════════
#  Adaptive OLS helper
# ═══════════════════════════════════════════════════════════════════════

def _ols_adaptive(yr: np.ndarray, G: np.ndarray,
                  min_group: int = 100) -> dict:
    """Joint OLS on [g*, g*^2-1] with adaptive binary collapse.

    Returns dict with keys:
        ae, grp, df, bhat, dhat, s11, ssr, n, collapsed
    """
    n   = len(yr)
    paf = G.mean() / 2.0
    if paf < 1e-6 or paf > 1 - 1e-6:
        raise ValueError("MAF too extreme")
    denom = np.sqrt(2.0 * paf * (1.0 - paf))
    gs    = (G.astype(float) - 2.0 * paf) / denom
    g2c   = gs**2 - 1.0

    ng    = np.bincount(G, minlength=3)
    collapse = int(ng.min()) < min_group

    if collapse:
        s11  = np.dot(gs, gs)
        bhat = np.dot(gs, yr) / s11
        dhat = 0.0
        e    = yr - bhat * gs
        grp  = (G > 0).astype(int)
        df   = 1
    else:
        s11 = np.dot(gs, gs); s12 = np.dot(gs, g2c); s22 = np.dot(g2c, g2c)
        sy1 = np.dot(gs, yr); sy2 = np.dot(g2c, yr)
        det = s11 * s22 - s12**2
        bhat = (s22 * sy1 - s12 * sy2) / det
        dhat = (s11 * sy2 - s12 * sy1) / det
        e    = yr - bhat * gs - dhat * g2c
        grp  = G
        df   = 2

    ae  = np.abs(e)
    ssr = np.dot(e, e)
    return {"ae": ae, "grp": grp, "df": df,
            "bhat": bhat, "dhat": dhat, "s11": s11,
            "ssr": ssr, "n": n, "collapsed": collapse}

# ═══════════════════════════════════════════════════════════════════════
#  PolyVAR class
# ═══════════════════════════════════════════════════════════════════════

class PolyVAR:
    """PolyVAR variance QTL detector.

    Parameters
    ----------
    method : str
        "Omni" (default), "KW", or "F".
        For post-vQTL follow-up use "KW" or "F" only — see Notes.
    min_group : int
        Adaptive collapse threshold. Collapse to binary groups when
        min(n_g) < min_group. Default 100.
    K : int
        Number of quantile bins for KW approximation. Default 50.
    kurt_thresh : float
        Kurtosis threshold for Omni selection. Default 3.0.

    Notes
    -----
    **Post-vQTL analysis**: do not use method='Omni' for conditional tests,
    fine-mapping, or colocalisation. The kurtosis selector uses the same
    residuals as the test, invalidating the null distribution at variants
    selected after discovery. Use method='KW' or method='F' directly.
    """

    def __init__(
        self,
        method:       Literal["Omni", "KW", "F"] = "Omni",
        min_group:    int   = 100,
        K:            int   = 50,
        kurt_thresh:  float = 3.0,
    ):
        if method not in ("Omni", "KW", "F"):
            raise ValueError(f"method must be 'Omni', 'KW', or 'F'; got {method!r}")
        self.method      = method
        self.min_group   = min_group
        self.K           = K
        self.kurt_thresh = kurt_thresh

    # ── Single-SNP test ───────────────────────────────────────────────────────
    def test(self, y_raw: np.ndarray, G: np.ndarray) -> dict:
        """Test a single variant.

        Parameters
        ----------
        y_raw : array (n,) — raw LOCO residuals (pre-RINT)
        G     : array (n,) int — genotype counts {0, 1, 2}

        Returns
        -------
        dict with p_var, p_mean, beta_hat, delta_hat, method_used, kurt, collapsed, df
        """
        from .methods import polyvar_omni, polyvar_kw, polyvar_f
        if self.method == "Omni":
            return polyvar_omni(y_raw, G,
                                min_group=self.min_group, K=self.K,
                                kurt_thresh=self.kurt_thresh)
        elif self.method == "KW":
            r = polyvar_kw(y_raw, G, min_group=self.min_group, K=self.K)
            r["method_used"] = "KW"; return r
        else:
            r = polyvar_f(y_raw, G, min_group=self.min_group)
            r["method_used"] = "F"; return r

    # ── Batch test (NumPy vectorised over B variants) ─────────────────────────
    def batch(
        self,
        yr:         np.ndarray,   # (n,)  RINT residuals
        y_raw:      np.ndarray,   # (n,)  raw residuals
        Gstar:      np.ndarray,   # (n, B) standardised genotypes
        G2c:        np.ndarray,   # (n, B) centred quadratic
        G_raw:      np.ndarray,   # (n, B) int genotypes
        boundaries: Optional[np.ndarray] = None,  # (K-1,)
    ) -> dict:
        """Batch test for B variants (NumPy implementation).

        For production genome-wide scans use the R package with Armadillo
        BLAS and OpenMP — it is 5-20x faster for large B.

        Parameters
        ----------
        yr         : (n,) RINT-transformed residuals
        y_raw      : (n,) raw residuals
        Gstar      : (n, B) standardised genotypes g*
        G2c        : (n, B) centred quadratic scores g*^2-1
        G_raw      : (n, B) int genotypes {0,1,2}
        boundaries : (K-1,) quantile boundaries; computed if None

        Returns
        -------
        dict: p_var (B,), p_mean (B,), beta_hat (B,), delta_hat (B,),
              method_used (str), kurt_raw (float), use_kw (bool)
        """
        n, B = Gstar.shape
        if boundaries is None:
            boundaries = compute_bin_boundaries(np.abs(yr), self.K)

        # Omni: decide once per phenotype
        kurt_raw = excess_kurtosis(y_raw)
        if self.method == "Omni":
            use_kw = (kurt_raw > self.kurt_thresh)
        else:
            use_kw = (self.method == "KW")

        # Batched sufficient statistics (vectorised)
        s11 = (Gstar ** 2).sum(0)           # (B,)
        s12 = (Gstar * G2c).sum(0)
        s22 = (G2c ** 2).sum(0)
        sy1 = Gstar.T @ yr                  # (B,)
        sy2 = G2c.T   @ yr

        ng_min = np.array([G_raw[:, b].min() for b in range(B)])  # could vectorise
        # (for large B, use np.apply_along_axis or numba)

        p_var    = np.ones(B)
        p_mean   = np.ones(B)
        beta_hat = np.zeros(B)
        delta_hat= np.zeros(B)

        for b in range(B):
            ng_b = np.bincount(G_raw[:, b], minlength=3)
            col  = int(ng_b.min()) < self.min_group

            if col:
                bh = sy1[b] / s11[b]; dh = 0.0; df = 1
                e  = yr - bh * Gstar[:, b]
                grp = (G_raw[:, b] > 0).astype(int)
            else:
                det = s11[b]*s22[b] - s12[b]**2
                bh  = (s22[b]*sy1[b] - s12[b]*sy2[b]) / det
                dh  = (s11[b]*sy2[b] - s12[b]*sy1[b]) / det; df = 2
                e   = yr - bh * Gstar[:, b] - dh * G2c[:, b]
                grp = G_raw[:, b]

            ae  = np.abs(e)
            ssr = np.dot(e, e)

            if use_kw:
                if col and ng_b[1:].sum() < 200:
                    p_var[b] = _kw_exact(ae, grp, df)
                else:
                    p_var[b] = _kw_binned(ae, grp, df, boundaries, self.K)
            else:
                p_var[b] = _f_on_abs(ae, grp, df + 1)

            se2 = ssr / ((n - df - 1) * s11[b])
            p_mean[b]   = float(2 * stats.t.sf(abs(bh / np.sqrt(se2)), df=n-df-1))
            beta_hat[b] = bh; delta_hat[b] = dh

        return {"p_var": p_var, "p_mean": p_mean,
                "beta_hat": beta_hat, "delta_hat": delta_hat,
                "method_used": "KW" if use_kw else "F",
                "kurt_raw": float(kurt_raw), "use_kw": use_kw}

    def diagnose(self, y_raw: np.ndarray) -> dict:
        """Report kurtosis and selected test for a phenotype."""
        kurt = excess_kurtosis(y_raw)
        sel  = "KW" if kurt > self.kurt_thresh else "F"
        rec  = ("Heavy-tailed phenotype → PolyVAR-KW selected"
                if sel == "KW" else
                "Near-Gaussian phenotype → PolyVAR-F selected")
        return {"kurt": float(kurt), "selected_test": sel,
                "recommendation": rec, "kurt_thresh": self.kurt_thresh}
