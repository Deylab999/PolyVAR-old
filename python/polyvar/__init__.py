"""
PolyVAR: Adaptive Genome-Wide Variance QTL Detection.

Primary interface:
    PolyVAR         — class wrapping all six methods
    polyvar_scan    — genome-wide scan function

Methods:
    polyvar_omni    — kurtosis-adaptive selector (recommended)
    polyvar_kw      — Kruskal-Wallis rank test
    polyvar_f       — parametric F-test
    levene          — classical Levene test
    bf_rint         — Brown-Forsythe with RINT
    bartlett        — Bartlett test (Gaussian only)

Post-vQTL analysis:
    Use PolyVAR(method='KW') or PolyVAR(method='F') only.
    Do NOT use method='Omni' for post-hoc conditional tests —
    the adaptive selector invalidates the null distribution at
    discovery-selected variants.
"""

from .core import PolyVAR
from .methods import (
    polyvar_omni, polyvar_kw, polyvar_f,
    levene, bf_rint, bartlett
)
from .scan import polyvar_scan

__version__ = "0.3.0"
__author__  = "Kushal K. Dey"
__all__     = [
    "PolyVAR", "polyvar_scan",
    "polyvar_omni", "polyvar_kw", "polyvar_f",
    "levene", "bf_rint", "bartlett",
]
