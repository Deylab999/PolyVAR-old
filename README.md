# PolyVAR: Adaptive Genome-Wide Variance QTL Detection

[![R-CMD-check](https://github.com/[ORG]/polyvar/actions/workflows/r-check.yml/badge.svg)](https://github.com/[ORG]/polyvar/actions)
[![Python CI](https://github.com/[ORG]/polyvar/actions/workflows/python-ci.yml/badge.svg)](https://github.com/[ORG]/polyvar/actions)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![bioRxiv](https://img.shields.io/badge/bioRxiv-preprint-blue)](https://doi.org/10.1101/[PLACEHOLDER])

**PolyVAR** detects variance quantitative trait loci (vQTL) at biobank scale, handling the distributional complexity of blood proteomics and metabolomics phenotypes. The primary method, **PolyVAR-Omni**, adaptively selects between a Kruskal–Wallis rank test and a parametric F-test based on the excess kurtosis of the phenotype residuals — once per phenotype before the genome-wide scan, preserving valid p-value calibration across all variants.

---

## Overview

| Method | Description | Best for |
|--------|-------------|----------|
| **PolyVAR-Omni** | Kurtosis-adaptive selector (primary) | All phenotypes |
| PolyVAR-KW | Kruskal–Wallis rank test | Heavy tails, outlier contamination |
| PolyVAR-F | Parametric F-test (Levene-type) | Near-Gaussian phenotypes |
| Levene | Classical group-mean centering F | Baseline comparison |
| BF+RINT | Brown–Forsythe median centering | Skewed distributions |
| Bartlett | Likelihood-ratio variance test | Gaussian only |

**Key features:**
- Adaptive binary collapse at rare MAF (< 100 minor homozygotes) prevents RINT compression false positives
- Quantile-bin KW approximation: O(n log K) per variant instead of O(n log n)
- Batched Armadillo BLAS for OLS — identical parallelism strategy to tensorQTL
- OpenMP parallel over variant batches
- REGENIE LOCO integration for population-structure correction
- Both **R** (Rcpp/Armadillo) and **Python** (via rpy2 or native numpy) interfaces

---

## Repository structure

```
polyvar/
├── R/                          # R package (Rcpp/Armadillo)
│   ├── src/
│   │   └── polyvar_core.cpp    # All six methods in Rcpp
│   ├── R/
│   │   ├── polyvar_scan.R      # Genome-wide scan entry point
│   │   ├── polyvar_utils.R     # Exported R wrappers
│   │   └── RcppExports.R       # Auto-generated
│   ├── vignettes/
│   │   └── simulation-benchmark.Rmd
│   ├── DESCRIPTION
│   └── NAMESPACE
├── python/                     # Python package
│   └── polyvar/
│       ├── __init__.py
│       ├── core.py             # NumPy batch implementations
│       ├── scan.py             # Genome-wide scan (pgenlib)
│       ├── methods.py          # All six methods
│       └── tests/
├── docs/                       # Documentation
│   ├── methods/
│   │   └── polyvar_methods.md  # Methods description
│   └── api/
├── examples/                   # Example scripts
│   ├── ukbb_pqtl_scan.R
│   ├── ukbb_pqtl_scan.py
│   └── simulation_benchmark.R
├── tests/                      # Cross-language validation tests
│   └── validate_r_python.R
├── .github/
│   └── workflows/
│       ├── r-check.yml
│       └── python-ci.yml
├── LICENSE
├── CITATION.cff
└── README.md
```

---

## Installation

### R package

```r
# From GitHub (requires remotes)
remotes::install_github("[ORG]/polyvar/R")

# From source (requires Rcpp, RcppArmadillo)
install.packages(c("Rcpp", "RcppArmadillo"))
R CMD INSTALL R/
```

### Python package

```bash
# From GitHub
pip install git+https://github.com/[ORG]/polyvar.git#subdirectory=python

# From source
cd python && pip install -e .
```

---

## Quick start

### R

```r
library(polyvar)

# Single-SNP test
result <- polyvar(y_raw = residuals, G = genotypes, method = "Omni")
cat("p_var:", result$p_var, "| method selected:", result$method_used)

# Genome-wide scan (requires REGENIE LOCO predictions)
polyvar_scan(
  pheno_file  = "phenotypes.tsv",
  pheno_name  = "IL6",
  loco_file   = "regenie_step1_loco.tsv",
  pgen_prefix = "ukbb_chr",
  out_prefix  = "IL6_vqtl",
  method      = "Omni",
  n_threads   = 16L
)
```

### Python

```python
import numpy as np
from polyvar import PolyVAR

pv = PolyVAR(method="Omni", min_group=100, K=50)

# Single SNP
result = pv.test(y_raw=residuals, G=genotypes)
print(f"p_var: {result['p_var']:.4f}  method: {result['method_used']}")

# Genome-wide scan
pv.scan(
    pheno_file  = "phenotypes.tsv",
    pheno_name  = "IL6",
    loco_file   = "regenie_step1_loco.tsv",
    pgen_prefix = "ukbb_chr",
    out_prefix  = "IL6_vqtl",
    n_threads   = 16
)
```

---

## Post-vQTL analysis

> ⚠️ **Important**: Do **not** use `method="Omni"` for post-hoc conditional tests, fine-mapping, or colocalisation. The kurtosis selector is computed from the same residuals used in the scan, which invalidates the null distribution at discovery-selected variants. Use `method="KW"` or `method="F"` directly for downstream analyses, choosing based on the kurtosis reported in the Omni scan output.

---

## Performance (n=52,000, B=2,000, 1 thread)

| Method | ms/SNP | 350k-variant chromosome | 16 threads |
|--------|--------|------------------------|------------|
| PolyVAR-Omni | 0.88 | 5.1 min | 19 sec |
| PolyVAR-F    | 0.88 | 5.1 min | 19 sec |
| PolyVAR-KW   | 4.97 | 29 min  | 109 sec |
| Levene        | 1.23 | 7.2 min | 27 sec |
| BF+RINT       | 4.12 | 24 min  | 90 sec |

---

## Citation

```bibtex
@article{dey2026polyvar,
  title   = {PolyVAR: Adaptive Genome-Wide Variance QTL Detection
             for Biobank-Scale Proteomics and Metabolomics},
  author  = {Dey, Kushal K.},
  journal = {Journal of the Royal Statistical Society: Series B},
  year    = {2026},
  note    = {Preprint: bioRxiv [PLACEHOLDER]}
}
```

---

## License

MIT © 2026 Kushal K. Dey. See [LICENSE](LICENSE).
