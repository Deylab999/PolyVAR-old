# PolyVAR — Python package

Python implementation of the PolyVAR framework for genome-wide variance QTL detection.

## Install

```bash
pip install git+https://github.com/[ORG]/polyvar.git#subdirectory=python
# With genome-wide scan support:
pip install "polyvar[scan] @ git+https://github.com/[ORG]/polyvar.git#subdirectory=python"
```

## Quick start

```python
import numpy as np
from polyvar import PolyVAR

pv = PolyVAR(method="Omni")

# Diagnose phenotype distribution
diag = pv.diagnose(y_raw=residuals)
print(diag["recommendation"])

# Single-SNP test
result = pv.test(y_raw=residuals, G=genotypes)
print(f"p_var={result['p_var']:.4f}  method={result['method_used']}")

# Genome-wide scan
from polyvar import polyvar_scan
polyvar_scan(
    pheno_file="phenotypes.tsv", pheno_name="IL6",
    loco_file="regenie_step1.tsv", pgen_prefix="chr",
    out_prefix="IL6_vqtl", method="Omni", n_threads=16
)
```

## Notes

- The Python batch implementation is a reference NumPy version.
  For production genome-wide scans, use the **R package** (Rcpp/Armadillo + OpenMP):
  it is 5–20× faster due to batched BLAS and compiled KW kernels.
- **Post-vQTL analysis**: use `method="KW"` or `method="F"` only — not `"Omni"`.
