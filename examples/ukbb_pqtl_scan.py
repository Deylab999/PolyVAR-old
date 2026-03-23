"""PolyVAR pQTL scan example (UK Biobank, Python interface)."""
import pandas as pd
from polyvar import PolyVAR, polyvar_scan
from polyvar.core import excess_kurtosis

pheno = pd.read_csv("phenotypes.tsv", sep="\t")
y     = pheno["IL6"].values

# Diagnose
pv   = PolyVAR(method="Omni")
diag = pv.diagnose(y)
print(diag["recommendation"])

# Genome-wide scan
polyvar_scan(
    pheno_file="phenotypes.tsv", pheno_name="IL6",
    loco_file="regenie_step1_loco.tsv",
    pgen_prefix="/data/ukbb/chr",
    out_prefix="results/IL6_vqtl",
    method="Omni", maf_min=0.001, alpha_out=1e-5,
)

# Post-vQTL: use fixed method
post_method = "KW" if excess_kurtosis(y) > 3.0 else "F"
pv_post = PolyVAR(method=post_method)
