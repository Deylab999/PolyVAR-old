# PolyVAR pQTL scan example (UK Biobank)
library(polyvar)

# 1. Diagnose phenotype
pheno <- read.table("phenotypes.tsv", header=TRUE, sep="\t")
y     <- pheno$IL6
cat(polyvar_diagnose(y)$recommendation, "\n")

# 2. Genome-wide scan
polyvar_scan(
  pheno_file="phenotypes.tsv", pheno_name="IL6",
  loco_file="regenie_step1_loco.tsv",
  pgen_prefix="/data/ukbb/chr",
  out_prefix="results/IL6_vqtl",
  method="Omni", n_threads=16L,
  maf_min=0.001, alpha_out=1e-5
)

# 3. Post-vQTL conditional analysis — use fixed method, NOT Omni
post_method <- if (kurtosis_excess(y) > 3) "KW" else "F"
cat("Post-vQTL method:", post_method, "\n")
# result <- polyvar(y_conditional, G_lead, method=post_method)
