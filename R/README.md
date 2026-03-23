# polyvar

Efficient Variance QTL Identification Using PolyVAR (PV6)

## Overview

`polyvar` implements the PV6 Augmented Quantile Kruskal-Wallis method for 
genome-wide variance QTL detection. It takes REGENIE Step 1 LOCO predictions 
as input and runs a genome-wide scan at **O(n) per SNP** using the Quantile KW 
algorithm, achieving ~2.3× overhead over Levene/BF while preserving 
distribution-free calibration.

**Key features:**
- Joint OLS removal of linear + quadratic genotype mean effects (eliminates the Quadratic-G phantom)
- Quantile KW (K=50 bins): O(n log K) ≈ O(n), ARE ≈ 0.999 vs exact KW
- Vectorised Armadillo BLAS matrix operations for the OLS step
- OpenMP parallelisation across SNP batches
- MVDS score for mean/variance decomposition per locus
- Full compatibility with REGENIE Step 1 LOCO predictions

## Installation

```r
# Install dependencies first
install.packages(c("Rcpp", "RcppArmadillo", "data.table", "pgenlibr"))

# Install from source
devtools::install_local("polyvar/")

# Or from GitHub (once released)
# devtools::install_github("kushaldey/polyvar")
```

**System requirements:**
- REGENIE v3.3+ (for Step 1 LOCO predictions): https://rgcgithub.github.io/regenie/
- C++ compiler with OpenMP support (GCC ≥ 9 or Clang ≥ 10)

## Workflow

### Step 0: LD pruning (run once)
```bash
plink2 --bfile ukbb_array \
       --maf 0.01 --geno 0.1 --hwe 1e-15 \
       --indep-pairwise 1000 100 0.9 \
       --out pruned
```

### Step 1: REGENIE LOCO predictions (in R)
```r
library(polyvar)

step1 <- polyvar_regenie_step1(
  plink_prefix = "ukbb_array",
  pheno_file   = "proteins.tsv",
  covar_file   = "covariates.tsv",
  out_prefix   = "results/regenie_step1/step1",
  prune_in     = "pruned.prune.in",
  n_threads    = 20L,
  regenie_bin  = "/path/to/regenie"
)
# Produces: results/regenie_step1/PROT1_loco.gz, PROT2_loco.gz, ...
```

### Step 2: PV6 vQTL scan (one phenotype)
```r
polyvar_scan(
  pheno_file  = "proteins.tsv",
  pheno_name  = "PROT1",
  loco_file   = "results/regenie_step1/PROT1_loco.gz",
  pgen_prefix = "ukbb_wgs",    # PLINK2 .pgen files (one per chrom or combined)
  out_prefix  = "results/pv6/PROT1",
  batch_size  = 2000L,         # SNPs per batch
  n_threads   = 8L,            # OpenMP threads
  K           = 50L            # Quantile KW bins
)
# Produces: results/pv6/PROT1.tsv.gz
```

### Step 3: All 1500 proteins (HPC — one phenotype per job)
```bash
#!/bin/bash
# submit_polyvar.sh — submit one SLURM job per phenotype
PHENOS=$(head -1 proteins.tsv | cut -f3-)
for PHENO in $PHENOS; do
  sbatch --cpus-per-task=8 --mem=32G --time=4:00:00 \
    --wrap="Rscript run_polyvar.R $PHENO"
done
```

```r
# run_polyvar.R
args <- commandArgs(trailingOnly=TRUE)
pheno <- args[1]
library(polyvar)
polyvar_scan(
  pheno_file  = "proteins.tsv",
  pheno_name  = pheno,
  loco_file   = paste0("regenie_step1/", pheno, "_loco.gz"),
  pgen_prefix = "ukbb_wgs",
  out_prefix  = paste0("results/pv6/", pheno),
  n_threads   = 8L
)
```

### Step 4: Post-processing
```r
library(data.table)

# Combine all results
files   <- list.files("results/pv6", pattern="\\.tsv\\.gz$", full.names=TRUE)
all_res <- rbindlist(lapply(files, fread))

# Classify loci
all_res <- polyvar_classify(all_res)
table(all_res$locus_class)

# Clump to lead SNPs
leads <- polyvar_clump(all_res, window_kb=1000, p_threshold=5e-8)
```

## Output format

Each phenotype produces a `.tsv.gz` file:

| Column | Description |
|--------|-------------|
| pheno | Phenotype name |
| chrom | Chromosome |
| pos | Base-pair position |
| snpid | Variant ID |
| a1/a2 | Alleles |
| maf | Minor allele frequency |
| beta_hat | OLS coefficient on g* |
| delta_hat | OLS coefficient on g*²-1 |
| p_var | PV6 Quantile KW p-value (2 df) ← vQTL test |
| p_mean | Approximate GWAS p-value (1 df) |
| mvds | Mean-Variance Decomposition Score ∈ [0,1] |

**MVDS interpretation:**
- MVDS ≈ 0: pure mQTL (mean effect only)
- MVDS ≈ 1: pure vQTL (GxE candidate)
- MVDS ∈ (0.2, 0.8): dual association

## Speed (CPU, n=52,000, 15M SNPs)

| Cores | Per phenotype | 1500 proteins |
|-------|---------------|---------------|
| 1 | ~13 hours | — |
| 8 | ~1.6 hours | — |
| 400 (HPC, 1 pheno/core) | ~1.6 hours | **~3.5 hours** |

## Algorithm summary

1. **RINT**: rank-based inverse normal transformation of phenotype
2. **LOCO residuals**: r_i = RINT(Y_i) - phi_i^(-c) from REGENIE
3. **Joint OLS**: regress r_i on [g*_i, g*_i²-1] via batched Armadillo BLAS
4. **Augmented residuals**: e_aug = r - beta*g* - delta*(g*²-1)
5. **Quantile KW**: bin |e_aug| into K=50 quantile bins, compute KW H from mid-ranks
6. **MVDS**: -log10(p_var) / (-log10(p_var) + (-log10(p_mean)))
