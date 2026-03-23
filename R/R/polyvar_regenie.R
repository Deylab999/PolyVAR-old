#' Run REGENIE Step 1 to compute LOCO predictions
#'
#' Wraps the REGENIE command-line tool to compute Leave-One-Chromosome-Out
#' (LOCO) whole-genome ridge regression predictions.  These predictions
#' capture the polygenic background from all chromosomes except the one
#' being tested, providing the residuals used by \code{\link{polyvar_scan}}.
#'
#' @param plink_prefix  PLINK BED/BIM/FAM prefix for the genome-wide array
#'                      (used for ridge regression; should be LD-pruned).
#' @param pheno_file    Phenotype file (TSV: FID IID pheno1 pheno2 ...)
#' @param covar_file    Covariate file (TSV: FID IID cov1 cov2 ...)
#' @param out_prefix    Output prefix; REGENIE writes <out_prefix>_pred.list
#'                      and per-phenotype <out_prefix>_<pheno>_loco.gz
#' @param phenos        Character vector of phenotype names to include.
#'                      NULL (default) includes all phenotypes in pheno_file.
#' @param prune_in      Path to .prune.in file from LD pruning.
#'                      If NULL, REGENIE uses all variants (not recommended).
#' @param bsize         Block size for ridge regression (default 1000)
#' @param n_threads     Threads for REGENIE (default 4)
#' @param regenie_bin   Path to REGENIE binary (default: "regenie" on PATH)
#' @param extra_args    Character vector of additional REGENIE arguments.
#'
#' @details
#' Typical workflow:
#' \enumerate{
#'   \item LD-prune the genotype array:
#'     \code{plink2 --bfile array --indep-pairwise 1000 100 0.9 --out pruned}
#'   \item Run REGENIE Step 1:
#'     \code{polyvar_regenie_step1(plink_prefix, pheno_file, covar_file, out)}
#'   \item Run PV6 scan:
#'     \code{polyvar_scan(pheno_file, "prot1", loco_file, pgen_prefix, out)}
#' }
#'
#' @return Invisibly returns a named list with:
#'   \item{pred_list}{Path to the _pred.list file}
#'   \item{loco_files}{Named vector of LOCO prediction file paths per phenotype}
#'   \item{exit_code}{REGENIE exit code (0 = success)}
#'
#' @export
polyvar_regenie_step1 <- function(
    plink_prefix,
    pheno_file,
    covar_file,
    out_prefix,
    phenos      = NULL,
    prune_in    = NULL,
    bsize       = 1000L,
    n_threads   = 4L,
    regenie_bin = "regenie",
    extra_args  = character(0)
) {
  # Check REGENIE is available
  regenie_path <- Sys.which(regenie_bin)
  if (nchar(regenie_path) == 0 && !file.exists(regenie_bin)) {
    stop(
      "REGENIE not found: '", regenie_bin, "'\n",
      "Install from: https://rgcgithub.github.io/regenie/install/\n",
      "Or set regenie_bin = '/path/to/regenie'"
    )
  }

  # Build command
  args <- c(
    "--step", "1",
    "--bed",  plink_prefix,
    "--phenoFile", pheno_file,
    "--covarFile", covar_file,
    "--bsize", bsize,
    "--loocv",
    "--gz",
    "--out", out_prefix,
    "--threads", n_threads
  )

  if (!is.null(prune_in)) args <- c(args, "--extract", prune_in)
  if (!is.null(phenos))   args <- c(args, "--phenoColList",
                                    paste(phenos, collapse = ","))
  if (length(extra_args) > 0) args <- c(args, extra_args)

  cmd <- paste(c(regenie_bin, args), collapse = " ")
  message("[polyvar] Running REGENIE Step 1:")
  message("  ", cmd)

  exit_code <- system(cmd)
  if (exit_code != 0) warning("REGENIE exited with code: ", exit_code)

  # Locate output files
  pred_list <- paste0(out_prefix, "_pred.list")
  loco_files <- character(0)
  if (file.exists(pred_list)) {
    pred_df <- utils::read.table(pred_list, header = FALSE,
                                 stringsAsFactors = FALSE)
    loco_files <- stats::setNames(pred_df[, 2], pred_df[, 1])
  }

  invisible(list(
    pred_list  = pred_list,
    loco_files = loco_files,
    exit_code  = exit_code
  ))
}


#' Thin wrapper: run REGENIE Step 2 (mean GWAS) for MVDS computation
#'
#' @param bgen_dir    Directory containing per-chromosome BGEN files
#'                    (named ukb_chr1.bgen, ..., ukb_chr22.bgen)
#' @param sample_file BGEN .sample file
#' @param pheno_file  Phenotype file
#' @param covar_file  Covariate file
#' @param pred_list   Path to _pred.list from Step 1
#' @param out_prefix  Output prefix
#' @param n_threads   Threads for REGENIE
#' @param regenie_bin Path to REGENIE binary
#'
#' @return Invisibly returns the output directory.
#' @export
polyvar_regenie_step2 <- function(
    bgen_dir,
    sample_file,
    pheno_file,
    covar_file,
    pred_list,
    out_prefix,
    n_threads   = 4L,
    regenie_bin = "regenie"
) {
  out_dir <- dirname(out_prefix)
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

  for (chrom in 1:22) {
    bgen_file <- file.path(bgen_dir, paste0("ukb_chr", chrom, ".bgen"))
    if (!file.exists(bgen_file)) next

    args <- c(
      "--step", "2",
      "--bgen", bgen_file, "ref-first",
      "--sample", sample_file,
      "--phenoFile", pheno_file,
      "--covarFile", covar_file,
      "--pred", pred_list,
      "--bsize", "400",
      "--out", paste0(out_prefix, "_chr", chrom),
      "--gz",
      "--threads", n_threads
    )
    cmd <- paste(c(regenie_bin, args), collapse = " ")
    message("[polyvar] REGENIE Step 2, chr", chrom)
    system(cmd)
  }
  invisible(out_dir)
}
