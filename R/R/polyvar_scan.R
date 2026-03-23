#' Genome-wide PolyVAR vQTL scan
#'
#' Runs a genome-wide vQTL scan for one phenotype using REGENIE Step 1 LOCO
#' predictions. Three methods are available:
#'
#' \describe{
#'   \item{\strong{PolyVAR-Omni} (default)}{The primary recommended method.
#'     Selects between the KW and F internal tests based on the excess kurtosis
#'     of the raw LOCO residuals (\eqn{\kappa > 3} triggers KW). This selection
#'     is made \emph{once per phenotype} before the genome-wide scan, so all
#'     variants for a phenotype share the same test and p-values maintain a
#'     valid uniform null distribution under \eqn{H_0}. \strong{Do not use
#'     Omni for post-vQTL follow-up tests} (e.g.\ conditional analysis,
#'     colocalization); use "KW" or "F" directly.}
#'   \item{\strong{PolyVAR-KW}}{Kruskal-Wallis on absolute residuals, via
#'     O(n log K) quantile-bin approximation. Preferred for heavy-tailed
#'     phenotypes (kurtosis > 3), outlier contamination, and rare MAF
#'     scenarios.}
#'   \item{\strong{PolyVAR-F}}{Parametric F-test on absolute residuals.
#'     Preferred for near-Gaussian phenotypes and bimodal distributions.
#'     Identical to Levene's test in the common-MAF regime.}
#' }
#'
#' Adaptive collapse: when the expected minor-homozygote count
#' \eqn{E[n_{G=2}] = n \cdot p^2 < \code{min_group}}, genotypes are collapsed
#' to binary (carriers vs. non-carriers) and simple linear OLS (df = 1) is
#' used. This prevents RINT-induced variance compression that causes inflated
#' FPR at low MAF with strong mean effects.
#'
#' @param pheno_file  Path to phenotype TSV (FID, IID, pheno1, ...).
#' @param pheno_name  Column name of phenotype to analyse.
#' @param loco_file   Path to REGENIE Step 1 LOCO predictions
#'   (FID, IID, chr1_pred, ..., chr22_pred).
#' @param pgen_prefix PLINK2 .pgen/.pvar/.psam prefix.
#' @param out_prefix  Output prefix; results written to <out_prefix>.tsv.gz.
#' @param method      One of \code{"Omni"} (default), \code{"KW"}, \code{"F"}.
#' @param batch_size  SNPs per batch (default 2000).
#' @param n_threads   OpenMP threads (default 1).
#' @param K           Quantile bins for KW approximation (default 50).
#' @param min_group   Adaptive collapse threshold (default 100).
#' @param kurt_thresh Kurtosis threshold for Omni selection (default 3.0).
#' @param maf_min     Minimum MAF filter (default 0.001).
#' @param alpha_out   Output p-value threshold (default 1 = all SNPs).
#' @param chroms      Chromosomes to scan (default 1:22).
#'
#' @return Invisibly, the path to the output file.
#' @export
polyvar_scan <- function(
    pheno_file,
    pheno_name,
    loco_file,
    pgen_prefix,
    out_prefix,
    method      = "Omni",
    batch_size  = 2000L,
    n_threads   = 1L,
    K           = 50L,
    min_group   = 100L,
    kurt_thresh = 3.0,
    maf_min     = 0.001,
    alpha_out   = 1.0,
    chroms      = 1:22
) {
  method <- match.arg(method, c("Omni", "KW", "F"))

  message("[polyvar] Method: PolyVAR-", method)
  if (method == "Omni")
    message("  Kurtosis threshold: ", kurt_thresh,
            " (KW if kurt > thresh, else F)")

  # ── Load phenotype ──────────────────────────────────────────────────────────
  message("[polyvar] Loading phenotype: ", pheno_name)
  pheno_dt <- data.table::fread(pheno_file, data.table = FALSE)
  iids     <- pheno_dt[["IID"]]
  y_raw    <- pheno_dt[[pheno_name]]
  mask     <- is.finite(y_raw)
  n        <- sum(mask)
  iids     <- iids[mask]
  y_raw    <- y_raw[mask]

  message("  n = ", format(n, big.mark = ","), " individuals")

  # RINT
  y_rint <- rint_transform(y_raw)

  # Report kurtosis for Omni
  kurt <- excess_kurtosis(y_raw)
  message("  Excess kurtosis of raw phenotype: ", round(kurt, 3))
  if (method == "Omni")
    message("  Omni selects: ",
            if (kurt > kurt_thresh) "KW (heavy-tailed)" else "F (near-Gaussian)")

  # ── Load LOCO predictions ────────────────────────────────────────────────
  message("[polyvar] Loading LOCO predictions")
  loco_dt <- data.table::fread(loco_file, data.table = FALSE)
  loco_dt <- loco_dt[match(iids, loco_dt[["IID"]]), ]

  # Pre-compute quantile bin boundaries from chr1 baseline residual
  col1 <- "chr1_pred"
  if (!col1 %in% names(loco_dt))
    stop("LOCO file missing column: ", col1)
  loco_r1     <- y_rint - loco_dt[[col1]][mask]
  boundaries  <- compute_bin_boundaries(abs(loco_r1), K = K)

  # ── Open output ─────────────────────────────────────────────────────────────
  out_file <- paste0(out_prefix, ".tsv.gz")
  out_con  <- gzcon(file(out_file, "wb"))
  header   <- paste(c("CHR","SNP","POS","A1","A2","MAF",
                       "BETA","DELTA","P_VAR","P_MEAN","METHOD"), collapse = "\t")
  writeLines(header, out_con)

  total_snps <- 0L

  for (chr in chroms) {
    message("[polyvar] Chromosome ", chr)

    # LOCO residual for this chromosome
    loco_col <- paste0("chr", chr, "_pred")
    if (!loco_col %in% names(loco_dt)) { message("  skipping (no LOCO col)"); next }
    loco_r <- y_rint - loco_dt[[loco_col]][mask]

    # Read PLINK2 pgen (using pgenlibr)
    pvar <- pgenlibr::NewPvar(paste0(pgen_prefix, ".pvar"))
    pgen <- pgenlibr::NewPgen(paste0(pgen_prefix, ".pgen"),
                               pvar = pvar, sample_subset = which(mask))

    chr_snps <- pgenlibr::GetVariantCt(pgen)
    message("  ", format(chr_snps, big.mark = ","), " variants")

    starts <- seq(1, chr_snps, by = batch_size)

    for (s in starts) {
      e_idx <- min(s + batch_size - 1L, chr_snps)
      B     <- e_idx - s + 1L

      # Read dosage batch
      Gdos <- matrix(0, nrow = n, ncol = B)
      for (b in seq_len(B))
        Gdos[, b] <- pgenlibr::ReadHardcalls(pgen, s + b - 1L)

      # MAF filter
      maf_vec <- pmin(colMeans(Gdos) / 2, 1 - colMeans(Gdos) / 2)
      keep    <- maf_vec >= maf_min
      if (!any(keep)) next

      Gdos  <- Gdos[, keep, drop = FALSE]
      maf_v <- maf_vec[keep]
      B2    <- ncol(Gdos)

      # Standardise g* and g*^2 - 1
      p2     <- 2 * maf_v          # expected alt dosage
      denom  <- sqrt(2 * maf_v * (1 - maf_v))
      Gstar  <- sweep(Gdos, 2, p2, `-`)
      Gstar  <- sweep(Gstar, 2, denom, `/`)
      G2c    <- Gstar^2 - 1

      # Run batch
      res <- polyvar_batch(
        yr          = loco_r,
        y_raw       = y_raw,
        Gstar       = Gstar,
        G2c         = G2c,
        G_raw       = matrix(as.integer(round(Gdos)), nrow = n),
        boundaries  = boundaries,
        method      = method,
        min_group   = min_group,
        K           = K,
        kurt_thresh = kurt_thresh,
        n_threads   = n_threads
      )

      # Filter output and write
      idx_out <- which(res$p_var <= alpha_out)
      if (length(idx_out) > 0) {
        pvar_info <- pgenlibr::GetVariantInfo(pvar, s:(e_idx))[keep, ][idx_out, ]
        lines <- paste(
          pvar_info$chr, pvar_info$id, pvar_info$pos,
          pvar_info$alt, pvar_info$ref,
          round(maf_v[idx_out], 5),
          round(res$beta_hat[idx_out],  6),
          round(res$delta_hat[idx_out], 6),
          signif(res$p_var[idx_out],  5),
          signif(res$p_mean[idx_out], 5),
          ifelse(res$method_used[idx_out] == 1L, "KW", "F"),
          sep = "\t"
        )
        writeLines(lines, out_con)
      }
      total_snps <- total_snps + B2
    }
    pgenlibr::ClosePgen(pgen)
  }

  close(out_con)
  message("[polyvar] Done. Total SNPs tested: ", format(total_snps, big.mark = ","))
  message("[polyvar] Output: ", out_file)
  invisible(out_file)
}
