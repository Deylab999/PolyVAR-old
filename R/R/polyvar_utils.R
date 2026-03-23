# polyvar_utils.R — exported utilities

#' Rank-based inverse normal transform
#'
#' Blom approximation: \eqn{\Phi^{-1}\!\left(\frac{r_i - 3/8}{n + 1/4}\right)}.
#' Calls the compiled Rcpp kernel for speed.
#'
#' @param y Numeric vector.
#' @return Numeric vector of RINT-transformed values.
#' @export
rint <- function(y) rint_transform(y)

#' Excess kurtosis
#'
#' Returns \eqn{\hat{\kappa}_4 = \frac{1}{n}\sum z_i^4 - 3} where
#' \eqn{z_i = (y_i - \bar{y})/s}.  Used by PolyVAR-Omni to select the
#' variance test.
#'
#' @param y Numeric vector.
#' @return Scalar excess kurtosis.
#' @export
kurtosis_excess <- function(y) excess_kurtosis(y)

#' Single-SNP PolyVAR test
#'
#' Convenience wrapper around the Rcpp kernel for interactive use and
#' post-hoc analysis.
#'
#' @section Post-vQTL analysis:
#' When performing downstream analyses (conditional tests, colocalisation,
#' fine-mapping) \strong{do not} use \code{method = "Omni"}.  The Omni
#' selector is data-adaptive and the resulting p-values do not have a
#' guaranteed uniform null distribution when the test is applied to an
#' individual SNP chosen after discovery.  Use \code{"KW"} or \code{"F"}
#' directly.
#'
#' @param y_raw Numeric n-vector of raw LOCO residuals (pre-RINT).
#' @param G Integer n-vector of genotype counts \{0, 1, 2\}.
#' @param method \code{"KW"}, \code{"F"}, or \code{"Omni"}
#'   (Omni not recommended for post-vQTL use).
#' @param min_group Adaptive collapse threshold (default 100).
#' @param K Quantile bins for KW (default 50).
#' @param kurt_thresh Kurtosis threshold for Omni (default 3.0).
#' @return Named list: \code{p_var}, \code{p_mean}, \code{beta_hat},
#'   \code{delta_hat}, \code{method_used}, \code{kurt}, \code{collapsed},
#'   \code{df}.
#' @export
polyvar <- function(y_raw, G, method = "Omni",
                    min_group = 100L, K = 50L, kurt_thresh = 3.0) {
  method <- match.arg(method, c("Omni", "KW", "F"))
  if (method == "Omni")
    message("Note: PolyVAR-Omni uses a data-adaptive selector. ",
            "For post-vQTL analysis use method='KW' or method='F'.")
  polyvar_single(
    y_raw       = as.numeric(y_raw),
    G           = as.integer(G),
    method      = method,
    min_group   = as.integer(min_group),
    K           = as.integer(K),
    kurt_thresh = as.numeric(kurt_thresh)
  )
}

#' PolyVAR method selection summary
#'
#' Reports which internal test PolyVAR-Omni would select for a given phenotype
#' residual vector, along with diagnostic statistics.
#'
#' @param y_raw Numeric vector of raw LOCO residuals.
#' @param kurt_thresh Kurtosis threshold (default 3.0).
#' @return Named list with \code{kurt}, \code{selected_test},
#'   \code{recommendation}.
#' @export
polyvar_diagnose <- function(y_raw, kurt_thresh = 3.0) {
  kurt <- excess_kurtosis(as.numeric(y_raw))
  sel  <- if (kurt > kurt_thresh) "KW" else "F"
  rec  <- if (kurt > kurt_thresh)
    "Heavy-tailed phenotype: PolyVAR-KW selected (rank-based, robust to outliers)"
  else
    "Near-Gaussian phenotype: PolyVAR-F selected (parametric, maximum power)"
  list(kurt = kurt, selected_test = sel, recommendation = rec)
}
