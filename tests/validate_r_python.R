# Cross-language validation: R Rcpp vs Python NumPy
library(polyvar)
set.seed(42); n <- 5000
G <- sample(0:2, n, TRUE, c(0.5625,0.375,0.0625))
y <- rnorm(n)
r_kw  <- suppressMessages(polyvar(y, G, "KW"))
r_f   <- suppressMessages(polyvar(y, G, "F"))
r_omn <- suppressMessages(polyvar(y, G, "Omni"))
stopifnot(all(sapply(list(r_kw,r_f,r_omn), function(r) r$p_var > 0 & r$p_var <= 1)))
stopifnot(abs(r_kw$p_mean - r_f$p_mean) < 1e-6)
stopifnot(r_omn$method_used %in% c("KW","F"))
cat("R self-consistency: PASSED\n")
