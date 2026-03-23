test_that("rint_transform returns unit-variance output", {
  set.seed(1)
  y <- rnorm(1000)
  yr <- rint_transform(y)
  expect_true(all(is.finite(yr)))
  expect_equal(length(yr), 1000)
  expect_true(abs(var(yr) - 1) < 0.05)
})

test_that("rint_transform handles NAs", {
  y <- c(1, 2, NA, 4, 5)
  yr <- rint_transform(y)
  expect_true(is.na(yr[3]))
  expect_true(all(is.finite(yr[-3])))
})

test_that("compute_bin_boundaries returns K-1 sorted boundaries", {
  set.seed(42)
  ae <- abs(rnorm(10000))
  bnd <- compute_bin_boundaries(ae, K = 50)
  expect_equal(length(bnd), 49)
  expect_true(all(diff(bnd) > 0))  # strictly increasing
  expect_true(all(bnd > 0))
})

test_that("pv6_batch: null FPR is controlled", {
  set.seed(42)
  n <- 2000; B <- 100; maf <- 0.25
  p <- maf; q <- 1 - p
  G_raw <- matrix(sample(0:2, n*B, replace=TRUE,
                          prob=c(q^2, 2*p*q, p^2)), nrow=n, ncol=B)
  gsv <- c(-sqrt(p/q)*sqrt(2), (1-2*p)/sqrt(2*p*q), sqrt(q/p)*sqrt(2))
  Gstar <- matrix(gsv[G_raw+1], nrow=n, ncol=B) # standardised
  G2c   <- Gstar^2 - 1
  r     <- rnorm(n)

  # Pre-compute boundaries
  bnd <- compute_bin_boundaries(abs(r), K=50)

  res <- pv6_batch(r=r, Gstar=Gstar, G2c=G2c,
                   G_raw=storage.mode(G_raw, "integer"),
                   boundaries=bnd, n_threads=1L)

  fpr <- mean(res$p_var < 0.05)
  expect_true(fpr < 0.10,
    label = paste("FPR =", round(fpr,3), "should be < 0.10"))
})

test_that("pv6_batch detects GxE signal", {
  set.seed(123)
  n <- 3000; B <- 50; maf <- 0.25; gamma <- 0.30
  p <- maf; q <- 1 - p
  G_raw <- matrix(sample(0:2, n*B, replace=TRUE,
                          prob=c(q^2, 2*p*q, p^2)), nrow=n, ncol=B)
  gsv <- c(-sqrt(p/q)*sqrt(2), (1-2*p)/sqrt(2*p*q), sqrt(q/p)*sqrt(2))
  Gstar <- matrix(gsv[G_raw+1], nrow=n, ncol=B)
  G2c   <- Gstar^2 - 1

  # GxE signal in all B SNPs
  E <- rnorm(n)
  gs_col1 <- Gstar[,1]
  r <- gamma * gs_col1 * E + rnorm(n)
  r <- (rank(r) - 0.375) / (n + 0.25)
  r <- qnorm(r)

  bnd <- compute_bin_boundaries(abs(r), K=50)
  res <- pv6_batch(r=r, Gstar=Gstar[,1,drop=FALSE],
                   G2c=G2c[,1,drop=FALSE],
                   G_raw=matrix(as.integer(G_raw[,1]), nrow=n, ncol=1),
                   boundaries=bnd, n_threads=1L)

  expect_true(res$p_var[1] < 0.05,
    label = paste("Should detect GxE: p_var =", round(res$p_var[1], 4)))
})

test_that("compute_mvds returns values in [0,1]", {
  p_var  <- c(1e-8, 1e-3, 0.5, 1e-8)
  p_mean <- c(0.5, 1e-3, 1e-8, 1e-8)
  mvds   <- compute_mvds(p_var, p_mean)
  expect_true(all(mvds >= 0 & mvds <= 1, na.rm=TRUE))
  # Pure vQTL: p_var small, p_mean large -> MVDS close to 1
  expect_true(mvds[1] > 0.8)
  # Pure mQTL: p_mean small, p_var large -> MVDS close to 0
  expect_true(mvds[3] < 0.2)
  # Dual: MVDS around 0.5
  expect_true(mvds[4] > 0.3 && mvds[4] < 0.7)
})
