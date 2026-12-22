test_that("lm.sweep in lrDA gives the conditional normal regression (one observed variable)", {
  lm.sweep <- get_inner(lrDA, "lm.sweep")
  M <- c(1, 2); C <- matrix(c(1, .5, .5, 2), 2)
  r <- lm.sweep(M, C, varobs = 1)
  expect_equal(as.numeric(r$betas), c(1.5, 0.5))
  expect_equal(as.numeric(r$resid), 1.75)
})

test_that("lm.sweep in lrDA matches the closed form with several observed and missing variables", {
  lm.sweep <- get_inner(lrDA, "lm.sweep")
  M <- c(0.5, -1, 2, 1)
  C <- matrix(c(2.0, 0.6, 0.3, 0.4,
                0.6, 1.5, 0.5, 0.2,
                0.3, 0.5, 1.0, 0.1,
                0.4, 0.2, 0.1, 0.8), 4)
  for (varobs in list(1, c(1, 3), c(2, 4), c(1, 2, 4))) {
    r <- lm.sweep(M, C, varobs = varobs)
    ref <- cond_normal(M, C, varobs)
    expect_equal(unname(as.matrix(r$betas)), unname(ref$betas))
    expect_equal(unname(as.matrix(r$resid)), unname(ref$resid))
  }
})

test_that("lrDA(imp.missing = TRUE) multiple-imputation means are close to the reference EM", {
  X <- sim_alr_normal(n = 60, seed = 1)
  miss <- is.na(X)
  ref <- ref_em(log(X[, -1] / X[, 1]))
  set.seed(1)
  out <- as.matrix(lrDA(X, label = NA, imp.missing = TRUE, ini.cov = "complete.obs",
                        n.iters = 20, m = 40))
  d <- log(out[, -1] / out[, 1])[miss[, -1]] - ref$Yhat[miss[, -1]]
  expect_lt(abs(mean(d)), 0.1)
  expect_lt(mean(abs(d)), 0.3)
  expect_equal(out[!miss], X[!miss])
})

test_that("censored lrDA uses multiplicative replacement for a row with only the reference part observed", {
  X <- sim_single_part(unobs = 0)
  dl <- c(0, 0.05, 0.05, 0.05)
  set.seed(1)
  out <- as.matrix(suppressWarnings(lrDA(X, label = 0, dl = dl, n.iters = 20)))
  est <- 0.65 * dl[2:4]
  expect_equal(unname(out[1, 2:4]), est / (1 - sum(est) / X[1, 1]))
  expect_true(all(is.finite(out)))
})

test_that("lrDA(imp.missing = TRUE) stops with a clear message for a row with only one observed part", {
  X <- sim_single_part(unobs = NA)
  for (ini in c("lrEM", "complete.obs")) {
    set.seed(1)
    expect_error(suppressWarnings(lrDA(X, label = NA, imp.missing = TRUE, ini.cov = ini, n.iters = 5)),
                 "only one observed component")
  }
})

test_that("lrDA(imp.missing = TRUE) keeps the correlation between parts that are missing together", {
  set.seed(11)
  S <- diag(3); S[2, 3] <- S[3, 2] <- 0.9; S[1, 2:3] <- S[2:3, 1] <- 0.1
  Z <- MASS::mvrnorm(150, c(0, 0, 0), S)
  X <- cbind(1, exp(Z)); X <- X / rowSums(X)
  X[1:60, 3:4] <- NA
  ref <- ref_em(log(X[, -1] / X[, 1]))
  ref_cor <- cov2cor(ref$C)[2, 3]
  set.seed(1)
  out <- as.matrix(lrDA(X, label = NA, imp.missing = TRUE, ini.cov = "complete.obs", n.iters = 100))
  Y <- log(out[, -1] / out[, 1])
  expect_lt(abs(cor(Y[, 2], Y[, 3]) - ref_cor), 0.1)
})

test_that("censored lrDA keeps the correlation between parts that are censored together", {
  d <- sim_cens_pair(300, 1)
  big <- sim_cens_pair(20000, 99)
  ref_cor <- cor(big$Z[big$both, 2], big$Z[big$both, 3])
  set.seed(1)
  out <- lrDA(d$X, label = 0, dl = d$dl, ini.cov = "complete.obs", n.iters = 50, m = 5, store.mi = TRUE)
  r <- sapply(out, function(o) {
    Y <- log(as.matrix(o)[, -1] / as.matrix(o)[, 1])
    cor(Y[d$both, 2], Y[d$both, 3])
  })
  expect_lt(abs(mean(r) - ref_cor), 0.2)
})

test_that("lrDA P-step draws the covariance from the inverse Wishart with scale (n - 1) * cov(Y)", {
  set.seed(2)
  S <- matrix(0.5, 2, 2); diag(S) <- 1
  Z <- MASS::mvrnorm(12, c(1, 0.5), S)
  X <- cbind(1, exp(Z)); X <- X / rowSums(X)
  X[1:2, 3] <- NA
  rec <- new.env(); rec$last <- NULL; rec$s <- numeric()
  local_mocked_bindings(
    cov = function(x, ...) { r <- stats::cov(x, ...); rec$last <- r; r },
    mvrnorm = function(n = 1, mu, Sigma, ...) {
      if (n == 1 && length(mu) == ncol(X) - 1 && !is.null(rec$last))
        rec$s <- c(rec$s, sum(diag(solve(Sigma * nrow(X)) %*% rec$last)) / length(mu))
      MASS::mvrnorm(n, mu, Sigma, ...)
    })
  set.seed(1)
  lrDA(X, label = NA, imp.missing = TRUE, ini.cov = "complete.obs", n.iters = 3000)
  expect_equal(length(rec$s), 3000)
  expect_lt(abs(mean(rec$s) - 1), 0.03)
})

test_that("lrDA accepts a character label and keeps the observed values and row names", {
  s <- sim_char_censored()
  set.seed(5)
  ref <- suppressMessages(lrDA(s$Xnum, label = 0, dl = s$dl, ini.cov = "multRepl", n.iters = 20))
  set.seed(5)
  out <- suppressMessages(lrDA(s$Xchr, label = "<dl", dl = s$dl, ini.cov = "multRepl", n.iters = 20))
  expect_identical(rownames(ref), rownames(s$Xnum))
  expect_equal(out, ref, tolerance = 1e-12)
  expect_identical(unname(out$d), unname(s$Xnum[, "d"]))
})
