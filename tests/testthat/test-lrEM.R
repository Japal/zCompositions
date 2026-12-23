test_that("lm.sweep in lrEM gives the conditional normal regression (one observed variable)", {
  lm.sweep <- get_inner(lrEM, "lm.sweep")
  M <- c(1, 2); C <- matrix(c(1, .5, .5, 2), 2)
  r <- lm.sweep(M, C, varobs = 1)
  expect_equal(as.numeric(r$betas), c(1.5, 0.5))
  expect_equal(as.numeric(r$resid), 1.75)
})

test_that("lm.sweep in lrEM matches the closed form with several observed and missing variables", {
  lm.sweep <- get_inner(lrEM, "lm.sweep")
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

test_that("lrEM(imp.missing = TRUE) agrees with a reference EM on alr-normal data", {
  X <- sim_alr_normal(n = 60, seed = 1)
  miss <- is.na(X)
  out <- as.matrix(lrEM(X, label = NA, imp.missing = TRUE, tolerance = 1e-6,
                        max.iter = 1000, suppress.print = TRUE))
  ref <- ref_em(log(X[, -1] / X[, 1]))
  ref_log <- (log(X[, 1]) + ref$Yhat)[miss[, -1]]
  expect_lt(max(abs(log(out[miss]) - ref_log)), 1e-3)
  expect_equal(out[!miss], X[!miss])
})

test_that("lrEM imputes a censored value just below its detection limit when the limit is far below the conditional mean", {
  d <- sim_far_censored()
  for (rob in c(FALSE, TRUE)) {
    set.seed(1)
    out <- as.matrix(lrEM(d$X, label = 0, dl = d$dl, rob = rob, suppress.print = TRUE))
    r <- log(out[1, 3] / d$dl[3])
    expect_lt(r, 0)
    expect_gt(r, -0.5)
  }
})

test_that("censored lrEM uses multiplicative replacement for a row with only the reference part observed", {
  X <- sim_single_part(unobs = 0)
  dl <- c(0, 0.05, 0.05, 0.05)
  out <- as.matrix(suppressWarnings(lrEM(X, label = 0, dl = dl, suppress.print = TRUE)))
  est <- 0.65 * dl[2:4]
  expect_equal(unname(out[1, 2:4]), est / (1 - sum(est) / X[1, 1]))
  expect_true(all(is.finite(out)))
})

test_that("lrEM(imp.missing = TRUE) stops with a clear message for a row with only one observed part", {
  X <- sim_single_part(unobs = NA)
  expect_error(lrEM(X, label = NA, imp.missing = TRUE, suppress.print = TRUE),
               "only one observed component")
})

test_that("lrEM(rob = TRUE) reports every censored pattern with only one observed part", {
  set.seed(5)
  Z <- MASS::mvrnorm(40, c(0, 0, 0, 0), 0.5 * diag(4) + 0.5)
  X <- cbind(1, exp(Z)); X <- 100 * X / rowSums(X)
  X[X < 4] <- 0
  X[2, 2:5] <- 0
  X[3, -2] <- 0
  X[X > 0 & X < 1.5] <- 2
  printed <- capture.output(out <- suppressWarnings(
    lrEM(X, label = 0, dl = rep(1.5, 5), rob = TRUE, max.iter = 2)))
  expect_equal(dim(out), dim(X))
  rows <- printed[grepl("^Row numbers:", printed)]
  expect_setequal(trimws(sub("Row numbers:", "", rows)), c("2", "3"))
})

test_that("lrEM(rob = TRUE, ini.cov = \"multRepl\") rescales imputed values with the observed data", {
  set.seed(6)
  S <- matrix(0.5, 3, 3); diag(S) <- 1
  Z <- MASS::mvrnorm(30, c(1, 0.5, 0), S)
  X <- cbind(1, exp(Z)); X <- 100 * X / rowSums(X)
  dl <- rep(1.2 * X[1, 3], 4)
  X[1, 3] <- 0
  X[1, ] <- 100 * X[1, ] / sum(X[1, ])
  set.seed(1)
  out <- as.matrix(lrEM(X, label = 0, dl = dl, ini.cov = "multRepl", rob = TRUE,
                        max.iter = 1, suppress.print = TRUE))
  ilr <- get_inner(lrEM, "ilr"); inv.ilr <- get_inner(lrEM, "inv.ilr")
  Xmr <- as.matrix(multRepl(X, label = 0, dl = dl, frac = 0.65))
  regbasis <- as.data.frame(t(apply(Xmr[, c(3, 1, 2, 4)], 1, ilr)))
  set.seed(1)
  fit <- MASS::rlm(V1 ~ ., data = regbasis, method = "MM", maxit = 150)
  b <- ilr(c(X[1, 3] + 1, X[1, c(1, 2, 4)]))[-1]
  pred <- sum(coef(fit) * c(1, b))
  phi <- ilr(c(dl[3], X[1, c(1, 2, 4)]))[1]
  pred <- trunc_mean(pred, fit$s, phi)
  sh <- inv.ilr(c(pred, b))
  x13 <- sh[1] * X[1, 1] / sh[2]
  expected <- 100 * x13 / (x13 + sum(X[1, -3]))
  expect_equal(unname(out[1, 3]), expected, tolerance = 1e-6)
})

test_that("lrEM(rob = TRUE, ini.cov = \"complete.obs\") stops with a clear message when there are no complete rows", {
  X <- sim_single_part(unobs = 0)[-1, ]
  X[X[, 2] > 0 & X[, 3] > 0 & X[, 4] > 0, 2] <- 0
  dl <- c(0, 0.05, 0.05, 0.05)
  expect_error(lrEM(X, label = 0, dl = dl, rob = TRUE, suppress.print = TRUE),
               "too few complete rows")
})

test_that("lrEM accepts a character label and keeps the observed values and row names", {
  s <- sim_char_censored()
  ref <- lrEM(s$Xnum, label = 0, dl = s$dl, ini.cov = "multRepl", suppress.print = TRUE)
  out <- lrEM(s$Xchr, label = "<dl", dl = s$dl, ini.cov = "multRepl", suppress.print = TRUE)
  expect_identical(rownames(ref), rownames(s$Xnum))
  expect_equal(out, ref, tolerance = 1e-12)
  expect_identical(unname(out$d), unname(s$Xnum[, "d"]))
})

test_that("lrEM accepts a negative numeric label", {
  s <- sim_char_censored()
  X <- s$Xnum
  X[X == 0] <- -1
  ref <- lrEM(s$Xnum, label = 0, dl = s$dl, ini.cov = "multRepl", suppress.print = TRUE)
  expect_equal(lrEM(X, label = -1, dl = s$dl, ini.cov = "multRepl", suppress.print = TRUE), ref, tolerance = 1e-12)
})
