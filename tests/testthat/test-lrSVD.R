test_that("lrSVD recovers the missing values of an exact low-rank composition for any beta", {
  Xt <- sim_lowrank(seed = 42)
  miss <- lowrank_missing(Xt, seed = 42)
  X <- Xt
  X[miss] <- NA
  for (b in c(0.2, 0.5)) {
    out <- as.matrix(lrSVD(X, label = NA, imp.missing = TRUE, ncp = 2, method = "EM", beta = b, threshold = 1e-14))
    expect_lt(max(abs(log(out[miss] / Xt[miss]))), 1e-4)
    expect_equal(out[!miss], Xt[!miss])
  }
})

test_that("lrSVD recovers censored values of an exact low-rank composition when the smallest values are censored", {
  for (s in c(1, 2)) {
    Xt <- sim_lowrank(seed = s)
    cs <- lowrank_censored(Xt)
    X <- Xt
    X[cs$cen] <- 0
    out <- as.matrix(lrSVD(X, label = 0, dl = cs$dl, ncp = 2, method = "EM", threshold = 1e-14, max.iter = 3000))
    expect_lt(max(abs(log(out[cs$cen] / Xt[cs$cen]))), 1e-3)
    expect_equal(out[!cs$cen], Xt[!cs$cen])
  }
})

test_that("lrSVD keeps imputed censored values at or below their detection limits", {
  Xt <- sim_lowrank(seed = 3)
  cs <- lowrank_censored(Xt, q = 0.3)
  X <- Xt
  X[cs$cen] <- 0
  out <- as.matrix(lrSVD(X, label = 0, dl = cs$dl, ncp = 1))
  dlm <- matrix(cs$dl, nrow(X), ncol(X), byrow = TRUE)
  expect_true(all(out[cs$cen] <= dlm[cs$cen] * (1 + 1e-12)))
})

test_that("lrSVD starts from the multiplicative simple replacement", {
  Xt <- sim_lowrank(seed = 4)
  cs <- lowrank_censored(Xt)
  X <- Xt
  X[cs$cen] <- NA
  impute <- get_inner(lrSVD, "impute")
  environment(impute)$imp.missing <- FALSE
  D <- ncol(X)
  Smat <- diag(rep(1, D)); Smat[upper.tri(Smat)] <- -1; Smat <- Smat[-D, ]
  bal <- Smat
  for (f in 1:nrow(Smat)) {
    den <- sum(bal[f, ] == -1); num <- sum(bal[f, ] == 1)
    bal[f, bal[f, ] == 1] <- sqrt(den / ((den + num) * num)); bal[f, bal[f, ] == -1] <- -sqrt(num / ((den + num) * den))
  }
  dlm <- matrix(cs$dl, nrow(X), D, byrow = TRUE)
  dlm[!cs$cen] <- Inf
  res <- impute(X = X, dl = dlm, bal = bal, frac = 0.65, ncp = 0, row.w = rep(1, nrow(X)) / nrow(X))
  out <- res$completeObs * rowSums(Xt * !cs$cen) / rowSums(res$completeObs * !cs$cen)
  Xz <- Xt
  Xz[cs$cen] <- 0
  ref <- as.matrix(multRepl(Xz, label = 0, dl = cs$dl, frac = 0.65))
  dlc <- matrix(cs$dl, nrow(X), D, byrow = TRUE)
  expect_equal(unname(out[cs$cen]), unname(pmin(ref, dlc)[cs$cen]))
})

test_that("lrSVD with the default threshold is close to its fully converged result", {
  data(LPdata, package = "zCompositions", envir = environment())
  dl <- c(2, 1, 0, 0, 2, 0, 6, 1, 0.6, 1, 1, 0, 0, 632, 10)
  LP2 <- subset(LPdata, select = -c(Cu, Ni, La))
  dl2 <- dl[-c(5, 7, 10)]
  a <- as.matrix(lrSVD(LP2, label = 0, dl = dl2))
  b <- as.matrix(lrSVD(LP2, label = 0, dl = dl2, threshold = 1e-14, max.iter = 5000))
  un <- as.matrix(LP2) == 0
  expect_lt(max(abs(log(a[un] / b[un]))), 0.01)
})

test_that("lrSVD stops with a clear message when a censored value has a zero detection limit", {
  Xt <- sim_lowrank(seed = 5)
  cs <- lowrank_censored(Xt)
  X <- Xt
  X[cs$cen] <- 0
  dl <- cs$dl
  dl[which(colSums(cs$cen) > 0)[1]] <- 0
  expect_error(lrSVD(X, label = 0, dl = dl), "censored.*strictly positive")
})

test_that("lrSVD accepts a character label, keeps the observed values and the row names", {
  s <- sim_char_censored()
  ref <- lrSVD(s$Xnum, label = 0, dl = s$dl, ncp = 1)
  out <- lrSVD(s$Xchr, label = "<dl", dl = s$dl, ncp = 1)
  expect_identical(rownames(ref), rownames(s$Xnum))
  expect_equal(out, ref, tolerance = 1e-12)
  expect_identical(unname(out$d), unname(s$Xnum[, "d"]))
  X <- s$Xnum
  X[X == 0] <- -1
  expect_equal(lrSVD(X, label = -1, dl = s$dl, ncp = 1), ref, tolerance = 1e-12)
})

test_that("lrSVD keeps the original row names when z.delete removes a row", {
  s <- sim_char_censored()
  X <- s$Xnum
  X[3, 1:3] <- 0
  out <- suppressWarnings(lrSVD(X, label = 0, dl = c(s$dl[1:2], 1, 0), ncp = 1, z.warning = 0.6))
  expect_identical(rownames(out), rownames(X)[-3])
})

test_that("lrSVD with the default settings reaches the solution on slowly converging censoring patterns", {
  for (s in c(1, 4)) {
    Xt <- sim_lowrank(seed = s)
    cs <- lowrank_censored(Xt)
    X <- Xt
    X[cs$cen] <- 0
    out <- as.matrix(lrSVD(X, label = 0, dl = cs$dl, ncp = 2, method = "EM"))
    expect_lt(max(abs(log(out[cs$cen] / Xt[cs$cen]))), 0.01)
  }
})

test_that("lrSVD warns when max.iter is reached before convergence", {
  Xt <- sim_lowrank(seed = 4)
  cs <- lowrank_censored(Xt)
  X <- Xt
  X[cs$cen] <- 0
  expect_warning(lrSVD(X, label = 0, dl = cs$dl, ncp = 2, max.iter = 5), "Stopped after 5 iterations")
})
