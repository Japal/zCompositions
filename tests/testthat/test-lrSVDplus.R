test_that("lrSVDplus recovers zeros and missing values of an exact low-rank composition", {
  for (s in c(1, 2)) {
    Xt <- sim_lowrank(seed = s)
    n <- nrow(Xt); D <- ncol(Xt)
    dl <- apply(Xt, 2, quantile, 0.10)
    dl[1:4] <- 0
    zer <- Xt < matrix(dl, n, D, byrow = TRUE)
    na <- matrix(FALSE, n, D)
    na[, 2:4] <- matrix(runif(n * 3) < 0.1, n)
    cm <- matrix(apply(ifelse(na, NA, Xt), 2, max, na.rm = TRUE), n, D, byrow = TRUE)
    na[na & Xt >= cm] <- FALSE
    X <- Xt
    X[zer] <- 0
    X[na] <- NA
    out <- as.matrix(lrSVDplus(X, dl = unname(dl), ncp = 2, method = "EM", threshold = 1e-14))
    expect_lt(max(abs(log(out[zer] / Xt[zer]))), 1e-3)
    expect_lt(max(abs(log(out[na] / Xt[na]))), 1e-3)
    expect_equal(out[!zer & !na], Xt[!zer & !na])
  }
})

test_that("lrSVDplus keeps the row names and stops clearly when a zero has a zero detection limit", {
  s <- sim_char_censored()
  X <- s$Xnum
  X[c(2, 7), 3] <- NA
  out <- lrSVDplus(X, dl = s$dl, ncp = 1)
  expect_identical(rownames(out), rownames(X))
  dl <- s$dl
  dl[1] <- 0
  expect_error(lrSVDplus(X, dl = dl, ncp = 1), "zeros.*strictly positive")
})

test_that("lrSVDplus with the default settings reaches the solution on a slowly converging pattern", {
  p <- lowrank_zeros_missing(2)
  out <- as.matrix(lrSVDplus(p$X, dl = p$dl, ncp = 2, method = "EM"))
  expect_lt(max(abs(log(out[p$un] / p$Xt[p$un]))), 0.01)
  expect_warning(lrSVDplus(p$X, dl = p$dl, ncp = 2, max.iter = 5), "Stopped after 5 iterations")
})
