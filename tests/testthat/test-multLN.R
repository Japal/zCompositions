ref_lnorm_cens <- function(x, cen) {
  y <- log(x)
  nll <- function(p) {
    -sum(dnorm(y[!cen], p[1], exp(p[2]), log = TRUE)) -
      sum(pnorm(y[cen], p[1], exp(p[2]), log.p = TRUE))
  }
  p <- optim(c(mean(y), log(sd(y))), nll, method = "BFGS",
             control = list(reltol = 1e-15, maxit = 1000))$par
  c(p[1], exp(p[2]))
}

trunc_sd <- function(mu, sigma, cut) {
  z <- (cut - mu) / sigma
  r <- exp(dnorm(z, log = TRUE) - pnorm(z, log.p = TRUE))
  sigma * sqrt(1 - z * r - r^2)
}

sim_ln_cens <- function(n, scale, seed) {
  set.seed(seed)
  X <- cbind(exp(rnorm(n, 3, 0.5)), scale * exp(rnorm(n, 0, 1)), exp(rnorm(n, 3, 0.5)))
  dl <- 0.6 * scale
  cen <- X[, 2] < dl
  X[cen, 2] <- 0
  list(X = X, dl = dl, cen = cen)
}

test_that("multLN imputes the censored lognormal mean when the limit is far below the mean", {
  for (rob in c(FALSE, TRUE)) {
    n <- if (rob) 20 else 200
    set.seed(7)
    X <- cbind(exp(rnorm(n, 8, 0.5)), exp(rnorm(n, log(50), 0.05)), exp(rnorm(n, 8, 0.5)))
    dl2 <- 50 * exp(-0.6)
    X[1, 2] <- 0
    out <- as.matrix(multLN(X, label = 0, dl = c(0, dl2, 0), rob = rob))
    x <- X[, 2]; xcen <- x == 0; x[xcen] <- dl2
    if (rob) {
      cf <- summary(NADA::cenros(x, xcen))$coefficients
      mu <- cf[1]; s <- cf[2]
    } else {
      cf <- ref_lnorm_cens(x, xcen)
      mu <- cf[1]; s <- cf[2]
    }
    est <- exp(trunc_mean(mu, s, log(dl2)))
    expect_equal(unname(out[1, 2]), unname(est / (1 - est / sum(X[1, -2]))), tolerance = 1e-6)
  }
})

test_that("multLN uses the censored lognormal ML fit for limits below, at and above 1", {
  for (scale in c(1, 1 / 0.6, 10)) {
    d <- sim_ln_cens(60, scale, 21)
    out <- as.matrix(multLN(d$X, label = 0, dl = c(0, d$dl, 0)))
    x <- d$X[, 2]; x[d$cen] <- d$dl
    p <- ref_lnorm_cens(x, d$cen)
    est <- exp(trunc_mean(p[1], p[2], log(d$dl)))
    cobs <- rowSums(d$X[d$cen, -2])
    expect_equal(unname(out[d$cen, 2]), unname(est / (1 - est / cobs)), tolerance = 1e-6)
    expect_equal(unname(out[!d$cen, ]), d$X[!d$cen, ])
  }
})

test_that("multLN random draws follow the censored lognormal ML fit", {
  d <- sim_ln_cens(400, 1, 11)
  set.seed(2)
  out <- as.matrix(multLN(d$X, label = 0, dl = c(0, d$dl, 0), random = TRUE))
  cobs <- rowSums(d$X[d$cen, -2])
  draws <- out[d$cen, 2] * cobs / (cobs + out[d$cen, 2])
  x <- d$X[, 2]; x[d$cen] <- d$dl
  p <- ref_lnorm_cens(x, d$cen)
  expect_true(all(draws < d$dl))
  se <- trunc_sd(p[1], p[2], log(d$dl)) / sqrt(sum(d$cen))
  expect_lt(abs(mean(log(draws)) - trunc_mean(p[1], p[2], log(d$dl))), 3 * se)
})

test_that("multLN random = TRUE checks each censored part before fitting", {
  X <- cbind(a = c(0, 0, 0, 0, 0, 0, 0, 0, 0, 2.3),
             b = c(1.2, 1.5, 1.1, 1.9, 1.4, 1.7, 1.3, 1.6, 1.8, 1.25),
             c = c(2.2, 2.5, 2.1, 2.9, 2.4, 2.7, 2.3, 2.6, 2.8, 2.25))
  for (rob in c(FALSE, TRUE)) {
    expect_error(suppressWarnings(multLN(X, label = 0, dl = c(1, 0, 0), z.delete = FALSE,
                                         random = TRUE, rob = rob)),
                 "at least two observed values")
  }
  X2 <- cbind(a = c(0, 0, 3.1, 2.2, 4.5, 4.1, 5.3, 5.7, 6.2, 2.9, 3.3, 4.8), b = 10 * X[c(1:10, 1:2), 2])
  D <- matrix(0, 12, 2); D[1, 1] <- 4
  for (random in c(FALSE, TRUE)) {
    expect_error(multLN(X2, label = 0, dl = D, random = random),
                 "Detection limits for censored values must be strictly positive")
  }
})

test_that("multLN describes the valid range of dl", {
  X <- cbind(a = c(0, 1.2, 2.5, 3.1, 0, 2.2), b = c(5, 6, 7, 8, 9, 10))
  expect_error(multLN(X, label = 0, dl = c(-1, 0)), "non-negative and finite")
  expect_error(multLN(X, label = 0, dl = c(Inf, 0)), "non-negative and finite")
})

test_that("multLN gives the same result for character and numeric coding of the label", {
  Xn <- data.frame(a = c(0, 1.2, 2.5, 3.1, 0, 2.2, 4.4, 1.9, 2.7, 3.6),
                   b = c(5.123456789, 6.987654321, 7.111111111, 8.555555555, 9.1234567891,
                         10.987654321, 11.24681357, 12.13579246, 9.87654321, 8.7654321))
  Xc <- Xn
  Xc$a <- ifelse(Xn$a == 0, "<dl", as.character(Xn$a))
  for (random in c(FALSE, TRUE)) {
    set.seed(1); r1 <- multLN(Xc, label = "<dl", dl = c(1, 0), random = random)
    set.seed(1); r2 <- multLN(Xn, label = 0, dl = c(1, 0), random = random)
    expect_identical(r1, r2)
  }
  expect_identical(suppressWarnings(multLN(Xc, label = "<dl")), suppressWarnings(multLN(Xn, label = 0)))
  Xf <- Xc; Xf$a <- factor(Xf$a)
  expect_identical(multLN(Xf, label = "<dl", dl = c(1, 0)), multLN(Xn, label = 0, dl = c(1, 0)))
})

test_that("multLN keeps the row names, also after deleting rows", {
  set.seed(1)
  X <- matrix(exp(rnorm(60, 1, 0.5)), 20, 3, dimnames = list(paste0("s", 1:20), c("A", "B", "C")))
  X[1:4, 1] <- 0; X[7, 1:2] <- 0
  dl <- c(min(X[X[, 1] > 0, 1]) * 1.1, 1, 1)
  for (random in c(FALSE, TRUE)) {
    out <- suppressWarnings(multLN(X, label = 0, dl = dl, z.warning = 0.5, random = random))
    expect_identical(rownames(out), rownames(X)[-7])
    out <- suppressWarnings(multLN(as.data.frame(X), label = 0, dl = dl, z.warning = 0.5, random = random))
    expect_identical(rownames(out), rownames(X)[-7])
  }
})
