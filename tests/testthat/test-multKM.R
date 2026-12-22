ref_kmss_draws <- function(x, cen, U) {
  km <- NADA::cenfit(x, cen)
  sp <- smooth.spline(rev(km@survfit$time), rev(km@survfit$surv))
  Fx <- sp$x
  Fy <- cummax(sp$y)
  Finv <- function(u) {
    k <- max(which(Fy <= u))
    Fx[k] + (u - Fy[k]) * (Fx[k + 1] - Fx[k]) / (Fy[k + 1] - Fy[k])
  }
  d <- which(cen & x > min(x[!cen]))
  lo <- max(0, Fy[1])
  vapply(seq_along(d), function(i) Finv(lo + U[i] * (approx(Fx, Fy, x[d[i]])$y - lo)), numeric(1))
}

sim_km_low <- function() {
  set.seed(5)
  x <- round(exp(rnorm(40, 0.5, 0.6)), 3)
  dl <- rep(0, 40)
  dl[1:12] <- 0.4; dl[13:20] <- 1.2
  x[1:20] <- 0
  list(X = cbind(x, 20 - x), dl = cbind(dl, 0))
}

test_that("multKM does not impute above the detection limit", {
  data("Water", "mdl", package = "zCompositions", envir = environment())
  X <- cbind(Water[, 2], 100 - Water[, 2])
  dl <- cbind(mdl[, 2], 0)
  cen <- X[, 1] == 0
  set.seed(1)
  imp <- replicate(25, as.matrix(multKM(X, label = 0, dl = dl, n.draws = 1))[cen, 1])
  expect_true(all(imp <= dl[cen, 1] * (1 + 1e-12)))
})

test_that("multKM with n.draws = 1 imputes a single draw from the smoothed KM ECDF below dl", {
  d <- sim_km_low()
  cen <- d$X[, 1] == 0
  x <- d$X[, 1]; x[cen] <- d$dl[cen, 1]
  drawn <- which(cen & x > min(x[!cen]))
  set.seed(3)
  out <- as.matrix(multKM(d$X, label = 0, dl = d$dl, n.draws = 1))
  set.seed(3)
  U <- runif(length(drawn))
  expect_equal(unname(out[drawn, 1]), ref_kmss_draws(x, cen, U), tolerance = 1e-10)
  expect_equal(unname(out[cen & x <= min(x[!cen]), 1]), x[cen & x <= min(x[!cen])])
})

test_that("multKM handles parts with few distinct values", {
  X <- cbind(a = c(0, 0, 2, 2, 2, 3, 3, 3, 3, 3), b = c(10, 12, 11, 13, 14, 9, 8, 15, 16, 10),
             c = c(5, 6, 7, 5, 6, 7, 5, 6, 7, 5))
  out <- as.matrix(multKM(X, label = 0, dl = c(1.5, 0, 0)))
  cobs <- rowSums(X[1:2, -1])
  expect_equal(unname(out[1:2, 1]), 1.5 / (1 - 1.5 / cobs))
  expect_error(multKM(X, label = 0, dl = c(2.5, 0, 0)), "column a.*multLN or multRepl")
})

test_that("multKM rejects censored values with a zero detection limit", {
  set.seed(2)
  X <- cbind(a = c(0, 0, 3.1, 2.2, 4.5, 4.1, 5.3, 5.7, 6.2, 2.9, 3.3, 4.8), b = runif(12, 50, 100))
  D <- matrix(0, 12, 2); D[1, 1] <- 4
  expect_error(multKM(X, label = 0, dl = D), "Detection limits for censored values must be strictly positive")
})

test_that("multKM describes the valid range of dl", {
  X <- cbind(a = c(0, 1.2, 2.5, 3.1, 0, 2.2), b = c(5, 6, 7, 8, 9, 10))
  expect_error(multKM(X, label = 0, dl = c(-1, 0)), "non-negative and finite")
})

test_that("multKM gives the same result for character and numeric coding of the label", {
  d <- sim_km_low()
  Xn <- data.frame(a = d$X[, 1], b = d$X[, 2] + 1 / 7)
  Xc <- Xn
  Xc$a <- ifelse(Xn$a == 0, "<dl", as.character(Xn$a))
  set.seed(1); r1 <- multKM(Xc, label = "<dl", dl = d$dl, n.draws = 10)
  set.seed(1); r2 <- multKM(Xn, label = 0, dl = d$dl, n.draws = 10)
  expect_identical(r1, r2)
  set.seed(1); r1 <- suppressWarnings(multKM(Xc, label = "<dl", n.draws = 10))
  set.seed(1); r2 <- suppressWarnings(multKM(Xn, label = 0, n.draws = 10))
  expect_identical(r1, r2)
})

test_that("multKM keeps the row names, also after deleting rows", {
  d <- sim_km_low()
  X <- cbind(d$X, 5)
  dimnames(X) <- list(paste0("s", 1:40), c("A", "B", "C"))
  X[21, 2:3] <- 0
  dl <- cbind(d$dl, 1)
  set.seed(1)
  out <- suppressWarnings(multKM(X, label = 0, dl = dl, n.draws = 10, z.warning = 0.5))
  expect_identical(rownames(out), rownames(X)[-21])
  set.seed(1)
  out <- suppressWarnings(multKM(as.data.frame(X), label = 0, dl = dl, n.draws = 10, z.warning = 0.5))
  expect_identical(rownames(out), rownames(X)[-21])
})
