test_that("lrEMplus keeps the row names of the input", {
  s <- sim_char_censored()
  X <- s$Xnum
  X[c(2, 7), 3] <- NA
  out <- lrEMplus(X, dl = s$dl, ini.cov = "multRepl", suppress.print = TRUE)
  expect_identical(rownames(out), rownames(X))
})

test_that("lrEMplus imputes the zeros with lrEM when z.delete removes every missing value", {
  s <- sim_char_censored()
  X <- s$Xnum
  X[2, 1] <- 0
  X[2, 3:4] <- NA
  out <- suppressWarnings(lrEMplus(X, dl = s$dl, ini.cov = "multRepl", suppress.print = TRUE, z.warning = 0.5))
  ref <- lrEM(X[-2, ], label = 0, dl = s$dl, ini.cov = "multRepl", suppress.print = TRUE, z.warning = 0.5)
  expect_equal(out, ref, tolerance = 1e-10)
})

test_that("lrEMplus imputes the missing values with lrEM when z.delete removes every zero", {
  s <- sim_char_censored()
  X <- s$Xnum
  X[s$cen] <- X[s$cen] + s$dl[col(X)[s$cen]]
  X[c(5, 9, 14), 3] <- NA
  X[2, 1:2] <- 0
  X[2, 3] <- NA
  out <- suppressWarnings(lrEMplus(X, dl = s$dl, ini.cov = "multRepl", suppress.print = TRUE, z.warning = 0.5))
  ref <- lrEM(X[-2, ], label = NA, imp.missing = TRUE, ini.cov = "multRepl", suppress.print = TRUE, z.warning = 0.5)
  expect_equal(out, ref, tolerance = 1e-10)
})

test_that("lrEMplus passes frac to the multiplicative replacement of a row with only one observed part", {
  X <- sim_single_part(unobs = 0)
  X[10:12, 2] <- NA
  dl <- c(0, 0.05, 0.05, 0.05)
  out <- as.matrix(suppressWarnings(lrEMplus(X, dl = dl, frac = 0.3, suppress.print = TRUE)))
  est <- 0.3 * dl[2:4]
  expect_equal(unname(out[1, 2:4]), est / (1 - sum(est) / X[1, 1]))
})
