test_that("splineKM accepts a function for n.knots, as smooth.spline does", {
  data("Water", "mdl", package = "zCompositions", envir = environment())
  pdf(NULL)
  on.exit(dev.off())
  expect_no_error(splineKM(Water[, 1], label = 0, mdl[, 1], n.knots = function(n) 5))
  expect_error(splineKM(Water[, 1], label = 0, mdl[, 1], n.knots = "a"), "positive integer or a function")
})

test_that("splineKM explains when the KM curve has too few points for the spline", {
  pdf(NULL)
  on.exit(dev.off())
  x <- c(0, 0, 2, 2, 2, 3, 3, 3, 3, 3)
  expect_error(splineKM(x, label = 0, dl = rep(2.5, 10)), "too few distinct points.*at least four")
})

test_that("splineKM accepts a character label and a negative numeric label", {
  data("Water", "mdl", package = "zCompositions", envir = environment())
  pdf(NULL)
  on.exit(dev.off())
  x <- Water[, 1]
  xc <- ifelse(x == 0, "<dl", as.character(x))
  xn <- ifelse(x == 0, -1, x)
  ref <- splineKM(x, label = 0, mdl[, 1])
  expect_equal(splineKM(xc, label = "<dl", mdl[, 1]), ref, tolerance = 1e-12)
  expect_identical(splineKM(xn, label = -1, mdl[, 1]), ref)
})
