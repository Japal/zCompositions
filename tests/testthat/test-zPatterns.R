test_that("zPatterns shows means with a single column or when there is no mean to show", {
  pdf(NULL)
  on.exit(dev.off())
  for (type in c("cgm", "am")) {
    id <- zPatterns(matrix(c(0, 1, 2, 0), ncol = 1), label = 0, show.means = TRUE,
                    type.means = type, suppress.print = TRUE)
    expect_identical(as.integer(as.character(id)), c(2L, 1L, 1L, 2L))
    id <- zPatterns(matrix(0, 2, 2), label = 0, show.means = TRUE, type.means = type,
                    suppress.print = TRUE)
    expect_identical(as.integer(as.character(id)), c(1L, 1L))
  }
})

test_that("zPatterns passes other graphical parameters on", {
  pdf(NULL)
  on.exit(dev.off())
  X <- rbind(c(0, 1, 1), c(1, 1, 1), c(1, 0, 1), c(0, 1, 1))
  seen <- list()
  local_mocked_bindings(par = function(...) {
    seen[[length(seen) + 1]] <<- list(...)
    graphics::par(...)
  })
  zPatterns(X, label = 0, col.axis = "grey40", suppress.print = TRUE)
  expect_true(any(vapply(seen, function(a) identical(a$col.axis, "grey40"), logical(1))))
})

test_that("zPatterns prints the column names unchanged", {
  X <- rbind(c(0, 1, 1), c(1, 1, 1), c(1, 0, 1), c(0, 1, 1))
  colnames(X) <- c("Al2O3 (%)", "Fe-tot", "1st")
  out <- capture.output(zPatterns(X, label = 0, plot = FALSE))
  header <- out[grep("Patt.ID", out)]
  expect_match(header, "Al2O3 (%)", fixed = TRUE)
  expect_match(header, "Fe-tot", fixed = TRUE)
  expect_match(header, "1st", fixed = TRUE)
})

test_that("zPatterns numbers the patterns by their sorted binary codes", {
  X <- rbind(c(0, 1, 1), c(1, 1, 1), c(1, 0, 1), c(0, 1, 1))
  id <- zPatterns(X, label = 0, plot = FALSE, suppress.print = TRUE)
  expect_identical(as.integer(as.character(id)), c(3L, 1L, 2L, 3L))
})

test_that("zPatterns gives the same result for character and numeric coding of the label", {
  pdf(NULL)
  on.exit(dev.off())
  Xn <- data.frame(a = c(0, 1.2, 2.5, 3.1, 0, 2.2), b = c(5.123456789, 0, 7.1, 8.5, 9.25, 10.75),
                   c = c(1, 2, 3, 4, 5, 6))
  Xc <- Xn
  Xc$a <- ifelse(Xn$a == 0, "<dl", as.character(Xn$a))
  Xc$b <- ifelse(Xn$b == 0, "<dl", as.character(Xn$b))
  for (type in c("cgm", "am")) {
    id1 <- zPatterns(Xc, label = "<dl", show.means = TRUE, type.means = type, suppress.print = TRUE)
    id2 <- zPatterns(Xn, label = 0, show.means = TRUE, type.means = type, suppress.print = TRUE)
    expect_identical(id1, id2)
  }
})
