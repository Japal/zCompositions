ref_mult_closed <- function(x, dl, frac = 0.65, total = sum(x)) {
  z <- x == 0
  r <- frac * dl[z]
  y <- x
  y[z] <- r
  y[!z] <- x[!z] * (1 - sum(r) / total)
  y
}

mult_data <- function() {
  X <- matrix(c(120, 35, 0, 210, 18, 60,
                95, 0, 44, 180, 22, 51,
                110, 41, 39, 0, 0, 70,
                0, 0, 0, 0, 25, 0,
                88, 30, 47, 160, 0, 49,
                132, 38, 0, 230, 20, 0), byrow = TRUE, ncol = 6,
              dimnames = list(paste0("s", 1:6), paste0("p", 1:6)))
  list(X = X, dl = c(5, 4, 6, 8, 3, 7))
}

test_that("multRepl keeps the input row names, also after deleting rows", {
  d <- mult_data()
  out <- suppressWarnings(multRepl(d$X, label = 0, dl = d$dl))
  expect_equal(rownames(out), c("s1", "s2", "s3", "s5", "s6"))
  for (s in rownames(out)) {
    x <- d$X[s, ]
    ref <- ref_mult_closed(x, d$dl)
    obs <- x > 0
    expect_equal(unname(unlist(out[s, obs])), unname(x[obs]))
    expect_equal(unname(unlist(out[s, ])) / sum(unlist(out[s, ])), unname(ref / sum(ref)))
  }
  out1 <- multRepl(d$X["s3", , drop = FALSE], label = 0, dl = d$dl)
  expect_equal(rownames(out1), "s3")
  expect_equal(unname(unlist(out1[1, ])), unname(ref_mult_closed(d$X["s3", ], d$dl)))
  y <- c(a = 0.6, b = NA, c = 0.25, d = 0.03, e = 0.12, f = NA)
  dly <- c(0, 0.01, 0, 0, 0, 0.005)
  outy <- multRepl(y, label = NA, dl = dly)
  expect_equal(colnames(outy), names(y))
  expect_equal(unname(unlist(outy)), ref_mult_closed(replace(unname(y), is.na(y), 0), dly))
})

test_that("multRepl accepts character and negative labels and keeps full precision", {
  num <- data.frame(a = c(0, 2.5, 3.75, 1.25, 4, 0),
                    b = c(pi * 100, exp(1) * 30, sqrt(2) * 70, log(7) * 50, 1 / 3 * 200, sqrt(5) * 40),
                    c = c(10.123456789, 0, 12.987654321, 9.111111111, 11.222222222, 13.333333333))
  dl <- c(1, 0, 2)
  ref <- multRepl(num, label = 0, dl = dl)
  chr <- num
  chr$a <- c("<dl", "2.5", "3.75", "1.25", "4", "<dl")
  chr$c <- c("10.123456789", "<dl", "12.987654321", "9.111111111", "11.222222222", "13.333333333")
  expect_equal(multRepl(chr, label = "<dl", dl = dl), ref, tolerance = 1e-14)
  nd <- num
  nd$a <- c("nd", "2.5", "3.75", "1.25", "4", "nd")
  nd$c[2] <- "nd"
  expect_equal(multRepl(nd, label = "nd", dl = dl), ref, tolerance = 1e-14)
  fac <- nd
  fac$a <- factor(fac$a)
  expect_equal(multRepl(fac, label = "nd", dl = dl), ref, tolerance = 1e-14)
  neg <- num
  neg[neg == 0] <- -1
  expect_equal(multRepl(neg, label = -1, dl = dl), ref, tolerance = 1e-14)
  neg[3, 2] <- -2
  expect_error(multRepl(neg, label = -1, dl = dl), "negative")
  expect_equal(suppressWarnings(multRepl(nd, label = "nd")),
               suppressWarnings(multRepl(num, label = 0)), tolerance = 1e-14)
})

test_that("multRepl stops when closure is smaller than some row totals", {
  d <- mult_data()
  X <- d$X[-4, ]
  expect_error(multRepl(X, label = 0, dl = d$dl, closure = 300), "closure")
  out <- multRepl(X, label = 0, dl = d$dl, closure = 1000)
  for (i in seq_len(nrow(X))) {
    x <- X[i, ]
    ref <- ref_mult_closed(c(x, 1000 - sum(x)), c(d$dl, 0), total = 1000)
    expect_equal(unname(unlist(out[i, ])), unname(ref[1:6] / ref[1] * x[1]))
  }
})

test_that("multRepl suggests a remedy when the replacements exceed the row total", {
  X <- matrix(c(2, 0, 0, 3,
                5, 4, 0, 6,
                7, 0, 8, 9), byrow = TRUE, ncol = 4)
  expect_error(multRepl(X, label = 0, dl = c(0, 6, 6, 0)), "closure")
})
