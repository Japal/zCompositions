ref_bm <- function(X, t, s) {
  out <- X / rowSums(X)
  for (i in seq_len(nrow(X))) {
    x <- X[i, ]
    z <- x == 0
    p <- x / sum(x)
    r <- t[i, ] * s[i] / (sum(x) + s[i])
    p[z] <- r[z]
    p[!z] <- p[!z] * (1 - sum(r[z]))
    out[i, ] <- p
  }
  out
}

counts_data <- function() {
  X <- matrix(c(12, 5, 0, 30, 8,
                7, 0, 9, 22, 4,
                0, 0, 0, 0, 40,
                10, 6, 3, 0, 9,
                9, 4, 7, 15, 0,
                0, 8, 6, 25, 5), byrow = TRUE, ncol = 5,
              dimnames = list(paste0("r", 1:6), paste0("c", 1:5)))
  set.seed(1)
  t <- matrix(runif(30), 6)
  list(X = X, t = t / rowSums(t), s = c(1, 2, 3, 4, 5, 6))
}

test_that("cmultRepl with method = \"user\" subsets t and s when rows or columns are deleted", {
  d <- counts_data()
  out <- suppressWarnings(cmultRepl(d$X, method = "user", t = d$t, s = d$s, adjust = FALSE,
                                    z.warning = 0.7, suppress.print = TRUE))
  keep <- -3
  expect_equal(as.matrix(out), ref_bm(d$X[keep, ], d$t[keep, ], d$s[keep]))
  Xc <- d$X[-3, ]
  Xc[, 2] <- c(0, 0, 6, 0, 0)
  outc <- suppressWarnings(cmultRepl(Xc, method = "user", t = d$t[-3, ], s = d$s[-3], adjust = FALSE,
                                     z.warning = 0.7, suppress.print = TRUE))
  tc <- d$t[-3, -2] / rowSums(d$t[-3, -2])
  expect_equal(as.matrix(outc), ref_bm(Xc[, -2], tc, d$s[-3]))
})

test_that("cmultRepl with method = \"user\" checks t and s", {
  d <- counts_data()
  X <- d$X[-3, ]
  expect_error(cmultRepl(X, method = "user", suppress.print = TRUE), "requires both t and s")
  expect_error(cmultRepl(X, method = "user", t = d$t, s = d$s[-3], suppress.print = TRUE), "same dimensions")
  expect_error(cmultRepl(X, method = "user", t = d$t[-3, ], s = d$s, suppress.print = TRUE), "length")
})

test_that("cmultRepl accepts character and negative labels", {
  X <- counts_data()$X[-3, ]
  ref <- cmultRepl(X, suppress.print = TRUE)
  chr <- as.data.frame(X)
  chr[chr == 0] <- "<dl"
  expect_equal(cmultRepl(chr, label = "<dl", suppress.print = TRUE), ref)
  neg <- X
  neg[neg == 0] <- -1
  expect_equal(cmultRepl(neg, label = -1, suppress.print = TRUE), ref)
  neg[1, 1] <- -2
  expect_error(cmultRepl(neg, label = -1, suppress.print = TRUE), "negative")
  expect_error(cmultRepl(as.matrix(chr), label = "<dl", suppress.print = TRUE), "character")
})
