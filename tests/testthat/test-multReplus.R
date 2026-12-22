ref_closed_step <- function(v, cens, r) {
  total <- sum(v)
  v[cens] <- r
  v[!cens] <- v[!cens] * (1 - sum(r) / total)
  v / (1 - sum(r) / total)
}

ref_plus <- function(X, dl, frac = 0.65, closure = NULL) {
  gms <- apply(X, 2, function(x) exp(mean(log(x[!is.na(x) & x > 0]))))
  if (is.null(dim(dl))) dl <- matrix(dl, nrow(X), ncol(X), byrow = TRUE)
  out <- X
  for (i in seq_len(nrow(X))) {
    x <- X[i, ]
    m <- is.na(x)
    tot <- if (is.null(closure)) sum(x[!m]) else closure
    v <- c(replace(x, m, 0), tot - sum(x[!m]))
    if (any(m)) v <- ref_closed_step(v, c(m, FALSE), gms[m])
    z <- c(!m & x == 0, FALSE)
    if (any(z)) v <- ref_closed_step(v, z, frac * dl[i, z[-length(z)]])
    out[i, ] <- v[-length(v)]
  }
  out
}

plus_data <- function() {
  X <- matrix(c(45, 20, NA, 10, 0, 5,
                40, 15, 25, 8, 2, 4,
                42, 18, 22, 0, 3, 6,
                38, NA, 24, 9, 2.5, 5,
                44, 17, 26, 7, 0, 4,
                0, NA, 0, 0, 0, 30,
                39, 16, 23, 8, 2, NA), byrow = TRUE, ncol = 6,
              dimnames = list(paste0("s", 1:7), paste0("p", 1:6)))
  list(X = X, dl = c(0, 0, 0, 1, 1, 0.5))
}

test_that("multReplus keeps the input row names, also after deleting rows", {
  d <- plus_data()
  out <- suppressWarnings(multReplus(d$X, dl = d$dl))
  expect_equal(rownames(out), c("s1", "s2", "s3", "s4", "s5", "s7"))
  expect_equal(as.matrix(out), ref_plus(d$X[-6, ], d$dl))
})

test_that("multReplus keeps full precision when X has character columns", {
  num <- as.data.frame(plus_data()$X[-6, ])
  num$p1 <- num$p1 + c(pi, exp(1), sqrt(2), log(7), 1 / 3, sqrt(5)) / 100
  chr <- num
  chr$p5 <- as.character(chr$p5)
  dl <- plus_data()$dl
  expect_equal(multReplus(chr, dl = dl), multReplus(num, dl = dl), tolerance = 1e-14)
  fac <- num
  fac$p5 <- factor(fac$p5)
  expect_equal(multReplus(fac, dl = dl), multReplus(num, dl = dl), tolerance = 1e-14)
})

test_that("multReplus stops when closure is smaller than some row totals", {
  X <- plus_data()$X[-6, ]
  expect_error(multReplus(X, dl = plus_data()$dl, closure = 90), "closure")
})

test_that("multReplus carries the closure residual through the zero replacement", {
  X <- plus_data()$X[-6, ]
  dl <- plus_data()$dl
  out <- multReplus(X, dl = dl, closure = 100)
  expect_equal(as.matrix(out), ref_plus(X, dl, closure = 100), tolerance = 1e-12)
  expect_equal(as.matrix(out)[!is.na(X) & X > 0], X[!is.na(X) & X > 0])
})
