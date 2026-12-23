typo_data <- function() {
  s <- sim_char_censored()
  Xbad <- s$Xchr
  Xbad$d <- as.character(Xbad$d)
  Xbad$d[3] <- "oops"
  Xp <- as.data.frame(s$Xnum)
  Xp$c[2] <- NA
  Xp$d <- as.character(Xp$d)
  Xp$d[3] <- "oops"
  list(s = s, Xbad = Xbad, Xp = Xp)
}

test_that("functions with a label reject non-numeric entries that do not match the label", {
  t <- typo_data()
  s <- t$s
  msg <- "non-numeric.*\"oops\".*column d"
  expect_error(cmultRepl(t$Xbad, label = "<dl", suppress.print = TRUE), msg)
  expect_error(multRepl(t$Xbad, label = "<dl", dl = s$dl), msg)
  expect_error(lrEM(t$Xbad, label = "<dl", dl = s$dl), msg)
  expect_error(lrDA(t$Xbad, label = "<dl", dl = s$dl, n.iters = 20), msg)
  expect_error(lrSVD(t$Xbad, label = "<dl", dl = s$dl, ncp = 1), msg)
  expect_error(multLN(t$Xbad, label = "<dl", dl = s$dl), msg)
  expect_error(multKM(t$Xbad, label = "<dl", dl = s$dl), msg)
  expect_error(zPatterns(t$Xbad, label = "<dl", plot = FALSE), msg)
})

test_that("functions without a label reject non-numeric entries", {
  t <- typo_data()
  s <- t$s
  msg <- "non-numeric.*\"oops\".*column d"
  expect_error(multReplus(t$Xp, dl = s$dl), msg)
  expect_error(lrEMplus(t$Xp, dl = s$dl), msg)
  expect_error(lrSVDplus(t$Xp, dl = s$dl, ncp = 1), msg)
  Xg <- as.data.frame(s$Xnum[, 3:4])
  Xg$d <- as.character(Xg$d)
  Xg$d[3] <- "oops"
  expect_error(perLog(Xg, groups = rep(1:2, length.out = nrow(Xg))), msg)
})

test_that("splineKM rejects non-numeric entries that do not match the label", {
  s <- sim_char_censored()
  x <- s$Xchr$a
  x[which(x != "<dl")[1]] <- "oops"
  expect_error(splineKM(x, label = "<dl", dl = rep(s$dl[1], length(x))), "non-numeric.*\"oops\"")
})

test_that("a label of NA still marks the unobserved values when other entries are character numbers", {
  s <- sim_char_censored()
  X <- s$Xchr
  X[X == "<dl"] <- NA
  expect_equal(lrEM(X, label = NA, dl = s$dl), lrEM(s$Xnum, label = 0, dl = s$dl), tolerance = 1e-12)
})
