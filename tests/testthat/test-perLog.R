run_perLog <- function(...) {
  res <- NULL
  utils::capture.output(res <- perLog(...))
  res
}

lr_pairs <- function(X) {
  cmb <- combn(ncol(X), 2)
  LR <- apply(cmb, 2, function(k) log(X[, k[1]] / X[, k[2]]))
  colnames(LR) <- apply(cmb, 2, function(k) paste(colnames(X)[k], collapse = "/"))
  LR
}

welch_dis <- function(LR, g, alpha = 0.05) {
  pr <- combn(levels(g), 2)
  tt <- matrix(NA_real_, ncol(pr), ncol(LR),
               dimnames = list(apply(pr, 2, paste, collapse = " vs "), colnames(LR)))
  dis <- tt
  for (k in seq_len(ncol(pr))) {
    for (j in seq_len(ncol(LR))) {
      x <- LR[g == pr[1, k], j]
      y <- LR[g == pr[2, k], j]
      if (length(x) < 2 || length(y) < 2) next
      w <- t.test(x, y)
      tt[k, j] <- w$statistic
      dis[k, j] <- qnorm(pt(abs(w$statistic), w$parameter, lower.tail = FALSE, log.p = TRUE),
                         lower.tail = FALSE, log.p = TRUE) / qnorm(1 - alpha / 2)
    }
  }
  list(t = tt, dis = dis)
}

perm_pval <- function(obs, perm) (1 + sum(perm >= obs)) / (length(perm) + 1)

auto_p_ref <- function(r, alpha = 0.05, mAdj = "BH") {
  nsig <- function(k) {
    pO <- perm_pval(sum(r$disEl^k, na.rm = TRUE),
                    sapply(r$disEl_Prm, function(x) sum(x^k, na.rm = TRUE)))
    if (pO > alpha) return(0)
    bg <- rowSums(r$disEl^k, na.rm = TRUE)
    bgP <- matrix(sapply(r$disEl_Prm, function(x) rowSums(x^k, na.rm = TRUE)), nrow(r$disEl))
    pB <- sapply(seq_along(bg), function(i) perm_pval(bg[i], bgP[i, ]))
    pB[rowSums(!is.na(r$disEl)) == 0] <- NA
    1 + sum(p.adjust(pB, mAdj) <= alpha, na.rm = TRUE)
  }
  n10 <- nsig(10)
  for (k in 2:9) if (nsig(k) >= n10) return(k)
  9
}

sim_three_groups <- function(seed, n = 18, D = 4, shift = 1.5) {
  set.seed(seed)
  X <- matrix(exp(rnorm(n * D, sd = 0.5)), n, D, dimnames = list(NULL, paste0("x", 1:D)))
  g <- factor(rep(c("A", "B", "C"), length.out = n))
  X[g == "A", 2] <- X[g == "A", 2] * shift
  list(X = X, g = g)
}

test_that("perLog Welch t and elemental dissimilarities match t.test", {
  set.seed(1)
  X <- matrix(exp(rnorm(20 * 3, sd = 0.5)), 20, 3, dimnames = list(NULL, c("a", "b", "c")))
  g <- factor(rep(c("G1", "G2"), each = 10))
  X[g == "G1", "a"] <- X[g == "G1", "a"] * 2
  r <- suppressMessages(run_perLog(X, groups = g, p = 2, R = 9))
  ref <- welch_dis(lr_pairs(X), g)
  expect_equal(r$wts, ref$t, tolerance = 1e-12)
  expect_equal(r$disEl, ref$dis, tolerance = 1e-12)
  wt <- unname(abs(ref$t[1, ]))
  LR <- lr_pairs(X)
  df <- sapply(1:3, function(j) unname(t.test(LR[g == "G1", j], LR[g == "G2", j])$parameter))
  expect_equal(unname(r$disEl[1, ]), qnorm(pt(wt, df)) / qnorm(0.975), tolerance = 1e-12)
})

test_that("perLog keeps logratios with very large Welch t in the statistic", {
  set.seed(1)
  n <- 50
  X <- matrix(exp(rnorm(2 * n * 3, sd = 0.5)), 2 * n, 3, dimnames = list(NULL, c("a", "b", "c")))
  g <- factor(rep(c("G1", "G2"), each = n))
  X[g == "G1", "a"] <- X[g == "G1", "a"] * exp(3)
  R <- 19
  r <- run_perLog(X, groups = g, p = 2, R = R)
  ref <- welch_dis(lr_pairs(X), g)
  expect_true(all(abs(ref$t[1, 1:2]) > 20))
  expect_true(all(is.finite(r$disEl)))
  expect_equal(r$disEl, ref$dis, tolerance = 1e-10)
  expect_equal(r$disOv, sum(ref$dis^2), tolerance = 1e-10)
  expect_equal(r$pvalOv, 1 / (R + 1))
})

test_that("perLog %Ctb bet-grp diss is the share of each pair's between-group dissimilarity", {
  set.seed(11)
  n <- 24
  X <- matrix(exp(rnorm(n * 4, sd = 0.5)), n, 4, dimnames = list(NULL, paste0("x", 1:4)))
  g <- factor(rep(c("A", "B", "C"), length.out = n))
  X[g == "A", 2] <- X[g == "A", 2] * 2.2
  X[g == "B", 3] <- X[g == "B", 3] * 2.25
  set.seed(8)
  r <- run_perLog(X, groups = g, p = 2, R = 49, posthoc.lr = TRUE)
  s <- r$posthoc.logratios$summary
  expect_gte(length(s), 2)
  for (pr in names(s)) {
    d <- r$disEl[pr, ]
    expect_equal(s[[pr]][, "%Ctb bet-grp diss"], 100 * d^2 / sum(d^2, na.rm = TRUE), tolerance = 1e-12)
    expect_equal(sum(s[[pr]][, "%Ctb bet-grp diss"], na.rm = TRUE), 100)
    expect_equal(s[[pr]][, "%Ctb overall diss"], 100 * d^2 / r$disOv, tolerance = 1e-12)
  }
})

test_that("perLog p = \"auto\" follows the documented rule with two groups", {
  n <- 10
  set.seed(4)
  X <- matrix(exp(rnorm(2 * n * 5, sd = 0.5)), 2 * n, 5, dimnames = list(NULL, paste0("x", 1:5)))
  X[1:n, 1] <- X[1:n, 1] * 1.6
  g <- factor(rep(c("a", "b"), each = n))
  set.seed(104)
  r <- suppressMessages(run_perLog(X, groups = g, R = 99))
  pv <- function(k) perm_pval(sum(r$disEl^k), sapply(r$disEl_Prm, function(x) sum(x^k)))
  ok <- which(sapply(2:9, pv) <= 0.05)
  p_ref <- if (pv(10) > 0.05) 2 else if (length(ok)) (2:9)[ok[1]] else 9
  expect_equal(r$p, p_ref)
  expect_equal(r$p, auto_p_ref(r))
  expect_equal(r$pvalOv, pv(p_ref))
})

test_that("perLog permutation p-values are (1 + b)/(R + 1) and p-value = alpha is significant", {
  set.seed(2)
  n <- 15
  X <- matrix(exp(rnorm(n * 3, sd = 0.2)), n, 3, dimnames = list(NULL, c("a", "b", "c")))
  g <- factor(rep(c("A", "B", "C"), each = 5))
  X[g == "A", "a"] <- X[g == "A", "a"] * 3
  R <- 39
  set.seed(5)
  r <- run_perLog(X, groups = g, p = 2, R = R, posthoc.g = TRUE, posthoc.lr = TRUE)
  set.seed(5)
  LR <- lr_pairs(X)
  prm <- lapply(1:R, function(i) welch_dis(LR[sample(n), , drop = FALSE], g)$dis)
  expect_equal(r$disEl_Prm, prm, tolerance = 1e-10)
  obs <- welch_dis(LR, g)$dis
  expect_equal(r$pvalOv, perm_pval(sum(obs^2), sapply(prm, function(x) sum(x^2))))
  pB <- sapply(1:3, function(i) perm_pval(sum(obs[i, ]^2), sapply(prm, function(x) sum(x[i, ]^2))))
  expect_equal(unname(r$posthoc.groups$summary[, "Adj p-value"]), p.adjust(pB, "BH"), tolerance = 1e-12)
  expect_true(all(r$posthoc.groups$summary[, "Adj p-value"] > 0))
  sel <- which(p.adjust(pB, "BH") <= 0.05)
  expect_gte(length(sel), 1)
  expect_equal(names(r$posthoc.logratios$summary), rownames(obs)[sel])
  pE <- t(sapply(sel, function(i) sapply(1:3, function(j) perm_pval(obs[i, j]^2, sapply(prm, function(x) x[i, j]^2)))))
  pE_adj <- matrix(p.adjust(c(pE), "BH"), nrow(pE))
  for (k in seq_along(sel)) {
    expect_equal(unname(r$posthoc.logratios$summary[[k]][, "Adj p-value"]), pE_adj[k, ], tolerance = 1e-12)
  }

  set.seed(1)
  Y <- matrix(exp(rnorm(20 * 3, sd = 0.3)), 20, 3, dimnames = list(NULL, c("a", "b", "c")))
  h <- factor(rep(c("G1", "G2"), each = 10))
  Y[h == "G1", "a"] <- Y[h == "G1", "a"] * 5
  set.seed(1)
  r2 <- run_perLog(Y, groups = h, p = 2, R = 19, alpha = 0.05, posthoc.g = TRUE)
  expect_equal(r2$pvalOv, 0.05)
  expect_false(is.null(r2$posthoc.groups))
})

test_that("perLog returns the result with a message when the overall test is not significant", {
  set.seed(3)
  X <- matrix(exp(rnorm(20 * 3)), 20, 3, dimnames = list(NULL, c("a", "b", "c")))
  g <- factor(rep(c("G1", "G2"), each = 10))
  set.seed(3)
  expect_message(r <- run_perLog(X, groups = g, p = 2, R = 19, posthoc.g = TRUE, posthoc.lr = TRUE),
                 "No significant overall difference")
  expect_s3_class(r, "perLog.output")
  expect_gt(r$pvalOv, 0.05)
  expect_null(r$posthoc.groups)
  expect_null(r$posthoc.logratios)
  expect_equal(r$disOv, sum(welch_dis(lr_pairs(X), g)$dis^2), tolerance = 1e-12)
})

test_that("perLog keeps the overall result when posthoc.lr finds no significant pair of groups", {
  d <- sim_three_groups(68)
  set.seed(1)
  expect_message(r <- run_perLog(d$X, groups = d$g, p = 2, R = 99, posthoc.g = TRUE, posthoc.lr = TRUE),
                 "No pair of groups")
  expect_s3_class(r, "perLog.output")
  expect_lte(r$pvalOv, 0.05)
  expect_true(all(r$posthoc.groups$summary[, "Adj p-value"] > 0.05))
  expect_null(r$posthoc.logratios)
})

test_that("perLog drops unused factor levels", {
  d <- sim_three_groups(11, n = 24, shift = 2.2)
  gu <- factor(as.character(d$g), levels = c("A", "B", "C", "Z"))
  set.seed(8)
  ru <- run_perLog(d$X, groups = gu, p = 2, R = 49, posthoc.g = TRUE)
  set.seed(8)
  r0 <- run_perLog(d$X, groups = d$g, p = 2, R = 49, posthoc.g = TRUE)
  expect_equal(ru$disEl, r0$disEl)
  expect_equal(ru$pvalOv, r0$pvalOv)
  expect_equal(ru$posthoc.groups$summary, r0$posthoc.groups$summary)
  g1 <- factor(rep("A", 24), levels = c("A", "B"))
  expect_error(run_perLog(d$X, groups = g1, p = 2, R = 9), "only one level with observations")
})

test_that("perLog excludes pairs of groups that cannot be tested from the p-value adjustment", {
  d <- sim_three_groups(5, n = 17, shift = 5)
  g <- factor(c(as.character(d$g)[-17], "S"))
  g[g == "C"] <- "B"
  g <- droplevels(g)
  set.seed(2)
  r <- suppressWarnings(run_perLog(d$X, groups = g, p = 2, R = 49, posthoc.g = TRUE))
  untestable <- rowSums(!is.na(r$disEl)) == 0
  expect_equal(unname(untestable), c(FALSE, TRUE, TRUE))
  bg <- rowSums(r$disEl^2, na.rm = TRUE)
  pB <- sapply(1:3, function(i) perm_pval(bg[i], sapply(r$disEl_Prm, function(x) sum(x[i, ]^2, na.rm = TRUE))))
  pB[untestable] <- NA
  expect_equal(unname(r$posthoc.groups$summary[, "Adj p-value"]), p.adjust(pB, "BH"), tolerance = 1e-12)

  set.seed(3)
  X <- matrix(rexp(30 * 3), 30, 3, dimnames = list(NULL, c("a", "b", "c")))
  X[16:23, 1] <- 0
  X[24:30, 2] <- 0
  X[1:15, 3] <- X[1:15, 3] * 4
  set.seed(1)
  rz <- run_perLog(X, R = 49, posthoc.g = TRUE)
  expect_equal(rownames(rz$disEl), c("000 vs 010", "000 vs 100", "010 vs 100"))
  expect_true(all(is.na(rz$disEl["010 vs 100", ])))
  expect_true(is.na(rz$posthoc.groups$summary["010 vs 100", "Adj p-value"]))
  expect_equal(rz$p, auto_p_ref(rz))
  bg <- rowSums(rz$disEl^rz$p, na.rm = TRUE)
  pB <- sapply(1:2, function(i) perm_pval(bg[i], sapply(rz$disEl_Prm, function(x) sum(x[i, ]^rz$p, na.rm = TRUE))))
  expect_equal(unname(rz$posthoc.groups$summary[1:2, "Adj p-value"]), p.adjust(pB, "BH"), tolerance = 1e-12)
})

test_that("perLog works with two-part compositions", {
  set.seed(1)
  X <- matrix(exp(rnorm(20 * 2, sd = 0.5)), 20, 2, dimnames = list(NULL, c("a", "b")))
  g <- factor(rep(c("G1", "G2"), each = 10))
  X[g == "G1", "a"] <- X[g == "G1", "a"] * 3
  set.seed(2)
  r <- run_perLog(X, groups = g, p = 2, R = 19, posthoc.g = TRUE, posthoc.lr = TRUE)
  tt <- t.test(log(X[g == "G1", 1] / X[g == "G1", 2]), log(X[g == "G2", 1] / X[g == "G2", 2]))
  expect_equal(unname(r$wts[1, 1]), unname(tt$statistic), tolerance = 1e-12)
  expect_equal(colnames(r$disEl), "a/b")
  s <- r$posthoc.logratios$summary[["G1 vs G2"]]
  expect_equal(rownames(s), "a/b")
  expect_equal(unname(s[, "wts"]), unname(tt$statistic), tolerance = 1e-12)
  expect_equal(unname(s[, "%Ctb bet-grp diss"]), 100)
  expect_equal(r$posthoc.logratios$significance[["G1 vs G2"]],
               matrix(c(NA, -1, 1, NA), 2, dimnames = list(c("a", "b"), c("a", "b"))))

  d <- sim_three_groups(11, n = 24, D = 2, shift = 3)
  set.seed(3)
  r3 <- run_perLog(d$X, groups = d$g, p = 2, R = 19, posthoc.lr = TRUE)
  expect_true(length(r3$posthoc.logratios$summary) >= 1)
  for (s in r3$posthoc.logratios$summary) expect_equal(rownames(s), "x1/x2")
})

test_that("perLog post-hoc summaries are stored unrounded and decisions use unrounded p-values", {
  d <- sim_three_groups(33)
  R <- 98
  set.seed(1)
  r <- run_perLog(d$X, groups = d$g, p = 2, R = R, posthoc.g = TRUE)
  bg <- rowSums(r$disEl^2)
  pB <- p.adjust(sapply(1:3, function(i) perm_pval(bg[i], sapply(r$disEl_Prm, function(x) sum(x[i, ]^2)))), "BH")
  expect_equal(unname(r$posthoc.groups$summary[, "Bet-Grp diss"]), unname(bg), tolerance = 1e-14)
  expect_equal(unname(r$posthoc.groups$summary[, "%Ctb overall diss"]), unname(100 * bg / sum(bg)), tolerance = 1e-14)
  expect_equal(unname(r$posthoc.groups$summary[, "Adj p-value"]), pB, tolerance = 1e-14)
  j <- which(round(pB, 4) < pB & pB < 0.05)
  expect_length(j, 1)
  a <- (round(pB[j], 4) + pB[j]) / 2
  expect_lte(r$pvalOv, a)
  set.seed(1)
  expect_message(ra <- run_perLog(d$X, groups = d$g, p = 2, R = R, alpha = a, posthoc.lr = TRUE),
                 "No pair of groups")
  expect_null(ra$posthoc.logratios)
})

test_that("perLog print method shows a concise summary and returns the object invisibly", {
  set.seed(1)
  X <- matrix(exp(rnorm(20 * 3, sd = 0.5)), 20, 3, dimnames = list(NULL, c("a", "b", "c")))
  g <- factor(rep(c("G1", "G2"), each = 10))
  X[g == "G1", "a"] <- X[g == "G1", "a"] * 3
  set.seed(1)
  r <- run_perLog(X, groups = g, p = 2, R = 49, posthoc.g = TRUE)
  out <- utils::capture.output(v <- withVisible(print(r)))
  expect_false(v$visible)
  expect_identical(v$value, r)
  expect_true(any(grepl("Test statistic E = ", out)))
  expect_true(any(grepl("Post-hoc analysis by pairs of groups", out)))
  expect_lt(length(out), 20)
})

test_that("perLog gives an informative error when groups = NULL and zero patterns cannot define groups", {
  set.seed(1)
  X <- matrix(exp(rnorm(60)), 20, 3)
  expect_error(perLog(X, R = 9), "grouping factor")
  X[, 1] <- 0
  expect_error(perLog(X, R = 9), "grouping factor")
})

test_that("perLog does not round numeric columns when X has non-numeric columns", {
  set.seed(1)
  X <- data.frame(a = rexp(20), b = rexp(20), c = rexp(20))
  g <- factor(rep(c("G1", "G2"), each = 10))
  Xc <- X
  Xc$a <- sprintf("%.17g", X$a)
  set.seed(1)
  r <- suppressMessages(run_perLog(X, groups = g, p = 2, R = 9))
  set.seed(1)
  rc <- suppressMessages(run_perLog(Xc, groups = g, p = 2, R = 9))
  expect_equal(rc$disEl, r$disEl, tolerance = 1e-13)
  expect_equal(rc$wts, welch_dis(lr_pairs(as.matrix(X)), g)$t, tolerance = 1e-12)
  Xf <- X
  Xf$b <- factor(sprintf("%.17g", X$b))
  set.seed(1)
  rf <- suppressMessages(run_perLog(Xf, groups = g, p = 2, R = 9))
  expect_equal(rf$disEl, r$disEl, tolerance = 1e-13)
})
