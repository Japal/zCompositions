get_inner <- function(f, name) {
  env <- new.env(parent = environment(f))
  for (e in as.list(body(f))) {
    if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]]) &&
        as.character(e[[2]]) == name) {
      eval(e, env)
    }
  }
  if (!exists(name, envir = env, inherits = FALSE)) {
    stop("Helper '", name, "' was not found in the body of the function")
  }
  get(name, envir = env)
}

cond_normal <- function(M, C, varobs) {
  dep <- setdiff(seq_along(M), varobs)
  b <- solve(C[varobs, varobs, drop = FALSE], C[varobs, dep, drop = FALSE])
  list(betas = rbind(M[dep] - drop(t(b) %*% M[varobs]), b),
       resid = C[dep, dep, drop = FALSE] - C[dep, varobs, drop = FALSE] %*% b)
}

ref_em <- function(Y, tol = 1e-12, maxit = 10000) {
  n <- nrow(Y); p <- ncol(Y)
  M <- colMeans(Y, na.rm = TRUE)
  C <- diag(apply(Y, 2, var, na.rm = TRUE), p)
  incomplete <- which(rowSums(is.na(Y)) > 0)
  for (it in 1:maxit) {
    Yhat <- Y
    V <- matrix(0, p, p)
    for (r in incomplete) {
      m <- which(is.na(Y[r, ])); o <- which(!is.na(Y[r, ]))
      b <- solve(C[o, o, drop = FALSE], C[o, m, drop = FALSE])
      Yhat[r, m] <- M[m] + drop(t(b) %*% (Y[r, o] - M[o]))
      V[m, m] <- V[m, m] + C[m, m, drop = FALSE] - C[m, o, drop = FALSE] %*% b
    }
    Mnew <- colMeans(Yhat)
    Cnew <- (crossprod(sweep(Yhat, 2, Mnew)) + V) / (n - 1)
    done <- max(abs(c(Mnew - M, Cnew - C))) < tol
    M <- Mnew; C <- Cnew
    if (done) break
  }
  list(Yhat = Yhat, M = M, C = C)
}

sim_alr_normal <- function(n = 60, seed = 1) {
  set.seed(seed)
  S <- matrix(0.5, 3, 3); diag(S) <- 1
  Z <- MASS::mvrnorm(n, c(1, 0.5, -0.5), S)
  X <- cbind(1, exp(Z))
  X <- X / rowSums(X)
  for (j in 2:4) X[sample(n, round(0.15 * n)), j] <- NA
  X[rowSums(is.na(X[, -1])) < 3, ]
}

trunc_mean <- function(mu, sigma, cut) {
  z <- (cut - mu) / sigma
  f <- function(t) t * exp(dnorm(t, log = TRUE) - pnorm(z, log.p = TRUE))
  mu + sigma * integrate(f, -Inf, z, rel.tol = 1e-10)$value
}

sim_far_censored <- function() {
  set.seed(4)
  S <- matrix(0.95, 3, 3); diag(S) <- 1
  Z <- MASS::mvrnorm(40, c(1, 0.5, 0), S)
  X <- cbind(1, exp(Z)) * runif(40, 1, 2)
  dl <- c(0, 0, X[1, 3] * exp(-4), 0)
  X[1, 3] <- 0
  list(X = X, dl = dl)
}

sim_single_part <- function(unobs = 0) {
  set.seed(3)
  Z <- MASS::mvrnorm(30, c(0, 0, 0), diag(3))
  X <- 10 * cbind(1, exp(Z)) * runif(30, 1, 2)
  X[2:6, 4] <- unobs; X[7:9, 3] <- unobs
  X[1, 2:4] <- unobs
  X
}

sim_cens_pair <- function(n, seed) {
  set.seed(seed)
  S <- matrix(c(1, .2, .2, .2, 1, .95, .2, .95, 1), 3)
  Z <- MASS::mvrnorm(n, c(0, 0, 0), S)
  X <- cbind(1, exp(Z)); X <- X / rowSums(X)
  cut <- qnorm(0.3)
  cen <- Z[, 2:3] < cut
  dl <- matrix(0, n, 4); dl[, 3:4] <- X[, 1] * exp(cut)
  X[, 3:4][cen] <- 0
  list(X = X, dl = dl, Z = Z, both = which(cen[, 1] & cen[, 2]))
}

sim_char_censored <- function(n = 40, seed = 2) {
  set.seed(seed)
  Z <- MASS::mvrnorm(n, c(2, 1, 0.5), diag(3) * 0.3 + 0.1)
  X <- cbind(exp(Z), 100 * pi * exp(rnorm(n, 0, 0.1)))
  colnames(X) <- c("a", "b", "c", "d")
  rownames(X) <- paste0("s", seq_len(n))
  dl <- c(quantile(X[, 1], 0.15), quantile(X[, 2], 0.2), 0, 0)
  cen <- cbind(X[, 1] < dl[1], X[, 2] < dl[2], FALSE, FALSE)
  Xchr <- as.data.frame(X)
  Xchr$a <- ifelse(cen[, 1], "<dl", as.character(X[, 1]))
  Xchr$b <- ifelse(cen[, 2], "<dl", as.character(X[, 2]))
  Xnum <- X
  Xnum[, 1:2] <- suppressWarnings(cbind(as.numeric(Xchr$a), as.numeric(Xchr$b)))
  Xnum[cen] <- 0
  list(Xnum = Xnum, Xchr = Xchr, dl = unname(dl), cen = cen)
}

sim_lowrank <- function(n = 40, D = 10, r = 2, seed = 1) {
  set.seed(seed)
  L <- matrix(rnorm(n * r), n) %*% matrix(rnorm(r * D), r) + matrix(rnorm(D), n, D, byrow = TRUE)
  X <- exp(L - rowMeans(L)) * runif(n, 50, 150)
  colnames(X) <- paste0("p", seq_len(D))
  rownames(X) <- paste0("s", seq_len(n))
  X
}

lowrank_missing <- function(Xt, prop = 0.1, seed = 1) {
  set.seed(seed)
  n <- nrow(Xt); D <- ncol(Xt)
  miss <- matrix(FALSE, n, D)
  miss[sample(n * D, round(prop * n * D))] <- TRUE
  miss[, 1] <- FALSE
  for (k in 1:3) {
    cm <- matrix(apply(ifelse(miss, NA, Xt), 2, max, na.rm = TRUE), n, D, byrow = TRUE)
    miss[miss & Xt >= cm] <- FALSE
  }
  miss
}

lowrank_censored <- function(Xt, q = 0.12) {
  dl <- apply(Xt, 2, quantile, q)
  dl[1] <- 0
  cen <- Xt < matrix(dl, nrow(Xt), ncol(Xt), byrow = TRUE)
  list(dl = unname(dl), cen = cen)
}

lowrank_zeros_missing <- function(seed) {
  Xt <- sim_lowrank(seed = seed)
  n <- nrow(Xt); D <- ncol(Xt)
  dl <- apply(Xt, 2, quantile, 0.10)
  dl[1:4] <- 0
  zer <- Xt < matrix(dl, n, D, byrow = TRUE)
  na <- matrix(FALSE, n, D)
  na[, 2:4] <- matrix(runif(n * 3) < 0.1, n)
  cm <- matrix(apply(ifelse(na, NA, Xt), 2, max, na.rm = TRUE), n, D, byrow = TRUE)
  na[na & Xt >= cm] <- FALSE
  X <- Xt
  X[zer] <- 0
  X[na] <- NA
  list(Xt = Xt, X = X, dl = unname(dl), un = zer | na)
}
