lrSVDplus <- function(X, dl = NULL, frac = 0.65, ncp = 2, beta = 0.5, method = c("ridge", "EM"), row.w = NULL,
                      coeff.ridge = 1, threshold = 1e-10, seed = NULL, nb.init = 1, max.iter = 1000,
                      z.warning=0.8, z.delete=TRUE, ...) {
  
  if (is.null(dim(X)) || nrow(X) < 2 || ncol(X) < 2) {
    stop("X must be a data matrix with at least two rows and two columns")
  }
  
  rnames <- rownames(X)
  X <- matrix(unlist(lapply(seq_len(ncol(X)), function(j) {x <- X[, j, drop = TRUE]; if (is.factor(x)) x <- as.character(x); y <- suppressWarnings(as.numeric(x)); if (any(is.na(y) & !is.na(x))) stop("X contains non-numeric values (e.g. \"", x[is.na(y) & !is.na(x)][1], "\" in column ", if (is.null(colnames(X))) j else colnames(X)[j], "): use 0 for values below the detection limit and NA for missing values"); y})), nrow = nrow(X), dimnames = list(rnames, colnames(X)))
  if (any(X < 0, na.rm = TRUE)) stop("X contains negative values")
  
  if (!is.null(row.w)) {
    if (!is.numeric(row.w) || length(row.w) != nrow(X) ||
        any(!is.finite(row.w)) || any(row.w < 0) || sum(row.w) <= 0) {
      stop("row.w must be a numeric vector of finite non-negative weights with length equal to nrow(X)")
    }
  }
  
  if (is.character(dl)) stop("dl must be a numeric vector or matrix")
  if (is.null(dl)){ # If dl not given use min per column
    dl <- apply(X, 2, function(x) min(x[!is.na(x) & x != 0], na.rm = TRUE))
    warning("No dl vector or matrix provided. The minimum observed values for each column used as detection limits.")
  }
  if (is.vector(dl)) dl <- matrix(dl,nrow=1)
  dl <- as.matrix(dl) # Avoids problems when dl might be multiple classes
  if (!is.numeric(dl)) {
    stop("dl must be numeric")
  }
  
  if (any(dl < 0, na.rm = TRUE) || any(!is.finite(dl), na.rm = TRUE)) {
    stop("Detection limits in dl must be non-negative and finite")
  }
  
  if (any(is.na(X)) == FALSE) stop("No missing data were found in the data set")
  if (any(X == 0, na.rm = TRUE) == FALSE) stop("No zeros were found in the data set")
  if (ncol(dl) != ncol(X)) stop("The number of columns in X and dl do not agree")
  
  if (nrow(dl) > 1 && nrow(dl) != nrow(X)) {
    stop("The number of rows in X and dl do not agree")
  }
  
  if (!is.numeric(frac) || length(frac) != 1 || is.na(frac) || frac <= 0 || frac > 1) {
    stop("frac must be a single numeric value in the interval (0, 1]")
  }
  
  if (!is.numeric(beta) || length(beta) != 1 || is.na(beta) || beta < 0 || beta > 1) {
    stop("beta must be a single numeric value between 0 and 1")
  }
  
  if (!is.numeric(threshold) || length(threshold) != 1 || is.na(threshold) || threshold <= 0) {
    stop("threshold must be a positive numeric value")
  }
  
  if (!is.numeric(max.iter) || length(max.iter) != 1 || is.na(max.iter) ||
      max.iter < 1 || max.iter != as.integer(max.iter)) {
    stop("max.iter must be a positive integer")
  }
  
  if (!is.numeric(nb.init) || length(nb.init) != 1 || is.na(nb.init) ||
      nb.init < 1 || nb.init != as.integer(nb.init)) {
    stop("nb.init must be a positive integer")
  }
  
  if (!is.numeric(coeff.ridge) || length(coeff.ridge) != 1 ||
      is.na(coeff.ridge) || coeff.ridge <= 0) {
    stop("coeff.ridge must be a positive numeric value")
  }
  
  if (!is.numeric(z.warning) || length(z.warning) != 1 || is.na(z.warning) ||
      z.warning < 0 || z.warning > 1) {
    stop("z.warning must be a single numeric value between 0 and 1")
  }
  
  svd.triplet <- function(X, row.w = NULL, col.w = NULL, ncp = Inf) # From FactoMineR package
  {
    tryCatch.W.E <- function(expr) {
      W <- NULL
      w.handler <- function(w) {
        W <<- w
        invokeRestart("muffleWarning")
      }
      list(value = withCallingHandlers(tryCatch(
        expr,
        error = function(e)
          e
      ),
      warning = w.handler),
      warning = W)
    }
    if (is.null(row.w))
      row.w <- rep(1 / nrow(X), nrow(X))
    if (is.null(col.w))
      col.w <- rep(1, ncol(X))
    ncp <- min(ncp, nrow(X) - 1, ncol(X))
    row.w <- row.w / sum(row.w)
    X <- t(t(X) * sqrt(col.w)) * sqrt(row.w)
    if (ncol(X) < nrow(X)) {
      svd.usuelle <- tryCatch.W.E(svd(X, nu = ncp, nv = ncp))$value
      if (inherits(svd.usuelle, "error")) {
        svd.usuelle <- tryCatch.W.E(svd(t(X), nu = ncp, nv = ncp))$value
        if (!inherits(svd.usuelle, "error")) {
          aux <- svd.usuelle$u
          svd.usuelle$u <- svd.usuelle$v
          svd.usuelle$v <- aux
        }
        else {
          bb <- eigen(crossprod(X, X), symmetric = TRUE)
          svd.usuelle <- vector(mode = "list", length = 3)
          svd.usuelle$d <- bb$values
          svd.usuelle$d[svd.usuelle$d < 0] <- 0
          svd.usuelle$d <- sqrt(svd.usuelle$d)
          svd.usuelle$v <- bb$vectors[, 1:ncp, drop = FALSE]
          denom <- pmax(svd.usuelle$d[1:ncp], .Machine$double.eps)
          svd.usuelle$u <- t(t(crossprod(t(X), svd.usuelle$v)) / denom)
        }
      }
      U <- svd.usuelle$u
      V <- svd.usuelle$v
      if (ncp > 1) {
        mult <- sign(as.vector(crossprod(rep(1, nrow(
          V
        )),
        as.matrix(V))))
        mult[mult == 0] <- 1
        U <- t(t(U) * mult)
        V <- t(t(V) * mult)
      }
      U <- U / sqrt(row.w)
      V <- V / sqrt(col.w)
    }
    else {
      
      svd.usuelle <- tryCatch.W.E(svd(t(X), nu = ncp, nv = ncp))$value
      if (inherits(svd.usuelle, "error")) {
        svd.usuelle <- tryCatch.W.E(svd(X, nu = ncp, nv = ncp))$value
        if (!inherits(svd.usuelle, "error")) {
          aux <- svd.usuelle$u
          svd.usuelle$u <- svd.usuelle$v
          svd.usuelle$v <- aux
        }
        else {
          bb <- eigen(crossprod(t(X), t(X)), symmetric = TRUE)
          svd.usuelle <- vector(mode = "list", length = 3)
          svd.usuelle$d <- bb$values
          svd.usuelle$d[svd.usuelle$d < 0] <- 0
          svd.usuelle$d <- sqrt(svd.usuelle$d)
          svd.usuelle$v <- bb$vectors[, 1:ncp, drop = FALSE]
          denom <- pmax(svd.usuelle$d[1:ncp], .Machine$double.eps)
          svd.usuelle$u <- t(t(crossprod(X, svd.usuelle$v)) / denom)
        }
      }
      U <- svd.usuelle$v
      V <- svd.usuelle$u
      mult <-
        sign(as.vector(crossprod(rep(1, nrow(
          V
        )), as.matrix(V))))
      mult[mult == 0] <- 1
      V <- t(t(V) * mult) / sqrt(col.w)
      U <- t(t(U) * mult) / sqrt(row.w)
    }
    vs <- svd.usuelle$d[1:min(ncol(X), nrow(X) - 1)]
    num <- which(vs[1:ncp] < 1e-15)
    if (length(num) == 1) {
      U[, num] <- U[, num, drop = FALSE] * vs[num]
      V[, num] <- V[, num, drop = FALSE] * vs[num]
    }
    if (length(num) > 1) {
      U[, num] <- t(t(U[, num]) * vs[num])
      V[, num] <- t(t(V[, num]) * vs[num])
    }
    res <- list(vs = vs, U = U, V = V)
    return(res)
  }
  
  impute <- function(X = NULL, dl = NULL, bal = NULL, frac = 0.65, ncp = 2, beta = 0.5, method = c("ridge", "EM"),
                     row.w = NULL, coeff.ridge = 1, threshold = 1e-10, seed = NULL, max.iter = 1000, init = 1, ...) {
    # (scale argument removed: no scaling of olr columns by (weighted) variance allowed)
    
    # Weighted AVERAGE = moyenne poids
    moy.p <- function(V, poids) {
      res <- sum(V * poids, na.rm = TRUE) / sum(poids[!is.na(V)])
    }
    
    # Geometric mean by columns
    gm <- function(x, na.rm = TRUE) {
      n_valid <- if (na.rm) sum(!is.na(x)) else length(x)
      exp(sum(log(x), na.rm = na.rm) / n_valid)
    }
    
    if (!is.null(seed)) {set.seed(seed)} # fix seed to have same results
    
    # OLR of initial DATA MATRIX
    # patterns
    
    missRaw <- which(is.na(X))
    zeRaw <- which(X == 0)
    obsRaw <- which((!is.na(X)) & (!(X == 0)))
    
    X <- as.matrix(X)
    Xaux <- X # copy original raw data with NA and zeros
    
    caux <- apply(Xaux, 1, sum, na.rm = TRUE)
    
    if (any(caux <= 0)) {
      stop("At least one row has zero observed sum; log-ratio imputation cannot proceed")
    }
    
    # Initial imputation of zeros
    fr <- if (init == 1) frac else runif(1, 0.50, 0.8)
    est <- matrix(0, nrow(X), ncol(X))
    est[zeRaw] <- fr * dl[zeRaw]
    adj <- 1 - rowSums(est) / caux
    adj[adj <= 0] <- 1
    X[zeRaw] <- (est / adj)[zeRaw]
    
    # Initial geo mean imputation of missing (ignores 0s in original column if any)
    
    gmeans <- apply(Xaux, 2, function(x) gm(x[!is.na(x) & x > 0], na.rm = TRUE))
    
    if (any(!is.finite(gmeans))) {
      stop("Cannot compute finite geometric means; at least one column has no positive observed values")
    }
    
    nn <- nrow(X)
    gmeans <- matrix(rep(1, nn), ncol = 1) %*% gmeans
    X[missRaw] <- gmeans[missRaw]
    
    if (any(X <= 0, na.rm = TRUE)) {
      stop("X contains non-positive values before log-ratio transformation")
    }
    
    unRaw <- c(missRaw, zeRaw)
    obsMask <- !is.na(Xaux) & Xaux != 0
    ncp <- min(ncp, ncol(X) - 1, nrow(X) - 1)
    
    olr <- function(X) t(bal %*% t(log(X)))
    
    olr.inv <- function(Xhat) {
      X <- exp(t(t(bal) %*% t(Xhat)))
      X / rowSums(X)
    }
    
    bound <- function(X) {
      X <- X * caux / rowSums(X * obsMask)
      viol <- which(X > dl)
      X[viol] <- dl[viol]
      if (any(X <= 0, na.rm = TRUE)) {
        stop("Xaux2 contains non-positive values before log-ratio transformation")
      }
      X
    }
    
    step <- function(Mstar) {
      mean.p <- apply(Mstar, 2, moy.p, row.w)
      Xhat <- t(t(Mstar) - mean.p)
      X <- olr.inv(Xhat)
      svd.res <- svd.triplet(Xhat, row.w = row.w, ncp = ncp)
      
      sigma2 <- nrow(Xhat) * ncol(Xhat) / min(ncol(Xhat), nrow(Xhat) - 1) * sum((svd.res$vs[-c(1:ncp)] ^ 2) / 
                                                                                  ((nrow(Xhat) - 1) * ncol(Xhat) - (nrow(Xhat) - 1) * ncp - ncol(Xhat) * ncp + ncp ^ 2))
      
      if ((ncp + 1) <= length(svd.res$vs)) {
        sigma2 <- min(sigma2 * coeff.ridge, svd.res$vs[ncp + 1] ^ 2)
      } else {
        sigma2 <- sigma2 * coeff.ridge
      }
      
      if (method == "EM") sigma2 <- 0
      
      lambda.shrinked <- (svd.res$vs[1:ncp] ^ 2 - sigma2) / svd.res$vs[1:ncp]
      fittedX <- tcrossprod(t(t(svd.res$U[, 1:ncp, drop = FALSE] * row.w) * lambda.shrinked), svd.res$V[, 1:ncp, drop = FALSE])
      fittedX <- fittedX / row.w
      fittedXRaw <- olr.inv(fittedX)
      
      X[unRaw] <- (fittedXRaw * exp(rowMeans(log(X)) - rowMeans(log(fittedXRaw))))[unRaw]
      X <- bound(olr.inv(t(t(olr(X)) + mean.p)))
      X <- X / rowSums(X)
      
      fittedXRCRaw <- olr.inv(t(t(fittedX) + mean.p))
      Xo <- Xaux * rowSums(X * obsMask) / caux
      X[obsRaw] <- ((fittedXRCRaw[obsRaw]) ^ (1 - beta)) * ((Xo[obsRaw]) ^ beta)
      
      olr(bound(X / rowSums(X)))
    }
    
    Mstar <- olr(bound(X))
    nb.iter <- 0
    step.max <- 1
    
    while (ncp > 0) {
      M1 <- step(Mstar)
      nb.iter <- nb.iter + 1
      criterion <- sum((M1 - Mstar) ^ 2)
      if (criterion <= threshold) {
        Mstar <- M1
        break
      }
      if (nb.iter >= max.iter) {
        Mstar <- M1
        warning(paste0("Stopped after ", max.iter, " iterations without reaching convergence; consider increasing max.iter or reducing ncp"))
        break
      }
      if (nb.iter + 2 > max.iter) {
        Mstar <- M1
        next
      }
      M2 <- step(M1)
      r <- M1 - Mstar
      v <- M2 - 2 * M1 + Mstar
      alpha <- max(1, min(step.max, sqrt(criterion / sum(v ^ 2))))
      if (alpha == step.max) step.max <- 4 * step.max
      Mnew <- tryCatch(step(Mstar + 2 * alpha * r + alpha ^ 2 * v), error = function(e) NULL)
      nb.iter <- nb.iter + 2
      if (is.null(Mnew) || any(!is.finite(Mnew))) {
        Mnew <- M2
        step.max <- max(1, step.max / 4)
      }
      Mstar <- Mnew
    }
    
    X <- olr.inv(Mstar)
    completeObs <- Xaux
    imp <- X * caux / rowSums(X * obsMask)
    completeObs[unRaw] <- pmin(imp[unRaw], dl[unRaw])
    completeObs <- completeObs / rowSums(completeObs)
    
    result <- list()
    result$completeObs <- completeObs
    return(result)
  }
  # end IMPUTE function
  
  method <- match.arg(method)
  
  zero_or_na <- is.na(X) | X == 0
  
  checkNumZerosCol <- colSums(zero_or_na)
  
  if (any(checkNumZerosCol/nrow(X) > z.warning)) {    
    cases <- which(checkNumZerosCol/nrow(X) > z.warning)    
    if (z.delete == TRUE) {
      if (length(cases) > (ncol(X)-2)) {
        stop(paste("Almost all columns contain >", z.warning*100,
                   "% zeros/unobserved values (see arguments z.warning and z.delete).",
                   sep=""))
      }      
      
      X <- X[, -cases, drop = FALSE]
      dl <- dl[, -cases, drop = FALSE]
      action <- "deleted"
      
      warning(paste("Column no. ",cases," containing >", z.warning*100,
                    "% zeros/unobserved values ", action, " (see arguments z.warning and z.delete).\n",
                    sep=""))
    } else {      
      action <- "found"      
      warning(paste("Column no. ",cases," containing >", z.warning*100,
                    "% zeros/unobserved values ", action, " (see arguments z.warning and z.delete. Check out with zPatterns()).\n",
                    sep=""))      
    }
  }
  
  zero_or_na <- is.na(X) | X == 0
  
  checkNumZerosRow <- rowSums(zero_or_na)
  if (any(checkNumZerosRow/ncol(X) > z.warning)) {    
    cases <- which(checkNumZerosRow/ncol(X) > z.warning)    
    if (z.delete == TRUE) {
      if (length(cases) > (nrow(X)-2)) {
        stop(paste("Almost all rows contain >", z.warning*100,
                   "% zeros/unobserved values (see arguments z.warning and z.delete).",
                   sep=""))
      }
      
      X <- X[-cases, , drop = FALSE]
      
      if (nrow(dl) > 1) {
        dl <- dl[-cases, , drop = FALSE]
      }
      
      if (!is.null(row.w)) {
        row.w <- row.w[-cases]
      }
      action <- "deleted"
      
      warning(paste("Row no. ",cases," containing >", z.warning*100,
                    "% zeros/unobserved values ", action, " (see arguments z.warning and z.delete).\n",
                    sep=""))
    } else {      
      action <- "found"      
      warning(paste("Row no. ", cases," containing >", z.warning*100,
                    "% zeros/unobserved values ", action,
                    " (see arguments z.warning and z.delete. Check out with zPatterns()).\n",
                    sep=""))      
    }
  }
  
  ## Preliminaries ----
  
  X <- as.data.frame(X)
  nn <- nrow(X)
  D <- ncol(X)
  c <- apply(X, 1, sum, na.rm = TRUE)
  
  
  if (!is.numeric(ncp) || length(ncp) != 1 || is.na(ncp) ||
      ncp < 1 || ncp != as.integer(ncp)) {
    stop("ncp must be a positive integer")
  }
  
  if (ncp > min(nn - 2, D - 2)) {
    stop("ncp is too large for the size of the data matrix")
  }
  
  if (is.null(row.w)) {
    row.w <- rep(1, nn) / nn
  } else {
    if (!is.numeric(row.w) || length(row.w) != nn ||
        any(!is.finite(row.w)) || any(row.w < 0) || sum(row.w) <= 0) {
      stop("row.w must be a numeric vector of finite non-negative weights with length equal to nrow(X)")
    }
    row.w <- row.w / sum(row.w)
  }
  
  
  # Check for closure
  closed <- 0
  if (all(abs(c - mean(c)) < .Machine$double.eps ^ 0.3))
    closed <- 1
  
  Xaux <- as.matrix(X)
  
  if (any(rowSums(Xaux, na.rm = TRUE) <= 0)) {
    stop("At least one row has zero observed sum; log-ratio imputation cannot proceed")
  }
  
  XauxClosed <- Xaux / apply(Xaux, 1, sum, na.rm = TRUE)
  
  # Order columns by number of zeros
  Xtmp <- X # copy of original data
  Xtmp[X == 0] <- NA
  pz <- apply(apply(Xtmp, 2, is.na), 2, sum) / nn
  X <- X[, order(-pz), drop = FALSE] # decreasing order
  if (nrow(dl) == 1) {
    dl <- matrix(dl[, order(-pz), drop = FALSE], nrow = 1)
  }
  else {
    dl <- dl[, order(-pz), drop = FALSE]
  }
  
  # Indexes type of values
  missingRaw <- which(is.na(X)) # missing
  zeroRaw <- which(X == 0) # zeros
  observedRaw <- which((!is.na(X)) & (!(X == 0))) # observed
  
  # Balance matrix for olr
  Smat <- diag(rep(1, D))
  Smat[upper.tri(Smat)] <- -1
  Smat <- Smat[-D, ]
  bal <- Smat
  numsbp <- dim(Smat)[1]
  for (f in 1:numsbp) {
    den <- sum(bal[f, ] == -1)
    num <- sum(bal[f, ] == 1)
    bal[f, bal[f, ] == 1] <- sqrt(den / ((den + num) * num))
    bal[f, bal[f, ] == -1] <- -sqrt(num / ((den + num) * den))
  }
  
  # Build dl matrix for SVD imputation
  if (nrow(dl) == 1) dl <- matrix(rep(1, nn), ncol = 1) %*% dl
  
  if (any(dl[zeroRaw] <= 0)) {
    stop("Detection limits for zeros must be strictly positive: dl is 0 for at least one zero value (check the dl given for that column or cell)")
  }
  # Set observed data as upper bound for estimates of observed values
  Xaux2 <- as.matrix(X)
  # DL observed and missing values = maximum value = observed = infinity upper bound
  Xmax <- apply(X, 2, max, na.rm = TRUE)
  
  if (any(!is.finite(Xmax))) {
    stop("At least one column has no finite observed values")
  }
  
  Xmax <- matrix(rep(1, nn), ncol = 1) %*% Xmax
  dl[observedRaw] <- Xmax[observedRaw] # dl observed
  dl[missingRaw] <- Xmax[missingRaw] # dl missing
  colnames(dl) <- colnames(X)
  
  ## Imputation ---
  
  for (i in 1:nb.init) {
    
    if (!any(is.na(X)) && !any(X == 0, na.rm = TRUE)) {
      X <- X[, colnames(Xtmp), drop = FALSE]
      return(as.data.frame(X))
    }
    
    
    res.impute <- impute(X = X, dl = dl, bal = bal, frac = frac, ncp = ncp, beta = beta, method = method,
                         row.w = row.w, coeff.ridge = coeff.ridge, threshold = threshold,
                         seed = if (!is.null(seed)) {
                           seed + i - 1
                         } else {
                           NULL
                         }, max.iter = max.iter, init = i)
  }
  
  ## Final section ---
  
  # Re-scale to original units
  Y <- res.impute$completeObs
  XauxClosed <- XauxClosed[, order(-pz), drop = FALSE]
  Y <- Y / rowSums(Y * (!is.na(XauxClosed) & XauxClosed != 0))
  XauxClosed[missingRaw] <- Y[missingRaw]
  XauxClosed[zeroRaw] <- Y[zeroRaw]
  X <- XauxClosed * c
  
  if (closed == 1) {
    X <- (X / apply(X, 1, sum)) * c[1]
  }
  
  # Original order
  X <- X[, colnames(Xtmp), drop = FALSE]
  
  return(as.data.frame(X))
}