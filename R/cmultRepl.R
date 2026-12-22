cmultRepl <- function(X, label= 0, method= c("GBM","SQ","BL","CZM","user"),
                       output= c("prop","p-counts"),
                       frac= 0.65, threshold= 0.5, adjust= TRUE, 
                       t= NULL, s= NULL, z.warning= 0.8, z.delete= TRUE,
                       suppress.print= FALSE, delta= NULL) {
  
  if (is.character(X)) stop("X is a character vector or matrix: supply X as a numeric matrix or data frame (data frame columns may contain a character label such as \"<dl\")")
  if (is.vector(X) || (nrow(X)==1)) stop("X must be a data matrix with at least two rows")
  if (!is.na(label)) {
    if (!any(X==label,na.rm=TRUE)) stop(paste("Label",label,"was not found in the data set"))
    if (label!=0 & any(X==0,na.rm=TRUE)) stop("Zero values not labelled as count zeros were found in the data set")
    if (any(is.na(X))) stop(paste("NA values not labelled as count zeros were found in the data set"))
  }
  
  if (is.na(label)) {
    if (any(X==0,na.rm=TRUE)) stop("Zero values not labelled as count zeros were found in the data set")
    if (!any(is.na(X),na.rm=TRUE)) stop(paste("Label",label,"was not found in the data set"))
  }
  
  if (!missing(delta)) {
    warning("The delta argument is deprecated, use frac instead: frac has been set equal to delta.")
    frac <- delta
  }
  
  rnames <- rownames(X)
  if (!is.na(label)) X[X==label] <- NA
  X <- matrix(unlist(lapply(seq_len(ncol(X)), function(j) {x <- X[, j, drop = TRUE]; if (is.factor(x)) x <- as.character(x); y <- suppressWarnings(as.numeric(x)); if (any(is.na(y) & !is.na(x))) stop("X contains non-numeric values that do not match label (e.g. \"", x[is.na(y) & !is.na(x)][1], "\" in column ", if (is.null(colnames(X))) j else colnames(X)[j], "): correct them, or use label to mark censored or missing values"); y})), nrow = nrow(X), dimnames = list(rnames, colnames(X)))
  if (any(X < 0, na.rm = TRUE)) stop("X contains negative values")
  
  X <- as.data.frame(X)
  
  method <- match.arg(method)
  output <- match.arg(output)
  
  if (method=="user") {
    if (is.null(t) || is.null(s)) stop("method = \"user\" requires both t and s: t must be a matrix of the same dimensions as X and s a vector of length equal to the number of rows of X")
    t <- as.matrix(t)
    if (!is.numeric(t) || !identical(dim(t), dim(X))) stop("t must be a numeric matrix with the same dimensions as X (", nrow(X), " x ", ncol(X), ")")
    if (!is.numeric(s) || !(length(s) %in% c(1, nrow(X)))) stop("s must be a numeric vector of length equal to the number of rows of X (", nrow(X), ")")
  }
  
  checkNumZerosCol <- apply(X, 2, function(x) sum(is.na(x)))
  
  if (any(checkNumZerosCol/nrow(X) > z.warning)) {    
    cases <- which(checkNumZerosCol/nrow(X) > z.warning)    
    if (z.delete == TRUE) {
      if (length(cases) > (ncol(X)-2)) {
        stop(paste("Almost all columns contain >", z.warning*100,
                   "% zeros/unobserved values (see arguments z.warning and z.delete).",
                   sep="", collapse = ", "))
      }      
      X <- X[,-cases]      
      if (method=="user") {t <- t[, -cases, drop = FALSE]; t <- t/rowSums(t)}
      action <- "deleted"
      
      warning(paste("Column no. ",cases," containing >", z.warning*100,
                    "% zeros/unobserved values ", action, " (see arguments z.warning and z.delete).\n",
                    sep="", collapse = ", "))
    } else {      
      action <- "found"      
      warning(paste("Column no. ",cases," containing >", z.warning*100,
                    "% zeros/unobserved values ", action, " (see arguments z.warning and z.delete. Check out with zPatterns()).\n",
                    sep="", collapse = ", "))      
    }
  }
  
  checkNumZerosRow <- apply(X, 1, function(x) sum(is.na(x)))  
  if (any(checkNumZerosRow/ncol(X) > z.warning)) {    
    cases <- which(checkNumZerosRow/ncol(X) > z.warning)    
    if (z.delete == TRUE) {
      if (length(cases) > (nrow(X)-2)) {
        stop(paste("Almost all rows contain >", z.warning*100,
                   "% zeros/unobserved values (see arguments z.warning and z.delete).",
                   sep="", collapse = ", "))
      }
      X <- X[-cases,]      
      if (method=="user") {t <- t[-cases, , drop = FALSE]; if (length(s) > 1) s <- s[-cases]}
      action <- "deleted"
      
      warning(paste("Row no. ",cases," containing >", z.warning*100,
                    "% zeros/unobserved values ", action, " (see arguments z.warning and z.delete).\n",
                    sep="", collapse = ", "))
    } else {      
      action <- "found"      
      warning(paste("Row no. ", cases," containing >", z.warning*100,
                    "% zeros/unobserved values ", action,
                    " (see arguments z.warning and z.delete. Check out with zPatterns()).\n",
                    sep="", collapse = ", "))      
    }
  }
  
  N <- nrow(X); D <- ncol(X)
  n <- apply(X,1,sum,na.rm=TRUE)
  
  # Determining t and s
  
  if (method!="CZM"){
    if (method=="user") {t <- t}
    else {
      alpha <- matrix(0,nrow=N,ncol=D)
      for (i in 1:N){
        alpha[i,] <- apply(X,2,function(x) sum(x[-i],na.rm=TRUE))
      }
      t <- alpha/rowSums(alpha)
      if ((method=="GBM") && (any(t==0))) {stop("GBM method: not enough information to compute t hyper-parameter,
                                                probably there are columns with < 2 positive values.")}
    }
    s <- switch(method,
                GBM = 1/apply(t,1,function(x) exp(mean(log(x)))),
                SQ = sqrt(n),
                BL = D,
                user = s)  
    repl <- t*(s/(n+s))
  }
  
  if (method=="CZM"){
    repl <- frac*matrix(1,ncol=D,nrow=N)*(threshold/n)
  }
  
  # Multiplicative replacement on the closed data
  
  n_sums <- rowSums(X, na.rm = TRUE)
  X2 <- X / n_sums
  
  colmins <- apply(X2, 2, min, na.rm = TRUE)
  adjusted <- 0
  
  for (i in 1:N){
    row_na <- is.na(X2[i, ])
    
    if (any(row_na)){
      z <- which(row_na)
      X2[i, z] <- repl[i, z]
      
      if (adjust == TRUE){
        violators <- X2[i, z] > colmins[z]
        if (any(violators)){
          f <- which(violators)
          X2[i, z[f]] <- frac * colmins[z[f]]
          adjusted <- adjusted + length(f)
        }
      }
      # Adjust the non-missing values proportionally
      X2[i, -z] <- (1 - sum(X2[i, z])) * X2[i, -z]
    }
  }      
  
  # Rescale to p-counts if required
  
  if (output=="p-counts"){
    for (i in 1:N){
      
      if (any(is.na(X[i,]))){
        zero <- which(is.na(X[i,]))
        pos <- setdiff(1:D,zero)[1]
        X[i,zero] <- (X[i,pos]/X2[i,pos])*X2[i,zero]
      }
    }
    res <- X
  }
  else {res <- X2}
  
  if (suppress.print == FALSE){
    if ((adjust==TRUE) & (adjusted > 0)) {message(paste("No. adjusted imputations: ",adjusted,"\n"))}
  }
  return(as.data.frame(res))
}