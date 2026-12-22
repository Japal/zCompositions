zPatterns <- function(X, label = NULL, plot = TRUE,
                       axis.labels = c("Component", "Pattern ID"),
                       bar.ordered = as.character(c(FALSE, FALSE)),
                       bar.colors = c("red3", "red3"), bar.labels = FALSE, 
                       show.means = FALSE, round.means = 2, cex.means = 1,
                       type.means = c("cgm", "am"),
                       cell.colors = c("dodgerblue", "white"), 
                       cell.labels = c(label, paste("No", label)),
                       cex.axis = 1.1, grid.color = "black",
                       grid.lty = "dotted", legend = TRUE, suppress.print = FALSE, ...) {
  
  type.means <- match.arg(type.means)
  
  if (is.null(dim(X)) || nrow(X) < 1 || ncol(X) < 1) {
    stop("X must be a matrix or data.frame class object")
  }
  
  if (is.null(label)) stop("A value for label must be given")
  
  if (!is.na(label)) {
    if (!any(X == label, na.rm = TRUE)) stop(paste("Label", label, "was not found in the data set"))
    if (label != 0 && any(X == 0, na.rm = TRUE)) warning("Unidentified zero values were found and will be ignored")
    if (any(is.na(X))) warning("Unidentified NA values were found in the data set and will be ignored")
  } else {
    if (any(X == 0, na.rm = TRUE)) warning("Unidentified zero values were found in the data set and will be ignored")
    if (!any(is.na(X))) stop(paste("Label", label, "was not found in the data set"))
  }
  
  if (is.na(label)) {
    miss <- as.matrix(is.na(X))
  } else {
    miss <- as.matrix(!is.na(X) & X == label)
  }
  
  rnames <- rownames(X)
  X[miss] <- NA
  X_mat <- matrix(unlist(lapply(seq_len(ncol(X)), function(j) {x <- X[, j, drop = TRUE]; if (is.factor(x)) x <- as.character(x); y <- suppressWarnings(as.numeric(x)); if (any(is.na(y) & !is.na(x))) stop("X contains non-numeric values that do not match label (e.g. \"", x[is.na(y) & !is.na(x)][1], "\" in column ", if (is.null(colnames(X))) j else colnames(X)[j], "): correct them, or use label to mark censored or missing values"); y})), nrow = nrow(X), dimnames = list(rnames, colnames(X)))
  if (any(X_mat < 0, na.rm = TRUE)) {
    stop("X contains negative values")
  }
  
  if (!is.logical(plot) || length(plot) != 1 || is.na(plot)) {
    stop("plot must be TRUE or FALSE")
  }
  
  if (!is.logical(legend) || length(legend) != 1 || is.na(legend)) {
    stop("legend must be TRUE or FALSE")
  }
  
  if (!is.logical(suppress.print) || length(suppress.print) != 1 || is.na(suppress.print)) {
    stop("suppress.print must be TRUE or FALSE")
  }
  
  if (length(axis.labels) != 2) {
    stop("axis.labels must contain two labels")
  }
  
  if (length(bar.colors) != 2) {
    stop("bar.colors must contain two colors")
  }
  
  if (length(cell.colors) != 2) {
    stop("cell.colors must contain two colors")
  }
  
  if (length(cell.labels) != 2) {
    stop("cell.labels must contain two labels")
  }
  
  n <- nrow(X_mat)
  p <- ncol(X_mat)
  
  
  if (is.null(colnames(X_mat))) {
    colnames(X_mat) <- paste0("P", seq_len(p))
  }
  
  if (!is.logical(show.means) || length(show.means) != 1 || is.na(show.means)) {
    stop("show.means must be TRUE or FALSE")
  }
  
  if (!is.logical(bar.labels) || length(bar.labels) != 1 || is.na(bar.labels)) {
    stop("bar.labels must be TRUE or FALSE")
  }
  
  if (!is.numeric(round.means) || length(round.means) != 1 || is.na(round.means) ||
      round.means < 0 || round.means != as.integer(round.means)) {
    stop("round.means must be a non-negative integer")
  }
  
  if (!is.numeric(cex.means) || length(cex.means) != 1 || is.na(cex.means) || cex.means <= 0) {
    stop("cex.means must be a positive numeric value")
  }
  
  if (!is.numeric(cex.axis) || length(cex.axis) != 1 || is.na(cex.axis) || cex.axis <= 0) {
    stop("cex.axis must be a positive numeric value")
  }
  
  
  pat_chars <- do.call(paste, c(as.data.frame(miss * 1L), sep = ""))
  pat_table <- table(pat_chars)
  unique_pats <- names(pat_table)
  
  pat_ID_vec <- match(pat_chars, unique_pats)
  pat_ID_factor <- factor(pat_ID_vec, levels = 1:length(unique_pats))
  
  pat_freq <- round(as.vector(pat_table) / n * 100, 2)
  prop_col <- round(colSums(miss * 1L) / n * 100, 2)
  prop_total <- round(sum(miss * 1L) / (n * p) * 100, 2)
  
  unique_idx <- match(unique_pats, pat_chars)
  tab_num <- miss[unique_idx, , drop = FALSE] * 1L
  rownames(tab_num) <- as.character(1:length(unique_pats))
  colnames(tab_num) <- colnames(X_mat)
  
  pat_ID_levels <- rownames(tab_num)
  
  if (length(bar.ordered) == 1) {
    bar.ordered <- rep(bar.ordered, 2)
  }
  
  if (length(bar.ordered) != 2) {
    stop("bar.ordered must have length 1 or 2")
  }
  
  bar_ordered_bool <- as.logical(bar.ordered)
  
  bar_ordered_bool[is.na(bar_ordered_bool)] <- FALSE
  
  if (bar_ordered_bool[1]) {
    ord1 <- order(pat_freq, decreasing = TRUE)
    tab_num <- tab_num[ord1, , drop = FALSE]
    pat_ID_levels <- pat_ID_levels[ord1]
    pat_freq <- pat_freq[ord1]
  }
  
  if (bar_ordered_bool[2]) {
    ord2 <- order(prop_col, decreasing = TRUE)
    tab_num <- tab_num[, ord2, drop = FALSE]
    X_mat <- X_mat[, ord2, drop = FALSE]
    prop_col <- prop_col[ord2]
  }
  
  X_NA_ignored <- X_mat
  X_NA_ignored[!is.na(X_NA_ignored) & X_NA_ignored == 0] <- NA
  
  if (plot) {
    oldpar <- par(no.readonly = TRUE)
    on.exit({
      layout(1)
      par(oldpar)
    }, add = TRUE)
    
    zones <- matrix(c(2, 4, 1, 3), ncol = 2, byrow = TRUE)
    layout(zones, widths = c(4/5, 1.5/5), heights = c(2/5, 3.5/5))
    par(...)
    
    par(mar = c(3, 3, 0.5, 0.5))
    a <- tab_num[nrow(tab_num):1, , drop = FALSE]
    image(1:ncol(a), 1:nrow(a), t(a), col = rev(cell.colors), axes = FALSE)
    mtext(side = 1, text = axis.labels[1], line = 1.75)
    mtext(side = 2, text = axis.labels[2], line = 1.75)
    par(mgp = c(3, 0.3, 0))
    axis(side = 1, at = 1:ncol(a), labels = colnames(a), tck = 0, cex.axis = cex.axis)
    axis(side = 2, at = 1:nrow(a), labels = rownames(a), las = 2, tck = 0, cex.axis = cex.axis)
    box()
    grid(ncol(a), nrow(a), col = grid.color, lty = grid.lty)
    
    if (show.means) {
      agg_list <- by(X_NA_ignored, pat_ID_factor, function(chunk) {
        if (type.means == "cgm") {
          ms <- apply(chunk, 2, function(x) {
            x <- x[!is.na(x) & x > 0]
            if (length(x) == 0) NA_real_ else exp(mean(log(x)))
          })
          ms[is.na(ms)] <- 0
          s <- sum(ms)
          if (s > 0) round(ms / s * 100, round.means) else rep(0, length(ms))
        } else {
          apply(chunk, 2, function(x) if (all(is.na(x))) NA else mean(x, na.rm = TRUE))
        }
      }, simplify = FALSE)
      
      agg_mat <- do.call(rbind, agg_list)
      if (type.means == "am") agg_mat <- round(agg_mat, round.means)
      
      agg_mat <- agg_mat[match(pat_ID_levels, rownames(agg_mat)), , drop = FALSE]
      agg_mat_rev <- agg_mat[nrow(agg_mat):1, , drop = FALSE]
      
      if (type.means == "cgm") {
        agg_mat_rev[agg_mat_rev == 0] <- NA
      }
      
      x_coords <- col(agg_mat_rev)
      y_coords <- row(agg_mat_rev)
      labels_vec <- as.vector(agg_mat_rev)
      valid <- !is.na(labels_vec)
      
      if (any(valid)) {
        text(x_coords[valid], y_coords[valid], labels = labels_vec[valid], cex = cex.means)
      }
    }
    
    par(mar = c(0, 3.25, 1, 0.75))
    barplot_top <- barplot(as.vector(prop_col), axes = FALSE, col = bar.colors[1], xaxs = "i",
                           ylim = c(0, max(prop_col) * 1.2))
    if (bar.labels) {
      text(barplot_top, as.vector(prop_col), labels = as.vector(prop_col), cex = 0.85, pos = 3)
    }
    
    par(mar = c(3.25, 0, 0.75, 0.75))
    barplot_side <- barplot(rev(as.vector(pat_freq)), horiz = TRUE, axes = FALSE, col = bar.colors[2], yaxs = "i",
                            xlim = c(0, max(pat_freq) * 1.3))
    if (bar.labels) {
      text(rev(as.vector(pat_freq)), barplot_side, labels = rev(as.vector(pat_freq)), cex = 0.85, pos = 4)
    }
    
    par(mar = c(0, 0, 3, 0))
    plot.new()
    if (legend) {
      if (any(is.na(cell.labels))) cell.labels[is.na(cell.labels)] <- "NA"
      legend("topleft", legend = cell.labels, pch = c(22, 22), bty = "n",
             pt.bg = cell.colors, pt.cex = 2, cex = 1.1)
    }
  }
  
  tab_char <- matrix(ifelse(tab_num == 1, "+", "-"), nrow = nrow(tab_num), dimnames = dimnames(tab_num))
  tab_print <- data.frame(Patt.ID = pat_ID_levels, tab_char, No.Unobs = rowSums(tab_num == 1), 
                          Patt.Perc = pat_freq, stringsAsFactors = FALSE, check.names = FALSE)
  
  if (!suppress.print) {
    cat("Patterns ('+' means ", cell.labels[1], ", '-' means ", cell.labels[2], ") \n\n", sep = "")
    print(tab_print, row.names = FALSE)
    cat("\nPercentage cells by component \n")
    print(prop_col)
    cat(sprintf("\nOverall percentage cells: %s%% \n", prop_total))
  }
  
  invisible(factor(pat_ID_vec, levels = pat_ID_levels))
}
