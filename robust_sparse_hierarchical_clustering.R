# ======================================
# Sparse & robust hierarchical clustering with optional dendrograms.
#
# This script implements an alternating optimization scheme that combines:
#   (1) Sparse feature weighting (variable weights w),
#   (2) Robust observation weighting via LOF (observation weights v),
#   (3) Agglomerative hierarchical clustering,
# and optionally renders dendrograms that highlight outliers.
#
# Dependencies ---------------------------------------------------------------
# CRAN: cluster, dbscan, stats, dynamicTreeCut, dendextend

import_pkg <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf("Package '%s' is required but not installed.", pkg))
  }
}
vapply(c("cluster","dbscan","stats","dynamicTreeCut","dendextend"), import_pkg, logical(1))

#' Compute observation robustness weights via LOF (inliers ~1, outliers ~0).
#'
#' For each cluster (if large enough), compute LOF in both weighted and unweighted
#' spaces and combine conservatively by pmin. If a cluster is too small, fall back
#' to global LOF. Finally, map LOF to (0,1] by v = 1 / max(LOF, epsilon).
#'
#' @param X Numeric matrix (n x p): observations in rows, features in columns.
#' @param w Numeric vector (p): nonnegative feature weights.
#' @param clusters Integer vector (n): cluster labels for each observation.
#' @param minPts Integer: LOF neighborhood size.
#' @param alpha Unused (kept for backward compatibility).
#' @return Numeric vector (n): robustness weights v in [0,1].
compute_observation_weights <- function(X, w, clusters, minPts = 10, alpha = 1) {
  n  <- nrow(X)
  Xw <- sweep(X, 2, w, '*')
  
  lof_w  <- rep(NA_real_, n)
  lof_un <- rep(NA_real_, n)
  
  uniq_cl <- sort(unique(clusters))
  for (cl in uniq_cl) {
    idx <- which(clusters == cl)
    if (length(idx) >= minPts) {
      # Per-cluster LOF (weighted & unweighted)
      lof_w[idx]  <- dbscan::lof(as.matrix(Xw[idx, , drop = FALSE]), minPts = minPts)
      lof_un[idx] <- dbscan::lof(as.matrix(X[idx, , drop = FALSE]),  minPts = minPts)
    }
  }
  
  # Fallback: global LOF for any NA/Inf entries
  if (any(!is.finite(lof_w))) {
    tmp <- dbscan::lof(as.matrix(Xw), minPts = minPts)
    lof_w[!is.finite(lof_w)] <- tmp[!is.finite(lof_w)]
  }
  if (any(!is.finite(lof_un))) {
    tmp <- dbscan::lof(as.matrix(X),  minPts = minPts)
    lof_un[!is.finite(lof_un)] <- tmp[!is.finite(lof_un)]
  }
  
  # Conservative combination and mapping to [0,1]
  lof_comb <- pmin(lof_w, lof_un)
  v <- 1 / pmax(lof_comb, 1e-8)
  v[!is.finite(v)] <- NA_real_
  pmax(0, pmin(1, v))
}

#' Update variable weights under L2=1 and L1<=s constraints.
#'
#' Uses (weighted) between-cluster variability per feature as a score,
#' then projects onto the intersection of L2 unit sphere and L1 ball of radius s.
#'
#' @param X Numeric matrix (n x p).
#' @param v Numeric vector (n): observation weights in [0,1].
#' @param clusters Integer vector (n): cluster labels.
#' @param s Numeric: L1 constraint radius (typ. s in (1, sqrt(p)]).
#' @return Numeric vector (p): updated feature weights w >= 0.
update_variable_weights <- function(X, v, clusters, s) {
  k <- length(unique(clusters))
  p <- ncol(X)
  V_Bkj <- numeric(p)
  
  # Weighted within-cluster variance accumulated per feature (serves as score)
  for (j in 1:p) {
    for (r in 1:k) {
      idx <- which(clusters == r)
      x_mean <- mean(X[idx, j])
      V_Bkj[j] <- V_Bkj[j] + sum(v[idx] * (X[idx, j] - x_mean)^2)
    }
  }
  
  w <- V_Bkj
  w[w < 0] <- 0
  
  # Project onto L2 unit sphere
  if (sum(w) > 0) {
    w <- w / sqrt(sum(w^2))
    # Then enforce L1 <= s (simple scaling if needed)
    l1 <- sum(abs(w))
    if (l1 > s) w <- w * s / l1
  }
  w
}

#' Quiet wrapper for dynamicTreeCut::cutreeDynamic()
#'
#' Suppresses console output to keep logs clean.
quiet_cutreeDynamic <- function(...) {
  suppressWarnings(suppressMessages({
    out <- NULL
    capture.output(
      out <- dynamicTreeCut::cutreeDynamic(...),
      file = nullfile()
    )
    out
  }))
}

#' Color dendrogram branches by outlier flags at leaf level.
#'
#' A branch is colored `col_out` iff *all* leaves in its subtree are flagged outliers.
#'
#' @param dend A dendrogram object.
#' @param leaf_flags Integer vector of {0,1} in dendrogram leaf order.
#' @param col_out Color for outlier branches.
#' @param col_other Color for non-outlier branches.
#' @return Colored dendrogram.
color_outlier_branches_leaforder <- function(dend, leaf_flags,
                                             col_out = "red", col_other = "grey60") {
  stopifnot(length(leaf_flags) == length(labels(dend)))
  pos <- 0L
  
  mark <- function(node) {
    # Leaf
    if (is.leaf(node)) {
      pos <<- pos + 1L
      is_out <- isTRUE(as.integer(leaf_flags[pos]) == 1L)
      attr(node, "all_out") <- is_out
      ep <- attr(node, "edgePar"); if (is.null(ep)) ep <- list()
      ep$col <- if (is_out) col_out else col_other
      attr(node, "edgePar") <- ep
      return(node)
    }
    # Internal: recurse children
    for (k in seq_along(node)) node[[k]] <- mark(node[[k]])
    child_all <- vapply(node, function(x) isTRUE(attr(x, "all_out")), logical(1))
    all_out <- all(child_all)
    
    attr(node, "all_out") <- all_out
    ep <- attr(node, "edgePar"); if (is.null(ep)) ep <- list()
    ep$col <- if (all_out) col_out else col_other
    attr(node, "edgePar") <- ep
    node
  }
  
  mark(dend)
}

#' Robust & Sparse Hierarchical Clustering (with optional dendrograms)
#'
#' Alternates between:
#'   1) Clustering on weighted features,
#'   2) Updating observation weights via LOF,
#'   3) Updating variable weights under L1/L2 constraints.
#' Final clustering is performed on the informative variables (nonzero w),
#' and dendrograms can be drawn with outliers highlighted.
#'
#' @param X Numeric matrix (n x p): observations x features.
#' @param s Numeric: L1 radius for variable weights (default: sqrt(p)).
#' @param linkage Character: hclust linkage (default: "ward.D2").
#' @param dendro_stage "informative" (default) or "all". If "all", outliers and
#'   dendrograms are computed from *all* variables; if "informative", from the
#'   subset of informative variables.
#' @param outlier_cut Numeric in (0,1): threshold on v to flag outliers.
#' @param plot_dendrograms Logical: draw dendrograms with outliers highlighted.
#'
#' @return List with elements:
#'   \item{clusters}{Integer vector (n): final cluster labels (dynamic tree cut).}
#'   \item{informative_vars}{Integer indices of informative variables (w > eps).}
#'   \item{outliers}{Integer indices of observations flagged as outliers.}
#'   \item{outlier_flags}{Integer vector (n) of {0,1}: outlier indicators.}
#'   \item{v}{Numeric vector (n): final observation weights in [0,1].}
#'   \item{w}{Numeric vector (p): final variable weights (L2=1, L1<=s).}
#'
#' @examples
#' # X <- scale(matrix(rnorm(200*20), 200, 20))
#' # res <- robust_sparse_clustering(X, s = sqrt(ncol(X)), plot_dendrograms = FALSE)
#' # str(res)
robust_sparse_clustering <- function(
    X,
    s             = sqrt(ncol(X)),
    linkage       = "ward.D2",
    dendro_stage  = c("informative", "all"),
    outlier_cut   = 0.5,
    plot_dendrograms = TRUE
) {
  dendro_stage <- match.arg(dendro_stage)
  
  # Basic checks (do not change behavior; fail early if inputs are malformed)
  if (!is.matrix(X)) stop("X must be a numeric matrix.")
  if (!is.numeric(s) || length(s) != 1L || s <= 0) stop("s must be a positive number.")
  if (!is.numeric(outlier_cut) || outlier_cut <= 0 || outlier_cut >= 1) {
    stop("outlier_cut must be in (0,1).")
  }
  
  p <- ncol(X); n <- nrow(X)
  w <- rep(1 / sqrt(p), p)  # Initialize variable weights on L2 sphere
  v <- rep(1, n)            # Initialize all observations as fully inliers
  epsilon   <- 1e-4         # Convergence tolerance
  max_iter  <- 100          # Max alternating iterations
  hang_val  <- 0.06         # Dendrogram hang
  label_cex <- 0.55         # Dendrogram label size
  
  # --- Alternating optimization ------------------------------------------------
  for (iter in 1:max_iter) {
    w_old <- w; v_old <- v
    
    # Cluster on weighted space
    Xw <- sweep(X, 2, w, '*')
    hc <- stats::hclust(stats::dist(Xw), method = linkage)
    clusters <- quiet_cutreeDynamic(
      dendro = hc,
      distM  = as.matrix(stats::dist(Xw))
    )
    
    # Update observation weights (robustness) and variable weights (sparsity)
    v <- compute_observation_weights(X, w, clusters)
    w <- update_variable_weights(X, v, clusters, s)
    
    # Convergence check
    if (sum(abs(w - w_old)) + sum(abs(v - v_old)) < epsilon) break
  }
  
  # --- Final clustering on informative variables -------------------------------
  informative_vars <- which(w > epsilon)
  if (length(informative_vars) == 0) informative_vars <- seq_len(ncol(X))
  
  final_hc <- stats::hclust(
    stats::dist(X[, informative_vars, drop = FALSE]),
    method = linkage
  )
  final_clusters <- quiet_cutreeDynamic(
    dendro = final_hc,
    distM  = as.matrix(stats::dist(X[, informative_vars, drop = FALSE]))
  )
  
  # Outlier flags consistent with selected dendrogram stage
  v_stage <- if (dendro_stage == "all") {
    compute_observation_weights(X, w, clusters)
  } else {
    compute_observation_weights(X, w, final_clusters)
  }
  outlier_flags <- as.integer(v_stage < outlier_cut)
  outliers <- which(outlier_flags == 1L)
  
  # --- Plotting ----------------------------------------------------------------
  if (isTRUE(plot_dendrograms)) {
    hc_all   <- if (dendro_stage == "all") hc else final_hc
    dend_all <- stats::as.dendrogram(hc_all)
    
    # Color branches by outlier flags (leaf order)
    leaf_order <- dendextend::order.dendrogram(dend_all)
    leaf_flags <- outlier_flags[leaf_order]
    dend_all   <- color_outlier_branches_leaforder(
      dend_all, leaf_flags,
      col_out = "red", col_other = "black"
    )
    dend_all <- dendextend::hang.dendrogram(dend_all, hang = hang_val)
    dend_all <- dendextend::set(dend_all, "labels_cex", label_cex)
    
    # Remove labels for compact plotting
    dend_all <- dendextend::set_labels(dend_all, rep("", length(leaf_order)))
    
    ytop_all <- max(hc_all$height, na.rm = TRUE)
    
    plot(dend_all,
         ylab = "Height",
         ylim = c(0, ytop_all * 1.3))
    
    if (any(outlier_flags == 1L)) {
      legend("topright", inset = c(0.05, 0.1), bty = "n",
             legend = c("outlier", "non-outlier"),
             col = c("red", "black"), lwd = 2, cex = 0.85)
    }
    
    # Clean dendrogram (non-outliers only)
    keep <- which(outlier_flags == 0L)
    if (length(keep) >= 2) {
      hc_clean <- if (dendro_stage == "all") {
        stats::hclust(stats::dist(sweep(X[keep, , drop = FALSE], 2, w, '*')), method = linkage)
      } else {
        stats::hclust(stats::dist(X[keep, informative_vars, drop = FALSE]), method = linkage)
      }
      dend_clean <- stats::as.dendrogram(hc_clean)
      dend_clean <- dendextend::hang.dendrogram(dend_clean, hang = hang_val)
      dend_clean <- dendextend::set(dend_clean, "labels_cex", label_cex)
      dend_clean <- dendextend::set_labels(dend_clean, rep("", length(keep)))
      
      ytop_clean <- max(hc_clean$height, na.rm = TRUE)
      
      plot(dend_clean,
           ylab = "Height",
           ylim = c(0, ytop_clean))
    }
  }
  
  # Return results
  list(
    clusters         = final_clusters,
    informative_vars = informative_vars,
    outliers         = outliers,
    outlier_flags    = outlier_flags,
    v                = v_stage,
    w                = w
  )
}
