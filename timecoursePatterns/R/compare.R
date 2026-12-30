# Apply a frozen set of centroids to new samples. The caller selects features
# before prediction, so no additional significance testing is implied.
predict.timecourse_patterns <- function(object, newdata, samples, baseline = "shared", ...,
                                        max_distance = NULL, min_margin = NULL) {
  if (!is.null(max_distance)) .nonnegative(max_distance, "max_distance")
  if (!is.null(min_margin)) {
    .nonnegative(min_margin, "min_margin")
    if (min_margin > 1) stop("min_margin must be at most one.")
  }
  design <- .design(newdata, samples, baseline)
  if (!identical(design$times, object$times)) stop("The timepoints must match the fitted grid.")
  x <- newdata[, design$samples$sample, drop = FALSE]
  index <- .all_features(x, design)
  means <- .stack(.cell_means(x, design$cells), design, index)
  scaled <- .standardize(means)
  ok <- scaled$valid
  index$cluster <- NA_integer_
  index$label <- "Unassigned"
  index$status <- ifelse(ok, "assigned", "constant")
  index$distance <- index$margin <- NA_real_
  index$reason <- NA_character_
  if (!is.null(object$membership)) {
    u <- matrix(NA_real_, nrow(index), nrow(object$centers),
                dimnames = list(NULL, rownames(object$centers)))
  }
  if (any(ok)) {
    d <- .prototype_distances(scaled$z[ok, , drop = FALSE], object$centers, object$settings$method)
    cluster <- max.col(-d, ties.method = "first")
    index$cluster[ok] <- cluster
    index$label[ok] <- object$clusters$label[cluster]
    index$distance[ok] <- sqrt(d[cbind(seq_len(nrow(d)), cluster)])
    index$margin[ok] <- .separation(d, cluster)
    if (!is.null(object$membership)) u[ok, ] <- .membership(d)
    far <- ambiguous <- rep(FALSE, nrow(index))
    if (!is.null(max_distance)) far <- ok & index$distance > max_distance
    if (!is.null(min_margin)) ambiguous <- ok & index$margin < min_margin
    index$reason[far] <- "distance"
    index$reason[ambiguous] <- "margin"
    index$reason[far & ambiguous] <- "distance and margin"
    reject <- far | ambiguous
    index$status[reject] <- "rejected"
    index$cluster[reject] <- NA_integer_
    index$label[reject] <- "Unassigned"
  }
  if (!is.null(object$membership)) attr(index, "membership") <- u
  index
}

# Use a union of features across the two arms. A one-arm discovery must
# remain distinguishable from a shared discovery with different shapes.
compare_arms <- function(object, arm_a, arm_b) {
  if (!inherits(object, "timecourse_patterns")) stop("Supply a fitted timecourse_patterns object.")
  a <- object$assignments
  tab <- if (is.null(object$statistics)) a else object$statistics
  valid <- function(arm) is.character(arm) && length(arm) == 1L && arm %in% tab$group
  if (!valid(arm_a) || !valid(arm_b) || arm_a == arm_b) {
    stop("Choose two different arm names present in the fit.")
  }
  ids <- unique(a$feature_id[a$group %in% c(arm_a, arm_b)])
  locate <- function(arm) {
    rows <- which(a$group == arm)
    rows[match(ids, a$feature_id[rows])]
  }
  i <- locate(arm_a)
  j <- locate(arm_b)
  status <- function(rows) ifelse(is.na(rows), "not_selected", a$status[rows])
  out <- data.frame(feature_id = ids, arm_a = rep(arm_a, length(ids)),
                    arm_b = rep(arm_b, length(ids)), status_a = status(i), status_b = status(j),
                    cluster_a = a$cluster[i], cluster_b = a$cluster[j],
                    label_a = a$label[i], label_b = a$label[j],
                    same_cluster = a$cluster[i] == a$cluster[j],
                    profile_rms = sqrt(rowMeans((object$profiles[i, , drop = FALSE] -
                                                 object$profiles[j, , drop = FALSE])^2)))
  out$profile_rms[is.na(out$same_cluster)] <- NA_real_
  out
}
