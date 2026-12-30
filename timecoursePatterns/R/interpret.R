.require_fit <- function(object) {
  if (!inherits(object, "timecourse_patterns")) stop("Supply a fitted timecourse_patterns object.")
}

# Cluster IDs can be permuted across fits. Restrict the contingency table
# to pairs present and assigned in both, but keep all rows in the audit.
compare_patterns <- function(x, y, group_x = NULL, group_y = group_x) {
  .require_fit(x)
  .require_fit(y)
  if (!identical(x$times, y$times)) stop("Timepoints must match between fits.")
  if (is.null(group_x) != is.null(group_y)) stop("Choose an arm in each fit.")
  frame <- function(obj, group) {
    a <- obj$assignments[, c("feature_id", "group", "status", "cluster", "label")]
    a$row <- seq_len(nrow(a))
    if (!is.null(group)) {
      if (!is.character(group) || length(group) != 1L || !group %in% a$group) {
        stop("Choose an arm with assignments in each fit.")
      }
      a <- a[a$group == group, ]
    }
    a
  }
  key <- if (is.null(group_x)) c("feature_id", "group") else "feature_id"
  pairs <- merge(frame(x, group_x), frame(y, group_y), by = key, all = TRUE,
                 suffixes = c("_x", "_y"))
  pairs$status_x[is.na(pairs$row_x)] <- "absent"
  pairs$status_y[is.na(pairs$row_y)] <- "absent"
  ok <- !is.na(pairs$cluster_x) & !is.na(pairs$cluster_y)
  pairs$profile_rms <- NA_real_
  if (any(ok)) {
    a <- x$profiles[pairs$row_x[ok], , drop = FALSE]
    b <- y$profiles[pairs$row_y[ok], , drop = FALSE]
    pairs$profile_rms[ok] <- sqrt(rowMeans((a - b)^2))
  }
  pairs$row_x <- pairs$row_y <- NULL
  tab <- table(x = factor(pairs$cluster_x[ok], levels = seq_len(nrow(x$centers))),
               y = factor(pairs$cluster_y[ok], levels = seq_len(nrow(y$centers))))
  union <- outer(rowSums(tab), colSums(tab), "+") - tab
  jaccard <- tab / union
  jaccard[union == 0] <- NA_real_
  ari <- NA_real_
  if (sum(tab) >= 2L) {
    same <- sum(choose(tab, 2))
    left <- sum(choose(rowSums(tab), 2))
    right <- sum(choose(colSums(tab), 2))
    expected <- left * right / choose(sum(tab), 2)
    upper <- (left + right) / 2
    ari <- if (upper == expected) 1 else (same - expected) / (upper - expected)
  }
  list(pairs = pairs, comparable = sum(ok), total = nrow(pairs),
       counts = tab, jaccard = jaccard, adjusted_rand = ari)
}

# Each arm contributes one observation per feature to each enrichment test.
enrich_patterns <- function(object, sets, universe, group = NULL) {
  .require_fit(object)
  ids <- function(x) is.character(x) && !anyNA(x) && all(nzchar(x))
  if (!is.list(sets) || !length(sets) || is.null(names(sets)) || !ids(names(sets)) ||
      anyDuplicated(names(sets)) || !all(vapply(sets, ids, logical(1)))) {
    stop("Provide a named list of character feature sets with unique names.")
  }
  if (!ids(universe) || !length(universe)) stop("Supply an explicit character background universe.")
  universe <- unique(universe)
  a <- object$assignments
  a <- a[a$status == "assigned", ]
  if (!is.null(group)) {
    if (!ids(group) || length(group) != 1 || !group %in% a$group) stop("Unknown group.")
    a <- a[a$group == group, ]
  }
  if (!nrow(a) || !all(a$feature_id %in% universe)) {
    stop("The universe must contain all assigned features in the requested arms.")
  }
  sets <- lapply(sets, intersect, y = universe)
  n <- length(universe)
  m <- lengths(sets)
  tests <- unique(a[c("group", "cluster")])
  results <- lapply(seq_len(nrow(tests)), function(i) {
    g <- tests$group[i]
    cl <- tests$cluster[i]
    members <- a$feature_id[a$group == g & a$cluster == cl]
    hits <- vapply(sets, function(set) sum(members %in% set), integer(1))
    expected <- length(members) * m / n
    data.frame(group = g, cluster = cl, label = object$clusters$label[cl], set = names(sets),
               background = n, cluster_size = length(members), set_size = m, overlap = hits,
               expected = expected, fold = ifelse(expected > 0, hits / expected, NA_real_),
               pvalue = stats::phyper(hits - 1L, m, n - m, length(members), lower.tail = FALSE),
               row.names = NULL)
  })
  tab <- do.call(rbind, results)
  tab$padj <- stats::p.adjust(tab$pvalue, method = "BH")
  tab[order(tab$padj, tab$pvalue), ]
}

plot_feature <- function(object, feature_id, group = NULL, ...) {
  if (!is.character(feature_id) || length(feature_id) != 1L || is.na(feature_id)) {
    stop("Supply one feature ID.")
  }
  if (inherits(object, "timecourse_test")) {
    design <- object$design
    if (!feature_id %in% rownames(object$values)) stop("Unknown or filtered feature.")
    times <- design$times
    arms <- names(design$grid)
    measurements <- lapply(design$grid, function(cells) {
      lapply(design$cells[cells], function(j) object$values[feature_id, j])
    })
  } else {
    .require_fit(object)
    a <- object$assignments
    i <- which(a$feature_id == feature_id)
    if (!length(i)) stop("Feature has no rows in this fit.")
    times <- object$times
    arms <- a$group[i]
    measurements <- lapply(i, function(j) as.list(object$means[j, ]))
  }
  if (is.null(group)) group <- arms
  if (!is.character(group) || !length(group) || !all(group %in% arms) || anyDuplicated(group)) {
    stop("Choose available groups for this feature.")
  }
  data <- do.call(rbind, lapply(group, function(g) {
    z <- measurements[[match(g, arms)]]
    data.frame(group = g, time = rep(times, lengths(z)), value = unlist(z, use.names = FALSE),
               mean = rep(vapply(z, mean, numeric(1)), lengths(z)))
  }))
  params <- utils::modifyList(list(x = times, y = rep(0, length(times)), ylim = range(data$value),
                                   type = "n", xaxt = "n", bty = "l", xlab = "Time",
                                   ylab = "Transformed value", main = feature_id), list(...))
  do.call(graphics::plot, params)
  graphics::axis(1, at = times)
  for (j in seq_along(group)) {
    z <- data[data$group == group[j], ]
    first <- !duplicated(z$time)
    graphics::lines(z$time[first], z$mean[first], lwd = 2, lty = j)
    graphics::points(z$time, z$value, pch = j)
  }
  if (length(group) > 1L) {
    graphics::legend("topright", group, lty = seq_along(group), pch = seq_along(group), bty = "n")
  }
  invisible(data)
}
