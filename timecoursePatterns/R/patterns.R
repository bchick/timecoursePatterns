# An internal reversal must clear both endpoints by a fraction of the
# centroid range. A delayed rise has less area under the curve than a
# straight line between its endpoints. Use the actual sampling intervals.
.describe <- function(centers, times, fraction) {
  out <- lapply(seq_len(nrow(centers)), function(i) {
    z <- centers[i, ]
    first <- z[1L]
    last <- z[length(z)]
    span <- diff(range(z))
    delta <- last - first
    margin <- fraction * span
    peak <- max(z) - max(first, last) >= margin
    dip <- min(first, last) - min(z) >= margin
    area <- sum(diff(times) * (z[-1L] + z[-length(z)]) / 2)
    lag <- (first + last) / 2 - area / diff(range(times))
    label <- if (span <= sqrt(.Machine$double.eps)) {
      "Flat centroid"
    } else if (peak && dip) {
      "Multiple turns"
    } else if (dip) {
      "Dip and recovery"
    } else if (peak) {
      if (delta > margin && last > 0) "Transient increasing" else "Transient"
    } else if (delta < 0) {
      "Decreasing"
    } else if (lag > sqrt(.Machine$double.eps) * span) {
      "Late increasing"
    } else {
      "Sustained increasing"
    }
    data.frame(cluster = i, label = label, peak_time = times[which.max(z)],
               trough_time = times[which.min(z)], net_change_z = unname(delta),
               range_z = span, stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}

# An observation's original peers and its resampled peers define two sets.
# Use the intersection/union after removing the observation itself. Cluster
# numbers can be permuted freely, and splits and merges both lower the score.
.peer_overlap <- function(reference, trial, k) {
  ok <- !is.na(trial)
  scores <- numeric(length(reference))
  if (!any(ok)) return(scores)
  pair <- reference[ok] + as.double(k) * (trial[ok] - 1L)
  occupied <- match(pair, unique(pair))
  shared <- tabulate(occupied)[occupied] - 1L
  total <- tabulate(reference, nbins = k)[reference[ok]] +
    tabulate(trial, nbins = k)[trial[ok]] - 2L - shared
  scores[ok] <- ifelse(total > 0, shared / total, 0)
  scores
}

.standardize <- function(means) {
  z <- t(scale(t(means)))
  list(z = z, valid = is.finite(rowSums(z)))
}

.stability <- function(x, design, index, fits, options) {
  b <- options$resamples
  out <- matrix(0, nrow(index), length(fits))
  fallbacks <- integer(length(fits))
  if (!b) return(list(scores = out + NA_real_, fallbacks = fallbacks))
  x <- x[unique(index$feature_id), , drop = FALSE]
  .with_seed(options$seed, {
    for (r in seq_len(b)) {
      # Resample whole libraries, preserving covariance across features.
      draw <- lapply(design$cells, function(i) i[sample.int(length(i), replace = TRUE)])
      means <- .stack(.cell_means(x, draw), design, index)
      s <- .standardize(means)
      z <- s$z[s$valid, , drop = FALSE]
      trial_seed <- sample.int(.Machine$integer.max, 1L)
      if (nrow(z) <= max(options$k) || nrow(unique(z)) < max(options$k)) {
        stop("Too few distinct varying profiles in resample ", r, " for k = ",
             max(options$k), ". Reduce the largest k.")
      }
      for (j in seq_along(fits)) {
        k <- options$k[j]
        fit <- .fit_method(z, k, trial_seed, options)
        fallbacks[j] <- fallbacks[j] + as.integer(fit$fallback)
        trial <- rep(NA_integer_, nrow(index))
        trial[s$valid] <- fit$cluster
        out[, j] <- out[, j] + .peer_overlap(fits[[j]]$cluster, trial, k)
      }
    }
    list(scores = out / b, fallbacks = fallbacks)
  })
}

# Compute distances to the nearest competitor without allocating an n x n
# distance matrix. A zero margin denotes a tie or a closer competitor.
.distances <- function(z, centers) {
  d <- sweep(-2 * tcrossprod(z, centers), 2L, rowSums(centers^2), "+")
  pmax(d + rowSums(z^2), 0)
}

.separation <- function(d, cluster) {
  own <- cbind(seq_len(nrow(d)), cluster)
  within <- d[own]
  d[own] <- Inf
  other <- d[cbind(seq_len(nrow(d)), max.col(-d, ties.method = "first"))]
  pmax(0, (other - within) / pmax(other, .Machine$double.eps))
}

# Squared Euclidean distance on row z-scores is proportional to 1 - Pearson r.
# Average squared distance to a cluster equals squared distance to its mean
# plus its within-cluster sum of squares per member. Exclude self in a(i).
.silhouette <- function(z, fit) {
  d <- .distances(z, if (is.null(fit$means)) fit$centers else fit$means)
  d <- sweep(d, 2L, fit$withinss / fit$size, "+")
  own <- cbind(seq_len(nrow(d)), fit$cluster)
  size <- fit$size[fit$cluster]
  a <- d[own] * size / pmax(1, size - 1L)
  d[own] <- Inf
  b <- d[cbind(seq_len(nrow(d)), max.col(-d, ties.method = "first"))]
  ifelse(size == 1L | pmax(a, b) == 0, 0, (b - a) / pmax(a, b))
}

.partition <- function(x, design, index, options, cell_means) {
  means <- .stack(cell_means, design, index)
  scaled <- .standardize(means)
  ok <- scaled$valid
  z <- scaled$z[ok, , drop = FALSE]
  if (nrow(z) <= max(options$k) || nrow(unique(z)) < max(options$k)) {
    stop("Too few distinct varying trajectories for the requested k. Reduce k.")
  }
  fits <- lapply(options$k, function(k) {
    .fit_method(z, k, options$seed, options)
  })
  stability <- .stability(x, design, index[ok, , drop = FALSE], fits, options)
  silhouettes <- lapply(fits, function(f) .silhouette(z, f))
  diagnostics <- data.frame(
    k = options$k,
    silhouette = vapply(silhouettes, mean, numeric(1)),
    stability = colMeans(stability$scores),
    algorithm = vapply(fits, function(f) f$algorithm, character(1)),
    iterations = vapply(fits, function(f) f$iter, integer(1)),
    initial_ifault = vapply(fits, function(f) f$initial_ifault, integer(1)),
    fallback = vapply(fits, function(f) f$fallback, logical(1)),
    converged = vapply(fits, function(f) f$converged, logical(1)),
    resample_fallbacks = stability$fallbacks,
    within_ss = vapply(fits, function(f) f$tot.withinss, numeric(1))
  )
  choice <- if (length(fits) == 1L) 1L else which.max(diagnostics[[options$selection]])
  diagnostics$selected <- seq_along(fits) == choice
  fit <- fits[[choice]]
  # Largest cluster first, breaking equal-size ties by original index.
  ord <- order(fit$size, decreasing = TRUE)
  centers <- fit$centers[ord, , drop = FALSE]
  rownames(centers) <- as.character(seq_along(ord))
  summary <- .describe(centers, design$times, options$turn_fraction)
  summary$n <- fit$size[ord]
  index$cluster <- NA_integer_
  index$cluster[ok] <- match(fit$cluster, ord)
  index$label <- "Unassigned"
  index$label[ok] <- summary$label[index$cluster[ok]]
  index$status <- ifelse(ok, "assigned", "constant")
  index$stability <- index$margin <- index$silhouette <- NA_real_
  index$stability[ok] <- stability$scores[, choice]
  index$silhouette[ok] <- silhouettes[[choice]]
  index$margin[ok] <- .separation(.prototype_distances(z, fit$centers, options$method), fit$cluster)
  summary$silhouette <- as.numeric(tapply(index$silhouette, index$cluster, mean))
  summary$stability <- as.numeric(tapply(index$stability, index$cluster, mean))
  rownames(index) <- NULL
  membership <- NULL
  if (!is.null(fit$membership)) {
    membership <- matrix(NA_real_, nrow(index), length(ord), dimnames = list(NULL, rownames(centers)))
    membership[ok, ] <- fit$membership[, ord, drop = FALSE]
  }
  structure(list(assignments = index, clusters = summary, centers = centers, membership = membership,
                 means = means, profiles = scaled$z, times = design$times,
                 diagnostics = diagnostics, settings = options),
            class = "timecourse_patterns")
}

cluster_trajectories <- function(values, samples, k = 10L, resamples = 0L,
                                 seed = 42L, nstart = 25L,
                                 iter_max = if (method == "fuzzy") 500L else 100L,
                                 turn_fraction = 0.25, baseline = "shared",
                                 selection = "silhouette", pilot_size = NULL,
                                 method = "kmeans") {
  design <- .design(values, samples, baseline)
  options <- .check_options(k, resamples, seed, nstart, iter_max, turn_fraction,
                            design, selection, pilot_size, method)
  values <- values[, design$samples$sample, drop = FALSE]
  index <- .all_features(values, design)
  .partition(values, design, index, options, .cell_means(values, design$cells))
}

print.timecourse_patterns <- function(x, ...) {
  cat(sprintf("%d trajectories across %d timepoints\n", nrow(x$assignments), length(x$times)))
  cat(sprintf("%d clusters, %d unassigned, %d replicate resamples\n",
              nrow(x$centers), sum(is.na(x$assignments$cluster)), x$settings$resamples))
  print(x$clusters[, c("cluster", "label", "n", "peak_time", "trough_time",
                       "silhouette", "stability")], row.names = FALSE, ...)
  invisible(x)
}

plot.timecourse_patterns <- function(x, ...) {
  k <- nrow(x$centers)
  cols <- ceiling(sqrt(k))
  old <- graphics::par(mfrow = c(ceiling(k / cols), cols), mar = c(3, 3, 3, 1),
                       mgp = c(1.6, 0.4, 0), tcl = -0.2)
  on.exit(graphics::par(old))
  times <- x$times
  limits <- range(x$profiles, finite = TRUE)
  for (i in seq_len(k)) {
    rows <- which(x$assignments$cluster == i)
    band <- apply(x$profiles[rows, , drop = FALSE], 2L, stats::quantile, probs = c(0.25, 0.75))
    title <- sprintf("%d. %s", i, x$clusters$label[i])
    note <- sprintf("n = %d    silhouette %.2f", length(rows), x$clusters$silhouette[i])
    if (x$settings$resamples > 0) {
      note <- paste(note, sprintf("   stability %.2f", x$clusters$stability[i]))
    }
    graphics::plot(times, x$centers[i, ], type = "n", xlab = "Time",
                   ylab = "Z-score", ylim = limits, xaxt = "n", bty = "l", ...)
    graphics::title(main = title, line = 1.5)
    graphics::mtext(note, side = 3, line = 0.35, cex = 0.62, col = "#42575a")
    graphics::axis(1, at = times)
    graphics::polygon(c(times, rev(times)), c(band[1L, ], rev(band[2L, ])),
                      col = grDevices::adjustcolor("#1b9e77", alpha.f = 0.23), border = NA)
    graphics::abline(h = 0, col = "#aaaaaa", lty = 3)
    graphics::lines(times, x$centers[i, ], type = "o", lwd = 2, pch = 16, col = "#126750")
  }
  invisible(x)
}
