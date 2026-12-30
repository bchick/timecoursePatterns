# Squared distances and fuzzifier 2 give inverse-distance weights. Scale
# before normalizing to avoid overflow. Exact ties share all the weight.
.membership <- function(d) {
  smallest <- d[cbind(seq_len(nrow(d)), max.col(-d, ties.method = "first"))]
  w <- smallest / pmax(d, .Machine$double.xmin)
  w[smallest == 0, ] <- d[smallest == 0, , drop = FALSE] == 0
  w / rowSums(w)
}

.fuzzy <- function(z, k, nstart, iter_max) {
  best <- Inf
  winner <- NULL
  for (s in seq_len(nstart)) {
    centers <- .spread_seeds(z, k)
    for (iter in seq_len(iter_max)) {
      w <- .membership(.distances(z, centers))^2
      if (any(colSums(w) == 0)) break
      next_centers <- crossprod(w, z) / colSums(w)
      change <- max(abs(next_centers - centers))
      centers <- next_centers
      if (change <= sqrt(.Machine$double.eps)) {
        d <- .distances(z, centers)
        u <- .membership(d)
        objective <- sum(u^2 * d)
        cl <- max.col(u, ties.method = "first")
        if (objective < best && all(tabulate(cl, k) > 0)) {
          best <- objective
          winner <- list(cluster = cl, centers = centers, membership = u,
                         iter = iter, algorithm = "Fuzzy c-means")
        }
        break
      }
    }
  }
  if (is.null(winner)) stop("No fuzzy fit converged with all clusters occupied. Increase iter_max or reduce k.")
  winner
}

# Coordinate medians minimize absolute distance. Keep assignments, margins
# and projections on this same metric. Return squared distances throughout.
.prototype_distances <- function(z, centers, method) {
  if (!identical(method, "rare")) return(.distances(z, centers))
  out <- matrix(0, nrow(z), nrow(centers))
  for (j in seq_len(nrow(centers))) {
    out[, j] <- rowSums(abs(sweep(z, 2L, centers[j, ])))^2
  }
  out
}

# Experimental farthest-first k-medians.
.rare_fit <- function(z, k, iter_max) {
  ids <- sample.int(nrow(z), 1L)
  nearest <- Inf
  for (j in seq_len(k - 1L)) {
    nearest <- pmin(nearest, rowSums(abs(sweep(z, 2L, z[ids[j], ]))))
    ids <- c(ids, which.max(nearest))
  }
  centers <- z[ids, , drop = FALSE]
  cl <- NULL
  for (iter in seq_len(iter_max)) {
    next_cl <- max.col(-.prototype_distances(z, centers, "rare"), ties.method = "first")
    if (identical(next_cl, cl)) {
      return(list(cluster = cl, centers = centers, iter = iter, algorithm = "Farthest-first median"))
    }
    if (any(tabulate(next_cl, k) == 0)) stop("Empty rare cluster. Reduce k.")
    cl <- next_cl
    for (i in seq_len(k)) {
      centers[i, ] <- apply(z[cl == i, , drop = FALSE], 2L, stats::median)
    }
  }
  stop("Rare fit did not converge. Increase iter_max or reduce k.")
}

.fit_method <- function(z, k, seed, options) {
  if (options$method == "kmeans") {
    return(fit_profile_kmeans(z, k, seed, options$nstart, options$iter_max, options$pilot_size))
  }
  fit <- .with_seed(seed, switch(options$method,
    medoids = {
      if (!requireNamespace("cluster", quietly = TRUE)) stop("Install cluster for medoid fits.")
      pam <- cluster::pam(z, k, keep.diss = FALSE, keep.data = FALSE)
      list(cluster = unname(pam$clustering), centers = z[pam$id.med, , drop = FALSE],
           iter = NA_integer_, algorithm = "PAM")
    },
    fuzzy = .fuzzy(z, k, options$nstart, options$iter_max),
    rare = .rare_fit(z, k, options$iter_max)
  ))
  # The exact silhouette identity uses arithmetic means of hard groups,
  # even when the fitted prototypes are medoids or fuzzy centers.
  fit$size <- tabulate(fit$cluster, k)
  if (any(fit$size == 0L)) stop("Empty cluster. Reduce k.")
  fit$means <- rowsum(z, fit$cluster) / fit$size
  residual <- z - fit$means[fit$cluster, , drop = FALSE]
  fit$withinss <- as.numeric(rowsum(rowSums(residual^2), fit$cluster))
  fit$tot.withinss <- sum(fit$withinss)
  fit$converged <- TRUE
  fit$fallback <- FALSE
  fit$initial_ifault <- NA_integer_
  fit
}
