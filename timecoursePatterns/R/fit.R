# Shared by the package and the Snakemake cluster rule. Only base R and
# stats are required here. Never change a caller's random-number stream.
.with_seed <- function(seed, expr) {
  old <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (is.null(old)) rm(".Random.seed", envir = .GlobalEnv)
    else assign(".Random.seed", old, envir = .GlobalEnv)
  })
  set.seed(seed)
  force(expr)
}

.whole <- function(x, name, minimum = 1L) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x != floor(x) || x < minimum || x > .Machine$integer.max) {
    stop(name, " must be an integer >= ", minimum, ".", call. = FALSE)
  }
  as.integer(x)
}

.check_matrix <- function(x) {
  if (!is.matrix(x) || !is.numeric(x) || ncol(x) < 3L || !nrow(x) ||
      is.null(rownames(x)) || anyDuplicated(rownames(x)) ||
      anyNA(rownames(x)) || any(!nzchar(rownames(x))) || any(!is.finite(x))) {
    stop("Supply a finite numeric matrix with unique feature IDs and at least three columns.")
  }
}

fit_trajectories <- function(means, k, seed, nstart = 25L, iter_max = 100L,
                             pilot_size = NULL) {
  .check_matrix(means)
  profiles <- t(scale(t(means)))
  if (any(!is.finite(profiles))) stop("Remove constant trajectories before fitting.")
  fit_profile_kmeans(profiles, k, seed, nstart, iter_max, pilot_size)
}

# Draw k-means++ seeds with probability proportional to squared distance
# from the nearest center. Direct differences keep repeated rows at zero.
.spread_seeds <- function(x, k) {
  ids <- integer(k)
  ids[1L] <- sample.int(nrow(x), 1L)
  nearest <- rep(Inf, nrow(x))
  for (j in 2:k) {
    delta <- sweep(x, 2L, x[ids[j - 1L], ], "-")
    nearest <- pmin(nearest, rowSums(delta^2))
    ids[j] <- sample.int(nrow(x), 1L, prob = nearest)
  }
  x[ids, , drop = FALSE]
}

.pilot_centers <- function(x, k, pilot_size, nstart, iter_max) {
  pilot <- x[sample.int(nrow(x), min(nrow(x), pilot_size)), , drop = FALSE]
  if (nrow(unique(pilot)) < k) {
    stop("Too few distinct profiles in the pilot. Increase pilot_size or use NULL.")
  }
  best <- Inf
  winner <- NULL
  for (j in seq_len(nstart)) {
    fit <- stats::kmeans(pilot, centers = .spread_seeds(pilot, k), iter.max = iter_max)
    if (fit$ifault == 0L && fit$tot.withinss < best) {
      winner <- fit$centers
      best <- fit$tot.withinss
    }
  }
  if (is.null(winner)) stop("No pilot fit converged. Increase iter_max or use pilot_size = NULL.")
  winner
}

fit_profile_kmeans <- function(profiles, k, seed, nstart, iter_max, pilot_size = NULL) {
  k <- .whole(k, "k", 2L)
  nstart <- .whole(nstart, "nstart")
  iter_max <- .whole(iter_max, "iter_max")
  seed <- .whole(seed, "seed", 0L)
  if (k >= nrow(profiles)) stop("k must be smaller than the number of varying trajectories.")
  .with_seed(seed, {
    if (!is.null(pilot_size)) {
      pilot_size <- .whole(pilot_size, "pilot_size", k + 1L)
      centers <- .pilot_centers(profiles, k, pilot_size, nstart, iter_max)
      fit <- stats::kmeans(profiles, centers = centers, algorithm = "Lloyd", iter.max = iter_max)
    } else {
      fit <- stats::kmeans(profiles, centers = k, nstart = nstart, iter.max = iter_max)
    }
    # Hartigan-Wong can exhaust its transfer steps on nearly coincident rows.
    # Refine a failed winning fit rather than returning a nonconverged partition.
    initial_ifault <- if (is.null(pilot_size)) fit$ifault else NA_integer_
    fallback <- is.null(pilot_size) && initial_ifault != 0L
    if (fallback) {
      fit <- stats::kmeans(profiles, centers = fit$centers, algorithm = "Lloyd",
                           iter.max = iter_max)
    }
    # Lloyd leaves ifault NULL on success. Preserve the winning start's
    # original code separately so a successful retry remains visible.
    fit$initial_ifault <- initial_ifault
    fit$fallback <- fallback
    fit$algorithm <- if (fallback || !is.null(pilot_size)) "Lloyd" else "Hartigan-Wong"
    fit$converged <- fit$iter <= iter_max && all(fit$size > 0L) &&
      (is.null(fit$ifault) || fit$ifault == 0L)
    if (!fit$converged) {
      stop("Clustering did not converge. Reduce k or increase iter_max.")
    }
    fit
  })
}
