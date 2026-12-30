# Use matched noise and labels, replacing common profiles with outliers in
# the stress condition. No class labels enter initialization or fitting.
library(timecoursePatterns)
out <- commandArgs(TRUE)
stopifnot(length(out) == 1L, !file.exists(out))
shapes <- rbind(0:5, 5:0, c(0, 2, 4, 4, 2, 0), c(4, 2, 0, 0, 2, 4))
n <- 10000L
k <- nrow(shapes)
grid <- expand.grid(rare = c(5L, 25L, 100L), noise = c(0.2, 0.6), draw = 1:10)

farthest <- function(x, seed) {
  z <- t(scale(t(x)))
  set.seed(seed)
  centers <- sample.int(nrow(z), 1)
  dist <- Inf
  for (j in seq_len(k - 1L)) {
    dist <- pmin(dist, rowSums(sweep(z, 2, z[centers[j], ])^2))
    centers <- c(centers, which.max(dist))
  }
  ans <- kmeans(z, centers = z[centers, ], iter.max = 100, algorithm = "Lloyd")
  stopifnot(ans$iter <= 100L, all(ans$size > 0))
  ans
}
one <- function(i) {
  p <- grid[i, ]
  seed <- 81000L + i
  set.seed(seed)
  labels <- c(rep(k, p$rare), rep(1:3, length.out = n - p$rare))
  x <- shapes[labels, ] + matrix(rnorm(n * 6, sd = p$noise), n)
  rownames(x) <- paste0("id", seq_len(n))
  noise <- matrix(rnorm(50 * 6), 50)
  do.call(rbind, lapply(c(0L, 50L), function(outliers) {
    keep <- seq_len(n - outliers)
    if (outliers) x[-keep, ] <- noise
    methods <- list(default = NULL, pilot = 500L, plusplus = n, farthest = NULL)
    do.call(rbind, lapply(names(methods), function(method) {
      run <- function(iter) {
        if (method == "farthest") return(farthest(x, seed))
        tryCatch(fit_trajectories(x, k = k, seed = seed, pilot_size = methods[[method]],
                                  iter_max = iter), error = function(e) {
          if (!grepl("did not converge|No pilot fit converged", conditionMessage(e))) stop(e)
          NULL
        })
      }
      fit <- run(100L)
      retry <- is.null(fit)
      if (retry) fit <- run(500L)
      if (is.null(fit)) stop("Retry failed for ", method, " seed ", seed)
      hits <- tabulate(fit$cluster[labels == k], nbins = k)
      scores <- 2 * hits / (p$rare + fit$size)
      win <- which.max(scores)
      data.frame(p, seed, outliers, method, retry, hits = hits[win], size = fit$size[win],
                 f1 = scores[win], ari = mclust::adjustedRandIndex(labels[keep], fit$cluster[keep]))
    }))
  }))
}
ans <- parallel::mclapply(seq_len(nrow(grid)), one,
                          mc.cores = as.integer(Sys.getenv("RARE_CORES", "1")))
bad <- which(!vapply(ans, is.data.frame, logical(1)))
if (length(bad)) stop("Draw ", bad[1], " failed: ", ans[[bad[1]]])
ans <- do.call(rbind, ans)
stopifnot(nrow(ans) == 8 * nrow(grid), all(is.finite(ans$f1)), all(is.finite(ans$ari)))
write.table(ans, out, row.names = FALSE, sep = "\t", quote = FALSE)
print(aggregate(cbind(f1, ari) ~ rare + outliers + method, ans, mean))
