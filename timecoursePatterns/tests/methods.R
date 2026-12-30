library(timecoursePatterns)
ss <- data.frame(sample = paste0("s", 1:8), time = rep(0:3, each = 2))
set.seed(03)
x <- rbind(matrix(rep(c(0, 1, 2, 4), each = 12), 12),
           matrix(rep(c(4, 2, 1, 0), each = 12), 12),
           matrix(rep(c(1, 3, 1, 0), each = 12), 12))
x <- x[, rep(1:4, each = 2)] + matrix(rnorm(36 * 8, sd = 0.18), 36)
x <- rbind(x, rep(2, 8))
dimnames(x) <- list(paste0("g", seq_len(nrow(x))), ss$sample)
for (method in c("kmeans", "medoids", "rare", "fuzzy")) {
  if (method == "medoids" && !requireNamespace("cluster", quietly = TRUE)) next
  rng <- .Random.seed
  obj <- cluster_trajectories(x, ss, k = 2:3, resamples = 3, nstart = 4, method = method)
  stopifnot(identical(rng, .Random.seed), all(obj$diagnostics$converged),
            obj$settings$iter_max == (if (method == "fuzzy") 500L else 100L),
            all(obj$clusters$n == 12L), nrow(obj$centers) == 3L)
  p <- predict(obj, x, ss)
  stopifnot(identical(p$cluster, obj$assignments$cluster), all(p$status[37] == "constant"))
  if (method == "fuzzy") {
    stopifnot(all(abs(rowSums(obj$membership[1:36, ]) - 1) < 1e-10),
              all(is.na(obj$membership[37, ])),
              isTRUE(all.equal(attr(p, "membership"), obj$membership)))
  }
  if (requireNamespace("cluster", quietly = TRUE)) {
    expected <- cluster::silhouette(obj$assignments$cluster[1:36],
                                   as.dist(1 - cor(t(obj$profiles[1:36, ]))))
    stopifnot(max(abs(expected[, 3] - obj$assignments$silhouette[1:36])) < 1e-8)
  }
  rejected <- predict(obj, x, ss, max_distance = 0, min_margin = 1)
  stopifnot(any(rejected$status == "rejected"), is.na(rejected$cluster[37]),
            all(is.na(rejected$cluster[rejected$status == "rejected"])))
}
stopifnot(inherits(try(predict(obj, x, ss, min_margin = 2), silent = TRUE), "try-error"))
