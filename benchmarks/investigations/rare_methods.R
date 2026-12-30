# Fresh draws. Choose the rejection radius without labels on training rows.
# Measure transfer to an independent observation of the same planted shapes.
library(timecoursePatterns)
out <- commandArgs(TRUE)
stopifnot(length(out) == 1L, !file.exists(out))
s <- data.frame(sample = paste0("s", 1:6), time = 1:6)
grid <- expand.grid(rare = c(5L, 25L, 100L), shape = c("dip", "pulse"),
                    noise = c(0.2, 0.6), draw = 1:10, stringsAsFactors = FALSE)
one <- function(i) {
  p <- grid[i, ]
  seed <- 97000L + i
  set.seed(seed)
  n <- 10000L
  rare <- if (p$shape == "dip") c(4, 2, 0, 0, 2, 4) else c(0, 5, 1, 0, 0, 0)
  shapes <- rbind(0:5, 5:0, c(0, 2, 4, 4, 2, 0), rare)
  truth <- c(rep(4L, p$rare), rep(1:3, length.out = n - p$rare))
  sample_set <- function() {
    x <- shapes[truth, ] + matrix(rnorm(n * 6, sd = p$noise), n)
    dimnames(x) <- list(paste0("id", 1:n), s$sample)
    x
  }
  train <- sample_set()
  test <- sample_set()
  train_noise <- matrix(rnorm(300), 50)
  test_noise <- matrix(rnorm(300), 50)
  do.call(rbind, lapply(c(0L, 50L), function(outliers) {
    keep <- seq_len(n - outliers)
    if (outliers) {
      train[-keep, ] <- train_noise
      test[-keep, ] <- test_noise
    }
    do.call(rbind, lapply(c("kmeans", "rare"), function(method) {
      fit <- cluster_trajectories(train, s, k = 4L, method = method, seed = seed)
      radius <- grDevices::boxplot.stats(predict(fit, train, s)$distance)$stats[5]
      do.call(rbind, lapply(c(FALSE, TRUE), function(reject) {
        pred <- predict(fit, test, s, max_distance = if (reject) radius)
        cl <- pred$cluster
        hits <- tabulate(cl[truth == 4L], 4)
        sizes <- tabulate(cl, 4)
        f1 <- 2 * hits / (p$rare + sizes)
        best <- which.max(f1)
        assigned <- keep[!is.na(cl[keep])]
        data.frame(p, seed, outliers, method, reject, radius, size = sizes[best],
                   hits = hits[best], f1 = f1[best], coverage = length(assigned) / length(keep),
                   rejected_noise = sum(is.na(cl[-keep])),
                   ari = mclust::adjustedRandIndex(truth[assigned], cl[assigned]))
      }))
    }))
  }))
}
res <- parallel::mclapply(seq_len(nrow(grid)), one,
                          mc.cores = as.integer(Sys.getenv("RARE_CORES", "1")))
bad <- which(!vapply(res, is.data.frame, logical(1)))
if (length(bad)) stop("Failed draw ", bad[1], " ", res[[bad[1]]])
tab <- do.call(rbind, res)
write.table(tab, out, row.names = FALSE, sep = "\t", quote = FALSE)
print(aggregate(cbind(f1, coverage, ari) ~ method + reject + rare, tab, mean))
