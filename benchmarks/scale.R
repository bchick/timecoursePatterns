# A clustering-only scaling check with independent Gaussian noise.
# Compare full starts and a 5,000-row pilot. Both refine all profiles.
library(timecoursePatterns)
set.seed(2026)
n <- c(1000L, 10000L, 50000L, 100000L)
days <- c(0, 1, 2, 4, 7, 14)
ss <- data.frame(sample = paste0("s", 1:18), time = rep(days, each = 3))
prototypes <- matrix(rnorm(10 * length(days)), 10)
run_one <- function(size) {
  signal <- prototypes[sample.int(10, size, replace = TRUE), match(ss$time, days)]
  x <- signal + matrix(rnorm(length(signal), sd = 0.25), nrow(signal))
  dimnames(x) <- list(paste0("id", seq_len(size)), ss$sample)
  run <- function(pilot) {
    t <- system.time(fit <- cluster_trajectories(x, ss, k = 10, nstart = 25, pilot_size = pilot))
    stopifnot(sum(fit$clusters$n) == size, all(is.finite(fit$assignments$silhouette)))
    data.frame(n = size, starts = if (is.null(pilot)) "full" else "pilot",
               elapsed_s = t[["elapsed"]], silhouette = fit$diagnostics$silhouette,
               within_ss = fit$diagnostics$within_ss)
  }
  rbind(run(NULL), run(5000L))
}
tab <- do.call(rbind, lapply(n, run_one))
dir.create("results_package", showWarnings = FALSE)
write.table(tab, "results_package/scale.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
print(tab)
