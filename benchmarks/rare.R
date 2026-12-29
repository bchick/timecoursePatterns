# Rare-class sensitivity to initialization at fixed k. Compare a cluster's
# best F1 against rare membership without assuming any particular cluster ID.
library(timecoursePatterns)
set.seed(1234)
shapes <- rbind(c(0, 1, 2, 3, 4, 5), c(5, 4, 3, 2, 1, 0),
                c(0, 2, 4, 4, 2, 0), c(4, 2, 0, 0, 2, 4))
samples <- data.frame(sample = paste0("s", 1:6), time = 1:6)
n <- 10000L
run <- function(rare) {
  truth <- c(rep(4L, rare), rep(1:3, length.out = n - rare))
  values <- shapes[truth, ] + matrix(rnorm(n * 6, sd = 0.2), nrow = n)
  dimnames(values) <- list(paste0("id", seq_len(n)), samples$sample)
  scores <- expand.grid(seed = 1:10, pilot_size = c(NA_integer_, 500L, 5000L))
  scores$rare <- rare
  scores$f1 <- vapply(seq_len(nrow(scores)), function(j) {
    size <- scores$pilot_size[j]
    fit <- cluster_trajectories(values, samples, k = 4, nstart = 10, seed = scores$seed[j],
                                pilot_size = if (!is.na(size)) size)
    hits <- tabulate(fit$assignments$cluster[truth == 4L], nbins = 4)
    max(2 * hits / (rare + fit$clusters$n))
  }, numeric(1))
  scores
}
tab <- do.call(rbind, lapply(c(5, 25, 100), run))
dir.create("results_package", showWarnings = FALSE)
write.table(tab, "results_package/rare.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
tab$pilot_size[is.na(tab$pilot_size)] <- n
print(aggregate(f1 ~ rare + pilot_size, tab, function(z) c(min = min(z), mean = mean(z))))
