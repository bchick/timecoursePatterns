# Reuse the exact overlapping public subsets from methods.R. Refit on
# held-out measurements, then measure partition agreement by feature ID.
library(timecoursePatterns)
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L, !file.exists(args[2]))
run <- function(dataset, draw) {
  pair <- readRDS(file.path(args[1], paste0(dataset, ".rds")))
  stopifnot(identical(dimnames(pair$train), dimnames(pair$test)))
  set.seed(187 + draw)
  i <- sample.int(nrow(pair$train), min(1000L, nrow(pair$train)))
  ids <- colnames(pair$train)
  samples <- data.frame(sample = ids, time = as.numeric(ids))
  do.call(rbind, lapply(c("kmeans", "medoids", "fuzzy", "rare"), function(method) {
    fit <- function(x, ...) {
      cluster_trajectories(x[i, ], samples, k = 5L, seed = 42L, method = method, ...)
    }
    assess <- function(...) {
      x <- fit(pair$train, ...)
      y <- fit(pair$test, ...)
      cmp <- compare_patterns(x, y)
      stopifnot(cmp$total == length(i), cmp$comparable == length(i))
      data.frame(dataset, draw, method, iter_max = x$settings$iter_max, n = cmp$total,
                 repeat_ari = cmp$adjusted_rand)
    }
    default <- assess()
    # Record how often the initial 100-iteration fuzzy limit was insufficient.
    default$converged_100 <- if (method != "fuzzy") TRUE else tryCatch({
      assess(iter_max = 100L)
      TRUE
    }, error = function(e) {
      if (!grepl("converge", conditionMessage(e))) stop(e)
      FALSE
    })
    default
  }))
}
grid <- expand.grid(dataset = c("fission", "jazD"), draw = 2:11, stringsAsFactors = FALSE)
tab <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) run(grid$dataset[i], grid$draw[i])))
write.table(tab, args[2], row.names = FALSE, sep = "\t", quote = FALSE)
print(aggregate(repeat_ari ~ dataset + method, tab, mean))
