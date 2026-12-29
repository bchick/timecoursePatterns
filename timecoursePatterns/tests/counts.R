library(timecoursePatterns)

if (requireNamespace("DESeq2", quietly = TRUE)) {
  set.seed(55)
  ss <- data.frame(sample = sprintf("%03d", 1:15),
                   group = rep(c("shared", "A", "A", "B", "B"), each = 3),
                   time = rep(c(0, 1, 4, 1, 4), each = 3), batch = rep(letters[1:3], 5))
  sf <- setNames(rep(c(0.8, 1, 1.25), 5), ss$sample)
  n <- 500
  base <- runif(n, 80, 500)
  slope <- rep(c(1, -1, 0), c(50, 50, 400))
  counts <- vapply(seq_len(nrow(ss)), function(j) {
    mu <- base * sf[j] * 2^(slope * sqrt(ss$time[j]))
    rnbinom(n, mu = mu, size = 1 / (0.04 + 2 / mu))
  }, numeric(n))
  dimnames(counts) <- list(sprintf("%05d", seq_len(n)), ss$sample)
  counts[n, ] <- 0
  batch <- if (requireNamespace("limma", quietly = TRUE)) "batch"
  test <- test_timecourse(counts[, 15:1], ss, batch = batch, size_factors = rev(sf))
  stopifnot(identical(colnames(test$values), ss$sample), test$filtered_ids == "00500",
            nrow(test$statistics) == 998, all(test$size_factors$transform == sf),
            test$settings$transform == "varianceStabilizingTransformation")
  for (f in test$size_factors$arms) stopifnot(length(f) == 9, all(f == sf[names(f)]))
  # Reorder metadata independently of both the libraries and named factors.
  shuffled <- test_timecourse(counts, ss[15:1, ], batch = batch, size_factors = sf)
  stopifnot(isTRUE(all.equal(shuffled$statistics, test$statistics)),
            isTRUE(all.equal(shuffled$values[, ss$sample], test$values)),
            identical(cluster_dynamic(shuffled, k = 2)$assignments$cluster,
                      cluster_dynamic(test, k = 2)$assignments$cluster))
  fit <- cluster_dynamic(test, k = 2)
  a <- fit$assignments
  truth <- slope[as.integer(a$feature_id)]
  stopifnot(sum(truth == 1) > 90, sum(truth == -1) > 90,
            all(a$label[truth == -1] == "Decreasing"),
            all(grepl("increasing", a$label[truth == 1])),
            sum(fit$statistics$dynamic) == nrow(a))
  # Change only the gate input for one arm. A one-arm hit is still visible.
  test$statistics$padj[test$statistics$group == "A"] <- NA_real_
  cmp <- compare_arms(cluster_dynamic(test, k = 2), "A", "B")
  stopifnot(nrow(cmp) > 0, all(cmp$status_a == "not_selected"),
            all(is.na(cmp$same_cluster)), all(is.na(cmp$profile_rms)))
}
