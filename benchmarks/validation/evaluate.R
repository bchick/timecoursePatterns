# Run after compare.R with pooled tcp replicates. Emit one TSV row per run.
library(timecoursePatterns)
source("benchmarks/lib/integrity.R")
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L) stop("Usage: evaluate.R MATCHED_ROWS K_LIST RUN_DIR [...]")
matched_rows <- as.integer(args[1])
ks <- as.integer(strsplit(args[2], ",", fixed = TRUE)[[1]])

evaluate <- function(path) {
  run <- validate_run(path)
  fit <- run$fit
  opt <- fit$settings
  a <- fit$assignments
  stopifnot(length(opt$k) == 1L, is.null(opt$pilot_size), length(unique(a$group)) == 1L)
  reps <- read.delim(file.path(path, "benchmark", "runs.tsv"))
  reps <- subset(reps, scope == "pooled" & method == "tcp")
  b <- read.delim(file.path(path, "benchmark", "assignments.tsv"), colClasses = "character",
                  na.strings = character())
  b <- subset(b, scope == "pooled")
  stopifnot(!anyDuplicated(b$feature_id), setequal(a$feature_id, b$feature_id),
            all(reps$seed == opt$seed + reps$run - 1L), all(reps$requested_k == opt$k),
            all(reps$pilot_mode == "full"), all(reps$coverage == 1))
  b <- b[match(a$feature_id, b$feature_id), ]
  labs <- b[paste0("tcp_", reps$run)]
  stopifnot(identical(b$group, a$group), identical(as.integer(labs[[1]]), a$cluster))
  ari <- combn(seq_along(labs), 2, function(i) {
    mclust::adjustedRandIndex(labs[[i[1]]], labs[[i[2]]])
  })
  # Use exactly the same rows in both fresh fits, without using cluster labels.
  set.seed(opt$seed)
  idx <- sample(which(a$status == "assigned"), min(matched_rows, sum(a$status == "assigned")))
  z <- fit$profiles[idx, , drop = FALSE]
  means <- fit$means[idx, , drop = FALSE]
  rownames(means) <- a$feature_id[idx]
  tcp <- fit_trajectories(means, opt$k, opt$seed, opt$nstart, opt$iter_max)
  ward <- cutree(hclust(dist(z), method = "ward.D2"), k = opt$k)
  auto <- cluster_dynamic(run$test, k = ks, fdr = opt$fdr, min_range = opt$min_range,
                          seed = opt$seed, nstart = opt$nstart, iter_max = opt$iter_max)
  stopifnot(identical(a$feature_id, auto$assignments$feature_id),
            all(auto$diagnostics$converged), fit$diagnostics$converged)
  d <- auto$diagnostics
  res <- scan(paste0(path, ".time"), quiet = TRUE)
  stopifnot(length(res) == 2L)
  data.frame(dataset = basename(path), samples = nrow(run$test$design$samples),
             input = nrow(run$test$values) + length(run$test$filtered_ids),
             tested = nrow(fit$statistics), selected = nrow(a), assigned = sum(!is.na(a$cluster)),
             silhouette = fit$diagnostics$silhouette, stability = fit$diagnostics$stability,
             min_seed_ari = min(ari), median_seed_ari = median(ari),
             matched_n = nrow(z), ward_ari = mclust::adjustedRandIndex(tcp$cluster, ward),
             auto_k = d$k[d$selected], auto_silhouette = d$silhouette[d$selected],
             fixed_fallback = fit$diagnostics$fallback, draw_retries = fit$diagnostics$resample_fallbacks,
             auto_retries = sum(d$fallback), benchmark_warnings = sum(reps$n_warnings),
             median_fit_s = median(reps$elapsed_s), total_s = res[1], rss_mib = res[2] / 1024)
}
write.table(do.call(rbind, lapply(args[-(1:2)], evaluate)), stdout(), sep = "\t",
            row.names = FALSE, quote = FALSE)
