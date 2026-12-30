# Stress test the count gates separately from clustering. Each dataset has
# two arms sharing time zero. The batch effect is balanced within every cell.
library(timecoursePatterns)
cfg <- yaml::read_yaml("config/config.yaml")
gate <- cfg$differential
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) || length(args) > 2L || file.exists(args[1])) {
  stop("Supply a new output TSV path and optionally 'null-followup' or 'direct-check'.")
}
mode <- if (length(args) == 2L) args[2] else "initial"

selection_trial <- function(seed, reps, scenario) {
  set.seed(seed)
  ss <- data.frame(sample = paste0("s", seq_len(5 * reps)),
                   group = rep(c("shared", "A", "A", "B", "B"), each = reps),
                   time = rep(c(0, 1, 2, 1, 2), each = reps),
                   batch = rep(c("x", "y"), 5 * reps / 2))
  n <- 1000L
  base <- runif(n, 40, 500)
  offset <- rnorm(n, sd = 0.3)
  slope <- matrix(0, n, 2, dimnames = list(paste0("g", seq_len(n)), c("A", "B")))
  if (scenario == "mixed") {
    # 200 shared, 100 opposite, 100 A only. Each arm has balanced signs.
    slope[1:400, "A"] <- rep(c(-0.75, 0.75), 200)
    slope[1:200, "B"] <- slope[1:200, "A"]
    slope[201:300, "B"] <- -slope[201:300, "A"]
  }
  counts <- vapply(seq_len(nrow(ss)), function(j) {
    effect <- if (ss$time[j] == 0) 0 else slope[, ss$group[j]] * ss$time[j]
    mu <- base * 2^(effect + offset * (ss$batch[j] == "y"))
    rnbinom(n, mu = mu, size = 1 / (0.08 + 2 / base))
  }, numeric(n))
  dimnames(counts) <- list(rownames(slope), ss$sample)
  test <- test_timecourse(counts, ss, min_mean = cfg$filter$min_mean_counts, batch = "batch")
  tab <- test$statistics
  # Global null runs may have no hits, so evaluate selection before k-means.
  selected <- with(tab, !is.na(padj) & padj < gate$fdr & range >= gate$min_range)
  if (scenario == "mixed") {
    fit <- cluster_dynamic(test, k = 2, fdr = gate$fdr, min_range = gate$min_range)
    stopifnot(identical(selected, fit$statistics$dynamic))
  }
  do.call(rbind, lapply(colnames(slope), function(arm) {
    if (mode == "direct-check") {
      # Reconstruct each model from the original columns without package helpers.
      meta <- ss[ss$group %in% c("shared", arm), ]
      rownames(meta) <- meta$sample
      meta$time <- factor(meta$time)
      meta$batch <- factor(meta$batch)
      rows <- tab[tab$group == arm, ]
      x <- counts[rows$feature_id, meta$sample, drop = FALSE]
      dds <- DESeq2::DESeqDataSetFromMatrix(x, meta, ~ batch + time)
      dds <- DESeq2::DESeq(dds, test = "LRT", reduced = ~ batch, quiet = TRUE)
      direct <- DESeq2::results(dds)
      stopifnot(identical(rownames(direct), rows$feature_id),
                isTRUE(all.equal(direct$padj, rows$padj)))
    }
    truth <- slope[, arm] != 0
    hits <- rownames(slope) %in% tab$feature_id[tab$group == arm & selected]
    data.frame(scenario, seed, reps, arm, tested = sum(tab$group == arm),
               signals = sum(truth), tp = sum(truth & hits), fp = sum(!truth & hits),
               fdp = sum(!truth & hits) / max(1L, sum(hits)))
  }))
}

plan <- expand.grid(trial = seq_len(10), reps = c(2L, 4L), scenario = c("null", "mixed"),
                    stringsAsFactors = FALSE)
plan$seed <- 6100L + seq_len(nrow(plan))
if (mode == "null-followup") {
  plan <- data.frame(seed = 6201:6300, reps = 4L, scenario = "null")
} else if (mode == "direct-check") {
  plan <- data.frame(seed = c(6206L, 6244L, 6263L), reps = 4L, scenario = "null")
} else {
  stopifnot(mode == "initial")
}
trials <- parallel::mclapply(seq_len(nrow(plan)), function(i) {
  message("Dataset ", i, " of ", nrow(plan))
  selection_trial(plan$seed[i], plan$reps[i], plan$scenario[i])
}, mc.cores = as.integer(Sys.getenv("SELECTION_CORES", "1")))
stopifnot(all(vapply(trials, is.data.frame, logical(1))))
results <- do.call(rbind, trials)
write.table(results, args[1], row.names = FALSE, sep = "\t", quote = FALSE)
print(aggregate(cbind(tp, fp, fdp) ~ scenario + reps + arm, results, mean))
