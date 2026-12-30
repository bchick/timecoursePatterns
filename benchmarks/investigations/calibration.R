# Compare temporal tests on identical rows and the same transformed range gate.
library(timecoursePatterns)
stopifnot(requireNamespace("edgeR"), requireNamespace("DESeq2"))
cfg <- yaml::read_yaml("config/config.yaml")
out <- commandArgs(TRUE)
stopifnot(length(out) == 1L, !file.exists(out))
grid <- expand.grid(reps = c(2L, 4L), times = c(3L, 5L), dispersion = c(0.02, 0.16),
                    batch = c(FALSE, TRUE), trial = seq_len(17))
grid$scenario <- rep(c(rep("null", 12), rep("mixed", 5)), each = 16)
grid$seed <- 72000L + seq_len(nrow(grid))

one <- function(i) {
  p <- grid[i, ]
  set.seed(p$seed)
  n <- 1000L
  m <- p$reps * p$times
  s <- data.frame(sample = sprintf("s%02d", seq_len(m)),
                  time = rep(seq_len(p$times) - 1, each = p$reps),
                  batch = factor(rep(c("x", "y"), m / 2)))
  base <- runif(n, 40, 500)
  phi <- p$dispersion + 2 / base
  shifts <- rnorm(n, sd = 0.3) * p$batch
  slope <- numeric(n)
  if (p$scenario == "mixed") slope[1:300] <- rep(c(-1.5, 1.5), 150)
  offset <- outer(shifts, s$batch == "y")
  mu <- base * 2^(offset + outer(slope, s$time / max(s$time)))
  x <- matrix(rnbinom(n * m, mu = mu, size = 1 / phi), n,
              dimnames = list(paste0("g", seq_len(n)), s$sample))
  obj <- test_timecourse(x, s, min_mean = cfg$filter$min_mean_counts,
                         batch = if (p$batch) "batch")
  tab <- obj$statistics
  idx <- match(tab$feature_id, rownames(x))
  stopifnot(!anyNA(idx), !anyDuplicated(idx))
  x <- x[idx, , drop = FALSE]
  sf <- obj$size_factors$arms[[1]][s$sample]
  stopifnot(all(is.finite(sf)))
  s$time <- factor(s$time)
  design <- model.matrix(if (p$batch) ~ batch + time else ~ time, s)
  coef <- grep("^time", colnames(design))
  # edgeR needs library sizes on the count scale. Retain DESeq2 relative offsets.
  y <- edgeR::DGEList(x, lib.size = sf * exp(mean(log(colSums(x) / sf))))
  qfit <- edgeR::glmQLFit(y, design)
  q <- edgeR::glmQLFTest(qfit, coef = coef)$table$PValue
  # Diagnostic only. Give the likelihood ratio test the true gene dispersions
  # and library offsets. The batch coefficient is fitted in both models.
  oracle <- edgeR::glmFit(x, design, dispersion = phi[idx], offset = matrix(0, nrow(x), m),
                          prior.count = 0)
  lrt <- edgeR::glmLRT(oracle, coef = coef)$table$PValue
  methods <- list(package = tab$padj, deseq_bh = p.adjust(tab$pvalue, "BH"),
                  known_lrt = p.adjust(lrt, "BH"), qlf = p.adjust(q, "BH"))
  signal <- slope[idx] != 0
  do.call(rbind, lapply(names(methods), function(method) {
    padj <- methods[[method]]
    stopifnot(length(padj) == nrow(tab))
    pass <- !is.na(padj) & padj < cfg$differential$fdr
    selected <- pass & tab$range >= cfg$differential$min_range
    tp <- sum(signal & selected)
    fp <- sum(!signal & selected)
    data.frame(p, method, tested = nrow(tab), available = sum(!is.na(padj)),
               signals = sum(slope != 0), before_range = sum(pass), tp, fp,
               fdp = fp / max(1, tp + fp))
  }))
}
# Keep failed trials visible and avoid presenting a partial run as complete.
trials <- parallel::mclapply(seq_len(nrow(grid)), function(i) {
  message("Trial ", i)
  one(i)
}, mc.cores = as.integer(Sys.getenv("CALIBRATION_CORES", "1")))
bad <- which(!vapply(trials, is.data.frame, logical(1)))
if (length(bad)) stop("Trial ", bad[1], " failed: ", trials[[bad[1]]])
res <- do.call(rbind, trials)
stopifnot(nrow(res) == nrow(grid) * 4, !anyDuplicated(res[c("seed", "method")]))
write.table(res, out, sep = "\t", quote = FALSE, row.names = FALSE)
print(aggregate(cbind(tp, fp, fdp) ~ method + scenario, res, mean))
