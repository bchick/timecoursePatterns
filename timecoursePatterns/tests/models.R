library(timecoursePatterns)
fails <- function(expr) inherits(try(force(expr), silent = TRUE), "try-error")
set.seed(980)
s <- expand.grid(rep = 1:4, time = c(0, 1, 3), group = c("A", "B"), stringsAsFactors = FALSE)
s$sample <- sprintf("s%02d", seq_len(nrow(s)))
s$batch <- rep(c("X", "Y"), 12)
base <- runif(500, 100, 500)
effect <- rep(c(1, -1, 0), c(50, 50, 400))
counts <- vapply(seq_len(nrow(s)), function(j) {
  mu <- base * 2^(effect * sqrt(s$time[j]) * ifelse(s$group[j] == "A", 1, -1))
  rnbinom(length(mu), mu = mu, size = 1 / (0.04 + 2 / mu))
}, numeric(length(base)))
dimnames(counts) <- list(paste0("id", seq_along(base)), s$sample)
storage.mode(counts) <- "integer"
shared <- subset(s, time != 0 | group == "A")
shared$group[shared$time == 0] <- "shared"
d <- check_design(shared, batch = "batch", mode = "interaction")
stopifnot(d$shared, d$libraries == 20L, all(d$replicates == 4L), d$residual_df == 14L,
          check_design(s, counts[, 24:1])$sample_order == 24:1,
          fails(check_design(s, counts[, -1])), fails(check_design(s, batch = "time")),
          fails(check_design(shared[-(1:3), ], resamples = 1)),
          fails(check_design(subset(s, group == "A"), mode = "interaction")))
if (requireNamespace("DESeq2", quietly = TRUE) && requireNamespace("edgeR", quietly = TRUE)) {
  for (ss in list(s, shared)) {
    x <- counts[, ss$sample]
    a <- test_interaction(x, ss, batch = "batch")
    b <- test_interaction(x, ss[nrow(ss):1, ], batch = "batch", engine = "edgeR")
    stopifnot(identical(a$shared, any(ss$group == "shared")), identical(a$shared, b$shared),
              median(a$statistics$stat[1:100]) > median(a$statistics$stat[-(1:100)]),
              median(b$statistics$stat[1:100]) > median(b$statistics$stat[-(1:100)]))
    meta <- transform(ss, time = factor(time), batch = factor(batch), group = factor(group))
    rownames(meta) <- meta$sample
    meta$cell <- interaction(meta$time, meta$group, drop = TRUE)
    full <- ~ batch + cell
    reduced <- if (a$shared) ~ batch + time else ~ batch + group + time
    dds <- DESeq2::DESeqDataSetFromMatrix(x, meta, full)
    direct <- DESeq2::DESeq(dds, test = "LRT", full = model.matrix(full, meta),
                             reduced = model.matrix(reduced, meta), quiet = TRUE)
    stopifnot(isTRUE(all.equal(DESeq2::results(direct)$stat, a$statistics$stat, tolerance = 1e-5)))
    # Independent contrast basis for the same null space.
    design <- stats::model.matrix(full, meta)
    null <- stats::model.matrix(reduced, meta)
    added <- qr.resid(qr(null), design)
    basis <- svd(added)$u[, seq_len(ncol(design) - ncol(null)), drop = FALSE]
    sf <- b$size_factors[ss$sample]
    y <- edgeR::DGEList(x, lib.size = sf * exp(mean(log(colSums(x) / sf))))
    fit <- edgeR::glmQLFit(y, cbind(null, basis))
    q <- edgeR::glmQLFTest(fit, coef = (ncol(null) + 1):ncol(design))
    stopifnot(isTRUE(all.equal(q$table$F, b$statistics$stat, tolerance = 1e-5)))
  }
  sf <- setNames(rep(c(0.9, 1.1), 12), s$sample)
  obj <- test_timecourse(counts, s, size_factors = rev(sf), engine = "edgeR")
  stopifnot(obj$settings$engine == "edgeR")
  for (arm in c("A", "B")) {
    ss <- subset(s, group == arm)
    x <- counts[, ss$sample]
    y <- edgeR::DGEList(x, lib.size = sf[ss$sample] * exp(mean(log(colSums(x) / sf[ss$sample]))))
    q <- edgeR::glmQLFTest(edgeR::glmQLFit(y, model.matrix(~factor(time), ss)), coef = 2:3)
    observed <- subset(obj$statistics, group == arm)
    stopifnot(isTRUE(all.equal(observed$stat, q$table$F)),
              isTRUE(all.equal(observed$padj, p.adjust(q$table$PValue, "BH"))))
  }
}
