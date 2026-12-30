# Post hoc sensitivity analysis. No interaction tests or biological truth.
library(timecoursePatterns)
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L, !file.exists(args))
cfg <- yaml::read_yaml("config/config.yaml")
data("fission", package = "fission")
x <- SummarizedExperiment::assay(fission)
m <- as.data.frame(SummarizedExperiment::colData(fission))
s <- data.frame(sample = rownames(m), group = as.character(m$strain),
                time = as.numeric(as.character(m$minute)), replicate = as.character(m$replicate))
stopifnot(identical(s$sample, colnames(x)), all(with(s, table(group, time, replicate)) == 1))
fold <- function(id) {
  train <- s[s$replicate != id, ]
  held <- s[s$replicate == id, ]
  test <- test_timecourse(x[, train$sample], train, min_mean = cfg$filter$min_mean_counts)
  alt <- test_timecourse(x[, train$sample], train, min_mean = cfg$filter$min_mean_counts,
                         engine = "edgeR")
  stopifnot(identical(test$values, alt$values),
            identical(test$statistics[c("feature_id", "group", "range")],
                      alt$statistics[c("feature_id", "group", "range")]))
  for (arm in unique(train$group)) {
    ss <- subset(train, group == arm)
    ii <- test$statistics$group == arm
    y <- x[test$statistics$feature_id[ii], ss$sample, drop = FALSE]
    sf <- test$size_factors$arms[[arm]][ss$sample]
    d <- edgeR::DGEList(y, lib.size = sf * exp(mean(log(colSums(y) / sf))))
    model <- model.matrix(~ factor(time), ss)
    q <- edgeR::glmQLFTest(edgeR::glmQLFit(d, model), coef = 2:ncol(model))$table
    stopifnot(identical(rownames(q), rownames(y)))
    # Verify the public interface against the original independent QL calculation.
    stopifnot(isTRUE(all.equal(alt$statistics$stat[ii], q$F)),
              isTRUE(all.equal(alt$statistics$pvalue[ii], q$PValue)),
              isTRUE(all.equal(alt$statistics$padj[ii], p.adjust(q$PValue, "BH"))))
  }
  fit <- function(obj) cluster_dynamic(obj, k = 5, seed = 42, fdr = cfg$differential$fdr,
                                      min_range = cfg$differential$min_range)
  a <- fit(test)
  b <- fit(alt)
  v <- x[, held$sample]
  v <- v[rowMeans(v) >= cfg$filter$min_mean_counts & rowSums(v) > 0, ]
  dds <- DESeq2::DESeqDataSetFromMatrix(v, data.frame(row.names = colnames(v)), ~ 1)
  val <- SummarizedExperiment::assay(DESeq2::varianceStabilizingTransformation(dds, blind = TRUE))
  paired <- function(f) {
    pred <- predict(f, val, held)
    merge(f$assignments, pred, by = c("feature_id", "group"), all.x = TRUE,
          suffixes = c("_train", "_held"))
  }
  A <- paired(a)
  B <- paired(b)
  do.call(rbind, lapply(unique(s$group), function(g) {
    ar <- subset(A, group == g)
    br <- subset(B, group == g)
    common <- merge(ar, br, by = "feature_id")
    same <- function(tab) tab$cluster_train == tab$cluster_held
    data.frame(held = id, arm = g, lrt = nrow(ar), qlf = nrow(br), overlap = nrow(common),
               ari = mclust::adjustedRandIndex(common$cluster_train.x, common$cluster_train.y),
               lrt_projectable = sum(!is.na(same(ar))), lrt_retained = sum(same(ar), na.rm = TRUE),
               qlf_projectable = sum(!is.na(same(br))), qlf_retained = sum(same(br), na.rm = TRUE))
  }))
}
results <- do.call(rbind, lapply(sort(unique(s$replicate)), fold))
print(results)
write.table(results, args, sep = "\t", row.names = FALSE, quote = FALSE)
