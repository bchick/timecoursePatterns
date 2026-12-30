.nonnegative <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 0) {
    stop(name, " must be a finite nonnegative number.")
  }
}

.check_model <- function(formula, data, arm) {
  mm <- stats::model.matrix(formula, data)
  if (qr(mm)$rank < ncol(mm)) stop("Time and batch are confounded in arm ", arm, ".")
  if (nrow(mm) <= ncol(mm)) {
    stop("Arm ", arm, " needs replication to estimate dispersion with this design.")
  }
}

.count_design <- function(design, batch) {
  ss <- design$samples
  adjust <- !is.null(batch)
  if (adjust) {
    if (!is.character(batch) || length(batch) != 1L || !batch %in% names(ss)) {
      stop("batch must name a column in samples.")
    }
    b <- factor(ss[[batch]])
    if (anyNA(b) || any(!nzchar(levels(b))) || nlevels(b) < 2L) {
      stop("Supply complete batch labels with at least two levels.")
    }
    # Preserve the mean of every observed arm/time combination, including
    # one shared baseline cell. A main effect of time alone is insufficient.
    cells <- stats::model.matrix(~ 0 + cell, data.frame(cell = design$cell))
    joint <- cbind(cells, stats::model.matrix(~ b)[, -1L, drop = FALSE])
    if (qr(joint)$rank < ncol(joint)) stop("Batch is confounded with group and time.")
  }
  models <- lapply(names(design$grid), function(arm) {
    ids <- unlist(design$cells[design$grid[[arm]]], use.names = FALSE)
    cd <- data.frame(time = factor(ss$time[ids], levels = design$times),
                     row.names = ss$sample[ids])
    # A constant batch in one arm contributes no term in that arm.
    use_batch <- adjust && length(unique(b[ids])) > 1L
    if (use_batch) cd$batch <- droplevels(b[ids])
    full <- if (use_batch) ~ batch + time else ~ time
    reduced <- if (use_batch) ~ batch else ~ 1
    .check_model(full, cd, arm)
    list(data = cd, full = full, reduced = reduced)
  })
  names(models) <- names(design$grid)
  list(models = models, batch = if (adjust) b, preserve = if (adjust) cells)
}

.new_dds <- function(counts, data, formula, factors) {
  dds <- DESeq2::DESeqDataSetFromMatrix(counts, data, design = formula)
  if (!is.null(factors)) DESeq2::sizeFactors(dds) <- unname(factors[colnames(counts)])
  dds
}

.check_counts <- function(counts, size_factors) {
  if (any(counts < 0 | counts > .Machine$integer.max | counts != floor(counts))) {
    stop("DESeq2 needs nonnegative integer counts. Use cluster_trajectories for values.")
  }
  if (!is.null(size_factors) &&
      (!is.numeric(size_factors) || anyDuplicated(names(size_factors)) ||
       !setequal(names(size_factors), colnames(counts)) ||
       any(!is.finite(size_factors) | size_factors <= 0))) {
    stop("size_factors must contain one positive finite value named for each sample.")
  }
}

test_timecourse <- function(counts, samples, min_mean = 10, size_factors = NULL,
                            batch = NULL, baseline = "shared", engine = "DESeq2") {
  design <- .design(counts, samples, baseline)
  .nonnegative(min_mean, "min_mean")
  .check_counts(counts, size_factors)
  models <- .count_design(design, batch)
  engine <- .engine(engine)
  if (!is.null(batch) && !requireNamespace("limma", quietly = TRUE)) {
    stop("Install limma to adjust transformed values for batch.")
  }

  ss <- design$samples
  keep <- rowMeans(counts) >= min_mean & rowSums(counts) > 0
  if (!any(keep)) stop("No features passed the count prefilter.")
  counts <- counts[keep, ss$sample, drop = FALSE]
  storage.mode(counts) <- "integer"
  dds <- .new_dds(counts, data.frame(row.names = ss$sample), ~ 1, size_factors)
  if (is.null(size_factors)) dds <- DESeq2::estimateSizeFactors(dds)
  # The fast transform requires 1,000 rows with normalized means above five.
  eligible <- sum(rowMeans(DESeq2::counts(dds, normalized = TRUE)) > 5)
  fast <- eligible >= 1000L
  transformed <- if (fast) {
    DESeq2::vst(dds, blind = TRUE)
  } else {
    DESeq2::varianceStabilizingTransformation(dds, blind = TRUE)
  }
  values <- SummarizedExperiment::assay(transformed)
  if (!is.null(batch)) {
    values <- limma::removeBatchEffect(values, batch = models$batch, design = models$preserve)
  }
  if (any(!is.finite(values))) stop("Nonfinite transformed values.")
  means <- .cell_means(values, design$cells)

  tests <- lapply(names(models$models), function(arm) {
    model <- models$models[[arm]]
    fit <- .test_model(counts, model, size_factors, engine)
    result <- fit$table
    stopifnot(identical(rownames(result), rownames(means)))
    arm_means <- means[, design$grid[[arm]], drop = FALSE]
    ranges <- apply(arm_means, 1L, function(z) diff(range(z)))
    tab <- data.frame(feature_id = rownames(result), group = arm,
                      result[, c("baseMean", "stat", "pvalue", "padj")],
                      range = unname(ranges), row.names = NULL)
    list(table = tab, factors = fit$factors)
  })
  names(tests) <- names(models$models)
  statistics <- do.call(rbind, lapply(tests, function(x) x$table))
  rownames(statistics) <- NULL
  settings <- list(engine = engine, min_mean = min_mean, baseline = baseline, batch = batch,
                   transform = if (fast) "vst" else "varianceStabilizingTransformation",
                   normalization = if (is.null(size_factors)) "median_of_ratios" else "external",
                   DESeq2 = as.character(utils::packageVersion("DESeq2")))
  if (engine == "edgeR") settings$edgeR <- as.character(utils::packageVersion("edgeR"))
  structure(list(statistics = statistics, values = values, design = design, settings = settings,
                 filtered_ids = names(keep)[!keep],
                 size_factors = list(transform = DESeq2::sizeFactors(dds),
                                     arms = lapply(tests, function(x) x$factors))),
            class = "timecourse_test")
}

cluster_dynamic <- function(test, k = 10L, fdr = 0.01, min_range = 0.5,
                            resamples = 0L, seed = 42L, nstart = 25L,
                            iter_max = if (method == "fuzzy") 500L else 100L,
                            turn_fraction = 0.25,
                            selection = "silhouette", pilot_size = NULL,
                            method = "kmeans") {
  if (!inherits(test, "timecourse_test")) stop("Pass the result of test_timecourse().")
  .nonnegative(fdr, "fdr")
  if (fdr <= 0 || fdr > 1) stop("fdr must be in (0, 1].")
  .nonnegative(min_range, "min_range")
  options <- .check_options(k, resamples, seed, nstart, iter_max, turn_fraction,
                            test$design, selection, pilot_size, method)
  tab <- test$statistics
  tab$dynamic <- !is.na(tab$padj) & tab$padj < fdr & tab$range >= min_range
  if (!any(tab$dynamic)) stop("No features passed both the FDR and range filters.")
  index <- tab[tab$dynamic, c("feature_id", "group"), drop = FALSE]
  result <- .partition(test$values, test$design, index, options,
                       .cell_means(test$values, test$design$cells))
  result$statistics <- tab
  result$filtered_ids <- test$filtered_ids
  result$size_factors <- test$size_factors
  result$settings <- c(test$settings, list(fdr = fdr, min_range = min_range), options)
  result
}

analyze_counts <- function(counts, samples, ..., min_mean = 10, size_factors = NULL,
                           batch = NULL, baseline = "shared", engine = "DESeq2") {
  test <- test_timecourse(counts, samples, min_mean, size_factors, batch, baseline, engine)
  cluster_dynamic(test, ...)
}

print.timecourse_test <- function(x, ...) {
  if (identical(x$settings$engine, "edgeR")) cat("edgeR QL", x$settings$edgeR, "with ")
  cat(sprintf("DESeq2 %s, %d features retained, %d filtered, %s\n",
              x$settings$DESeq2, nrow(x$values), length(x$filtered_ids), x$settings$transform))
  print(table(x$design$samples$group, x$design$samples$time,
              dnn = c("Group", "Time")), ...)
  invisible(x)
}
