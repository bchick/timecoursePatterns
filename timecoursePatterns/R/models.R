# One row per observed library. Model the baseline once, even when it
# appears in the time grid of every treatment arm.
.joint_model <- function(design, batch, baseline) {
  if (length(design$grid) < 2L) stop("An interaction needs at least two arms.")
  ss <- design$samples
  shared <- any(ss$group == baseline)
  dat <- data.frame(time = factor(ss$time, levels = design$times), row.names = ss$sample)
  if (!is.null(batch)) {
    if (!is.character(batch) || length(batch) != 1L || !batch %in% names(ss)) {
      stop("batch must name a column in samples.")
    }
    dat$batch <- factor(ss[[batch]])
    if (anyNA(dat$batch) || any(!nzchar(levels(dat$batch))) || nlevels(dat$batch) < 2L) {
      stop("Supply complete batch labels with at least two levels.")
    }
  }
  if (shared) {
    dat$cell <- factor(as.integer(design$cell))
    full <- if (is.null(batch)) ~ cell else ~ batch + cell
    reduced <- if (is.null(batch)) ~ time else ~ batch + time
  } else {
    dat$arm <- factor(match(ss$group, names(design$grid)))
    full <- if (is.null(batch)) ~ arm * time else ~ batch + arm * time
    reduced <- if (is.null(batch)) ~ arm + time else ~ batch + arm + time
  }
  dat <- dat[order(rownames(dat), method = "radix"), , drop = FALSE]
  .check_model(full, dat, "joint design")
  list(data = dat, full = full, reduced = reduced, shared = shared)
}

check_design <- function(samples, values = NULL, batch = NULL, baseline = "shared",
                         mode = "counts", resamples = 0L) {
  mode <- match.arg(mode, c("counts", "transformed", "interaction"))
  if (!is.data.frame(samples) || !"sample" %in% names(samples)) stop("Supply sample metadata.")
  if (is.null(values)) {
    values <- matrix(0, 1L, nrow(samples), dimnames = list("design", samples$sample))
  }
  design <- .design(values, samples, baseline)
  if (mode != "transformed") .check_counts(values, NULL)
  if (mode == "transformed" && !is.null(batch)) stop("Adjust transformed data before clustering.")
  models <- switch(mode, counts = .count_design(design, batch)$models,
                   interaction = list(joint = .joint_model(design, batch, baseline)),
                   transformed = list())
  df <- vapply(models, function(m) {
    nrow(m$data) - ncol(stats::model.matrix(m$full, m$data))
  }, integer(1))
  freq <- do.call(rbind, lapply(design$grid, function(ids) lengths(design$cells[ids])))
  colnames(freq) <- design$times
  if (.whole(resamples, "resamples", 0L) && any(freq < 2L)) {
    stop("Replicate resampling needs at least two samples in every group and timepoint.")
  }
  list(mode = mode, libraries = nrow(samples), shared = any(design$samples$group == baseline),
       replicates = freq, residual_df = df, can_resample = all(freq >= 2L),
       sample_order = match(design$samples$sample, colnames(values)))
}

.engine <- function(engine) {
  engine <- match.arg(engine, c("DESeq2", "edgeR"))
  if (!requireNamespace("DESeq2", quietly = TRUE) ||
      !requireNamespace("SummarizedExperiment", quietly = TRUE)) {
    stop("Install DESeq2 and SummarizedExperiment to analyze counts.")
  }
  if (engine == "edgeR" && (!requireNamespace("edgeR", quietly = TRUE) ||
                            utils::packageVersion("edgeR") < "4.4.0")) {
    stop("Install edgeR >= 4.4.0 for quasi-likelihood tests.")
  }
  engine
}

.test_model <- function(counts, model, size_factors, engine) {
  x <- counts[, rownames(model$data), drop = FALSE]
  dds <- .new_dds(x, model$data, model$full, size_factors)
  if (engine == "DESeq2") {
    if (isTRUE(model$shared)) {
      # Time is in the span of the cell indicators. DESeq2 cannot infer
      # that nesting from formulas with different variable names.
      dds <- DESeq2::DESeq(dds, test = "LRT", quiet = TRUE,
                           full = stats::model.matrix(model$full, model$data),
                           reduced = stats::model.matrix(model$reduced, model$data))
    } else {
      dds <- DESeq2::DESeq(dds, test = "LRT", reduced = model$reduced, quiet = TRUE)
    }
    tab <- as.data.frame(DESeq2::results(dds))[, c("baseMean", "stat", "pvalue", "padj")]
  } else {
    if (is.null(size_factors)) dds <- DESeq2::estimateSizeFactors(dds)
    sf <- DESeq2::sizeFactors(dds)
    if (any(colSums(x) == 0)) stop("edgeR requires nonempty libraries.")
    y <- edgeR::DGEList(x, lib.size = sf * exp(mean(log(colSums(x) / sf))))
    # Keep the reduced model intact. Test only the additional independent
    # columns, including when time is nested within the shared cell model.
    reduced <- stats::model.matrix(model$reduced, model$data)
    full <- stats::model.matrix(model$full, model$data)
    combined <- cbind(reduced, full)
    q <- qr(combined)
    stopifnot(q$rank == ncol(full), q$rank > ncol(reduced))
    design <- combined[, q$pivot[seq_len(q$rank)], drop = FALSE]
    coef <- seq.int(ncol(reduced) + 1L, q$rank)
    result <- edgeR::glmQLFTest(edgeR::glmQLFit(y, design), coef = coef)$table
    stopifnot(identical(rownames(result), rownames(x)))
    tab <- data.frame(baseMean = rowMeans(DESeq2::counts(dds, normalized = TRUE)),
                      stat = result$F, pvalue = result$PValue,
                      padj = stats::p.adjust(result$PValue, "BH"), row.names = rownames(x))
  }
  list(table = tab, factors = DESeq2::sizeFactors(dds))
}

test_interaction <- function(counts, samples, min_mean = 10, size_factors = NULL,
                             batch = NULL, baseline = "shared", engine = "DESeq2") {
  design <- .design(counts, samples, baseline)
  .check_counts(counts, size_factors)
  .nonnegative(min_mean, "min_mean")
  model <- .joint_model(design, batch, baseline)
  engine <- .engine(engine)
  keep <- rowMeans(counts) >= min_mean & rowSums(counts) > 0
  if (!any(keep)) stop("No features passed the count prefilter.")
  x <- counts[keep, , drop = FALSE]
  storage.mode(x) <- "integer"
  fit <- .test_model(x, model, size_factors, engine)
  list(statistics = data.frame(feature_id = rownames(fit$table), fit$table, row.names = NULL),
       filtered_ids = names(keep)[!keep], size_factors = fit$factors,
       full = model$full, reduced = model$reduced, shared = model$shared,
       arms = names(design$grid), times = design$times, engine = engine)
}
