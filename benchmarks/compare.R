# Validate a saved run and benchmark pooled and per-arm clustering on the same
# frozen count selection and transformed replicate matrix.
# Per-arm rows refit each arm separately using the pooled fit's k and settings;
# pooled rows benchmark the shared multi-arm partition directly.
suppressPackageStartupMessages(library(timecoursePatterns))

.script_dir <- function() {
  raw <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", raw, value = TRUE)
  if (length(hit)) dirname(normalizePath(sub("^--file=", "", hit[1L]), mustWork = FALSE)) else getwd()
}
source(file.path(.script_dir(), "lib", "integrity.R"))

raw_args <- commandArgs(trailingOnly = TRUE)
flag_args <- grep("^--", raw_args, value = TRUE)
pos_args <- grep("^--", raw_args, value = TRUE, invert = TRUE)

allow_legacy <- FALSE
pilot_override <- FALSE
pilot_override_val <- NULL
scope_opt <- "both"

for (flag in flag_args) {
  if (identical(flag, "--allow-legacy")) {
    allow_legacy <- TRUE
  } else if (grepl("^--pilot-size=", flag)) {
    val <- sub("^--pilot-size=", "", flag)
    pilot_override <- TRUE
    if (tolower(val) %in% c("null", "full", "none")) {
      pilot_override_val <- NULL
    } else {
      parsed <- suppressWarnings(as.integer(val))
      if (is.na(parsed) || as.character(parsed) != val || parsed < 3L) {
        stop("--pilot-size must be 'full' or an integer greater than k.")
      }
      pilot_override_val <- parsed
    }
  } else if (grepl("^--scope=", flag)) {
    scope_opt <- sub("^--scope=", "", flag)
    if (!scope_opt %in% c("both", "pooled", "per_arm")) {
      stop("--scope must be one of: both, pooled, per_arm.")
    }
  } else {
    stop("Unknown option: ", flag)
  }
}

if (!length(pos_args)) pos_args <- "results_package/demo"
if (length(pos_args) > 4L) {
  stop("Usage: compare.R RUN_DIR [REPEATS] [METHODS] [TRUTH_TSV] [--allow-legacy] [--pilot-size=N|full] [--scope=both|pooled|per_arm]")
}

run <- pos_args[1]
repeats <- if (length(pos_args) > 1L) as.numeric(pos_args[2]) else 3
methods <- if (length(pos_args) > 2L) strsplit(pos_args[3], ",", fixed = TRUE)[[1]] else "ward"
stopifnot(is.finite(repeats), repeats > 0, repeats == floor(repeats),
          length(methods) > 0L, all(methods %in% c("ward", "degreport", "tcp")))
if ("degreport" %in% methods && !requireNamespace("DEGreport", quietly = TRUE)) {
  stop("For DEGreport comparisons use the default Pixi environment.")
}
stopifnot(requireNamespace("mclust", quietly = TRUE))

truth <- NULL
truth_path <- NULL
if (length(pos_args) == 4L) {
  truth_path <- pos_args[4]
  if (!file.exists(truth_path)) stop("Truth file not found: ", truth_path)
  truth <- read.delim(truth_path, colClasses = "character", quote = "",
                      na.strings = character(), check.names = FALSE)
  if (!all(c("feature_id", "group", "label") %in% names(truth))) {
    stop("Truth file must contain feature_id, group and label columns.")
  }
  if (anyNA(truth$feature_id) || any(!nzchar(truth$feature_id)) ||
      anyNA(truth$group) || any(!nzchar(truth$group))) {
    stop("Truth file contains empty feature_id or group entries.")
  }
  if (anyDuplicated(truth[c("feature_id", "group")])) {
    stop("Truth file contains duplicate (feature_id, group) keys.")
  }
  truth$label[!nzchar(truth$label)] <- NA_character_
}

validated <- validate_run(run, allow_legacy = allow_legacy)
test <- validated$test
fit <- validated$fit
manifest <- validated$manifest
is_legacy <- validated$legacy

k <- nrow(fit$centers)
ss <- test$design$samples
arms <- names(test$design$grid)

active_pilot_size <- if (pilot_override) pilot_override_val else fit$settings$pilot_size
if (!is.null(active_pilot_size) && active_pilot_size <= k) {
  stop("pilot_size (", active_pilot_size, ") must be strictly greater than k (", k, ").")
}
pilot_mode <- if (is.null(active_pilot_size)) "full" else "pilot"
pilot_size_col <- if (is.null(active_pilot_size)) NA_integer_ else as.integer(active_pilot_size)

out <- file.path(run, "benchmark")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

write_tsv <- function(x, file) {
  write.table(x, file.path(out, file), sep = "\t", row.names = FALSE, quote = FALSE)
}

ari <- function(a, b) {
  keep <- complete.cases(a, b)
  if (sum(keep) <= 1L) return(NA_real_)
  mclust::adjustedRandIndex(a[keep], b[keep])
}

# Prefix-length composite key prevents collisions for arbitrary ID strings.
make_key <- function(group, feature_id) {
  paste0(nchar(group), ":", group, ":", feature_id)
}

lookup_truth <- function(feature_id, group) {
  if (is.null(truth)) return(rep(NA_character_, length(feature_id)))
  truth_keys <- make_key(truth$group, truth$feature_id)
  query_keys <- make_key(group, feature_id)
  truth$label[match(query_keys, truth_keys)]
}

run_timed_captured <- function(fn) {
  warns <- character()
  elapsed <- system.time({
    value <- withCallingHandlers(
      fn(),
      warning = function(w) {
        warns <<- c(warns, trimws(conditionMessage(w)))
        invokeRestart("muffleWarning")
      }
    )
  })[["elapsed"]]
  clean <- unique(gsub("[\t\r\n]+", " ", warns))
  list(
    value = value,
    elapsed_s = unname(elapsed),
    n_warnings = length(warns),
    warnings = if (length(clean)) paste(clean, collapse = "; ") else "none"
  )
}

all_methods <- unique(c("tcp", methods))
notes <- character()
n_input_features <- nrow(test$values) + length(test$filtered_ids)
n_filtered_features <- length(test$filtered_ids)

build_summary_row <- function(scope_label, group_label, arms_label, rows_df, tested_n, target) {
  n_sel <- nrow(rows_df)
  n_const <- sum(rows_df$status == "constant")
  n_var <- sum(rows_df$status == "assigned")
  data.frame(
    scope = scope_label,
    group = group_label,
    arms_included = arms_label,
    n_input_features = n_input_features,
    n_filtered_features = n_filtered_features,
    n_tested_rows = tested_n,
    n_excluded_gate = tested_n - n_sel,
    n_selected = n_sel,
    n_constant = n_const,
    n_varying = n_var,
    stored_assigned = n_var,
    stored_coverage = if (n_sel > 0L) n_var / n_sel else NA_real_,
    truth_known_n = sum(!is.na(target)),
    truth_missing_n = sum(is.na(target)),
    stringsAsFactors = FALSE
  )
}

format_timing_row <- function(scope_label, group_label, method, r, seed,
                              n_sel, n_const, n_var, cl, elapsed_s,
                              reference, stored_cl, target, n_warnings, warnings_txt) {
  assigned_n <- sum(!is.na(cl))
  data.frame(
    scope = scope_label,
    group = group_label,
    method = method,
    count_engine = .run_engine(test$settings),
    tcp_method = .run_method(fit$settings),
    run = r,
    seed = seed,
    pilot_mode = pilot_mode,
    pilot_size = pilot_size_col,
    nstart = fit$settings$nstart,
    iter_max = fit$settings$iter_max,
    n = n_sel,
    n_constant = n_const,
    n_varying = n_var,
    assigned = assigned_n,
    n_unassigned = n_sel - assigned_n,
    coverage = if (n_sel > 0L) assigned_n / n_sel else NA_real_,
    varying_coverage = if (n_var > 0L) assigned_n / n_var else NA_real_,
    requested_k = k,
    observed_k = length(unique(na.omit(cl))),
    elapsed_s = elapsed_s,
    ari_tcp = ari(reference, cl),
    ari_stored = ari(stored_cl, cl),
    truth_known_n = sum(!is.na(target)),
    truth_missing_n = sum(is.na(target)),
    truth_n = sum(complete.cases(target, cl)),
    ari_truth = ari(target, cl),
    n_warnings = n_warnings,
    warnings = warnings_txt,
    stringsAsFactors = FALSE
  )
}

bench_pooled <- function() {
  a <- fit$assignments
  n_sel <- nrow(a)
  varying_mask <- a$status == "assigned"
  n_const <- sum(!varying_mask)
  n_var <- sum(varying_mask)
  stored_cl <- a$cluster
  if (n_var <= k) stop("Too few varying selected features for a pooled fit.")

  pooled_methods <- intersect(all_methods, c("tcp", "ward"))
  if ("degreport" %in% methods) {
    notes <<- c(notes, "The benchmark compares DEGreport per arm to match one trajectory per feature.")
  }
  if (n_var > 5000L && "ward" %in% pooled_methods) {
    if (scope_opt == "pooled" || length(arms) == 1L) {
      stop("Pairwise methods disabled above 5,000 profiles. Use tcp alone or a smaller dataset.")
    }
    pooled_methods <- setdiff(pooled_methods, "ward")
    notes <<- c(notes, sprintf(
      "Pooled Ward skipped by the 5,000-row pairwise guard (%d varying profiles); per-arm checks apply independently.",
      n_var
    ))
  }

  target <- lookup_truth(a$feature_id, a$group)
  if (!is.null(truth) && !any(!is.na(target))) {
    stop("No truth labels matched any selected feature-arm pair in pooled scope.")
  }

  index_keys <- a[, c("feature_id", "group"), drop = FALSE]
  runners <- list(
    tcp = function(seed) {
      res <- cluster_dynamic(
        test, k = k, fdr = fit$settings$fdr, min_range = fit$settings$min_range,
        resamples = 0L, seed = seed, nstart = fit$settings$nstart,
        iter_max = fit$settings$iter_max, turn_fraction = fit$settings$turn_fraction,
        pilot_size = active_pilot_size, method = .run_method(fit$settings)
      )
      stopifnot(identical(res$assignments$feature_id, a$feature_id),
                identical(res$assignments$group, a$group))
      res$assignments$cluster
    },
    ward = function(seed) {
      means <- .recompute_stacked_means(test$values, test$design, index_keys)
      z <- t(scale(t(means)))
      ok <- is.finite(rowSums(z))
      out_cl <- rep(NA_integer_, n_sel)
      out_cl[ok] <- as.integer(cutree(hclust(dist(z[ok, , drop = FALSE]), method = "ward.D2"), k = k))
      out_cl
    }
  )

  timings <- list()
  assignments <- data.frame(
    scope = "pooled",
    group = a$group,
    feature_id = a$feature_id,
    status = a$status,
    stored_cluster = stored_cl,
    truth = target,
    stringsAsFactors = FALSE
  )
  for (r in seq_len(repeats)) {
    seed <- (as.double(fit$settings$seed) + r - 1) %% .Machine$integer.max
    reference <- NULL
    for (method in all_methods) {
      col_name <- paste(method, r, sep = "_")
      if (!method %in% pooled_methods) {
        assignments[[col_name]] <- rep(NA_integer_, n_sel)
        next
      }
      message("pooled / ", method, " / run ", r)
      res <- run_timed_captured(function() runners[[method]](seed))
      cl <- res$value
      stopifnot(length(cl) == n_sel, any(!is.na(cl)))
      if (res$n_warnings > 0L) {
        message("  warnings (", res$n_warnings, "): ", res$warnings)
      }
      if (method == "tcp") reference <- cl
      assignments[[col_name]] <- cl
      timings[[length(timings) + 1L]] <- format_timing_row(
        "pooled", "pooled", method, r, seed, n_sel, n_const, n_var, cl,
        res$elapsed_s, reference, stored_cl, target, res$n_warnings, res$warnings
      )
    }
  }
  summary_row <- build_summary_row("pooled", "pooled", paste(arms, collapse = ","),
                                   a, nrow(test$statistics), target)
  list(timing = do.call(rbind, timings), assignments = assignments, summary = summary_row)
}

bench_arm <- function(arm) {
  arm_rows <- fit$assignments[fit$assignments$group == arm, , drop = FALSE]
  all_ids <- arm_rows$feature_id
  varying_mask <- arm_rows$status == "assigned"
  n_sel <- nrow(arm_rows)
  n_const <- sum(!varying_mask)
  n_var <- sum(varying_mask)
  stored_cl <- arm_rows$cluster

  if (n_var <= k) stop("Too few varying selected features for a separate fit in arm ", arm)
  if (n_var > 5000L && any(methods != "tcp")) {
    stop("Pairwise methods disabled above 5,000 profiles. Use tcp alone or a smaller dataset.")
  }

  keep <- ss$group %in% c(arm, test$settings$baseline)
  meta <- ss[keep, , drop = FALSE]
  x_all <- test$values[all_ids, meta$sample, drop = FALSE]
  # Use neutral keys to avoid identifier rewriting in competing software.
  keys_all <- sprintf("id%08d", seq_along(all_ids))
  rownames(x_all) <- keys_all
  x_var <- x_all[varying_mask, , drop = FALSE]
  keys_var <- keys_all[varying_mask]
  meta$time <- factor(meta$time, levels = test$design$times)

  target <- lookup_truth(all_ids, rep(arm, n_sel))
  if (!is.null(truth) && !any(!is.na(target))) {
    stop("No truth labels matched arm ", arm)
  }

  runners <- list(
    tcp = function(seed) {
      res <- cluster_trajectories(
        x_all, meta, k = k, seed = seed, nstart = fit$settings$nstart,
        iter_max = fit$settings$iter_max, baseline = test$settings$baseline,
        pilot_size = active_pilot_size, method = .run_method(fit$settings)
      )
      stopifnot(identical(res$assignments$feature_id, keys_all))
      res$assignments$cluster
    },
    ward = function(seed) {
      means <- vapply(levels(meta$time), function(t) {
        rowMeans(x_var[, meta$time == t, drop = FALSE])
      }, numeric(nrow(x_var)))
      out_cl <- rep(NA_integer_, n_sel)
      out_cl[varying_mask] <- as.integer(cutree(hclust(dist(t(scale(t(means)))), method = "ward.D2"), k = k))
      out_cl
    },
    degreport = function(seed) {
      set.seed(seed)
      obj <- DEGreport::degPatterns(x_var, meta, time = "time", minc = 0, scale = TRUE,
                                    nClusters = k, plot = FALSE, skipDendrogram = TRUE)
      stopifnot(!anyDuplicated(obj$df$genes), all(obj$df$genes %in% keys_var))
      out_cl <- rep(NA_integer_, n_sel)
      out_cl[varying_mask] <- as.integer(obj$df$cluster[match(keys_var, obj$df$genes)])
      out_cl
    }
  )

  timings <- list()
  assignments <- data.frame(
    scope = "per_arm",
    group = rep(arm, n_sel),
    feature_id = all_ids,
    status = arm_rows$status,
    stored_cluster = stored_cl,
    truth = target,
    stringsAsFactors = FALSE
  )
  for (r in seq_len(repeats)) {
    seed <- (as.double(fit$settings$seed) + r - 1) %% .Machine$integer.max
    reference <- NULL
    for (method in all_methods) {
      message("per_arm / ", arm, " / ", method, " / run ", r)
      res <- run_timed_captured(function() runners[[method]](seed))
      cl <- res$value
      stopifnot(length(cl) == n_sel, any(!is.na(cl)))
      if (res$n_warnings > 0L) {
        message("  warnings (", res$n_warnings, "): ", res$warnings)
      }
      if (method == "tcp") reference <- cl
      assignments[[paste(method, r, sep = "_")]] <- cl
      timings[[length(timings) + 1L]] <- format_timing_row(
        "per_arm", arm, method, r, seed, n_sel, n_const, n_var, cl,
        res$elapsed_s, reference, stored_cl, target, res$n_warnings, res$warnings
      )
    }
  }
  tested_arm <- sum(test$statistics$group == arm)
  summary_row <- build_summary_row("per_arm", arm, arm, arm_rows, tested_arm, target)
  list(timing = do.call(rbind, timings), assignments = assignments, summary = summary_row)
}

parts <- list()
if (scope_opt %in% c("both", "pooled")) {
  parts[[length(parts) + 1L]] <- bench_pooled()
}
if (scope_opt %in% c("both", "per_arm")) {
  arm_parts <- lapply(unique(fit$assignments$group), bench_arm)
  parts <- c(parts, arm_parts)
}

timing <- do.call(rbind, lapply(parts, function(x) x$timing))
summary_tab <- do.call(rbind, lapply(parts, function(x) x$summary))
assignments_tab <- do.call(rbind, lapply(parts, function(x) x$assignments))

write_tsv(timing, "runs.tsv")
write_tsv(summary_tab, "summary.tsv")
write_tsv(assignments_tab, "assignments.tsv")

session_lines <- c(
  paste("run_dir:", run),
  paste("legacy_mode:", is_legacy),
  paste("run_id:", if (!is.null(manifest)) manifest$run_id else "unmanifested_legacy"),
  paste("scope:", scope_opt),
  paste("pilot_mode:", pilot_mode),
  paste("pilot_size:", if (is.null(active_pilot_size)) "full" else as.character(active_pilot_size)),
  paste("per_arm_note: per_arm rows refit each arm separately using the pooled fit k =", k,
        "and", pilot_mode, "starts (nstart =", fit$settings$nstart, ", iter_max =", fit$settings$iter_max, ")."),
  paste("test_rds_sha256:", .sha256_file(file.path(run, "test.rds"))),
  paste("patterns_rds_sha256:", .sha256_file(file.path(run, "patterns.rds"))),
  if (!is.null(truth_path)) paste("truth_sha256:", .sha256_file(truth_path)) else "truth_sha256: none",
  if (length(notes)) c("Notes:", paste(" -", notes)) else NULL,
  "Args:",
  capture.output(print(raw_args)),
  "Stored fit settings:",
  capture.output(print(fit$settings)),
  "Session:",
  capture.output(sessionInfo())
)
writeLines(session_lines, file.path(out, "session.txt"))
print(timing, row.names = FALSE)
