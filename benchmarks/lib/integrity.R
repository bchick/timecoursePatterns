# Shared run-integrity, staging, and manifest helpers for demo and benchmarks.
# Requires digest and jsonlite (both pinned in pixi.toml).

.sha256_file <- function(path) {
  if (!file.exists(path)) stop("File not found for checksumming: ", path)
  unname(digest::digest(file = path, algo = "sha256"))
}

.file_record <- function(path, display_name = basename(path)) {
  info <- file.info(path)
  if (is.na(info$size) || isTRUE(info$isdir)) {
    stop("Expected regular file: ", path)
  }
  list(
    file = display_name,
    sha256 = .sha256_file(path),
    bytes = as.numeric(info$size)
  )
}

# Generate a unique run identifier without advancing R's .Random.seed.
.new_run_id <- function() {
  stamp <- format(Sys.time(), "%Y%m%dT%H%M%SZ", tz = "UTC")
  entropy <- if (file.exists("/dev/urandom")) {
    con <- file("/dev/urandom", open = "rb", raw = TRUE)
    on.exit(close(con), add = TRUE)
    paste(sprintf("%02x", as.integer(readBin(con, "raw", 8L))), collapse = "")
  } else {
    substr(digest::digest(paste(stamp, Sys.getpid(), tempfile("run")), algo = "sha256"), 1L, 16L)
  }
  sprintf("%s-%d-%s", stamp, Sys.getpid(), entropy)
}

.write_json_atomic <- function(obj, path) {
  dir_path <- dirname(path)
  dir.create(dir_path, showWarnings = FALSE, recursive = TRUE)
  tmp <- tempfile(pattern = ".manifest_", tmpdir = dir_path)
  on.exit(if (file.exists(tmp)) unlink(tmp), add = TRUE)
  txt <- jsonlite::toJSON(obj, auto_unbox = TRUE, null = "null", digits = NA, pretty = TRUE)
  writeLines(txt, tmp, useBytes = TRUE)
  if (!file.rename(tmp, path)) {
    stop("Failed to commit manifest atomically to ", path)
  }
  invisible(path)
}

.installed_version <- function(pkg) {
  if (requireNamespace(pkg, quietly = TRUE)) {
    as.character(utils::packageVersion(pkg))
  } else {
    NULL
  }
}

# Runs predating optional engines always used DESeq2 and k-means.
.run_engine <- function(s) if (is.null(s$engine)) "DESeq2" else s$engine
.run_method <- function(s) if (is.null(s$method)) "kmeans" else s$method

.collect_versions <- function(test = NULL) {
  out <- list(
    R = R.version.string,
    timecoursePatterns = .installed_version("timecoursePatterns"),
    DESeq2 = if (!is.null(test)) test$settings$DESeq2 else .installed_version("DESeq2"),
    edgeR = if (!is.null(test)) test$settings$edgeR,
    SummarizedExperiment = .installed_version("SummarizedExperiment"),
    limma = .installed_version("limma")
  )
  out[!vapply(out, is.null, logical(1))]
}

.build_in_progress_manifest <- function(run_id, producer, input_records, requested_settings,
                                        stage = "started", test_elapsed_s = NULL) {
  list(
    schema_version = 1L,
    run_id = run_id,
    status = "in_progress",
    stage = stage,
    started_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    producer = producer,
    inputs = input_records,
    requested_settings = requested_settings,
    timings = if (!is.null(test_elapsed_s)) list(test_elapsed_s = as.numeric(test_elapsed_s)) else NULL,
    versions = .collect_versions()
  )
}

.build_complete_manifest <- function(run_id, producer, input_records, test, fit,
                                     object_records, artifact_records,
                                     timings = NULL) {
  n_filtered <- length(test$filtered_ids)
  n_tested <- nrow(test$values)
  n_selected <- nrow(fit$assignments)
  n_assigned <- sum(fit$assignments$status == "assigned")
  n_constant <- sum(fit$assignments$status == "constant")
  list(
    schema_version = 1L,
    run_id = run_id,
    status = "complete",
    created_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    producer = producer,
    inputs = input_records,
    objects = object_records,
    artifacts = artifact_records,
    settings = list(
      engine = .run_engine(test$settings), method = .run_method(fit$settings),
      k_requested = as.integer(fit$settings$k),
      k_selected = as.integer(nrow(fit$centers)),
      seed = as.integer(fit$settings$seed),
      resamples = as.integer(fit$settings$resamples),
      nstart = as.integer(fit$settings$nstart),
      iter_max = as.integer(fit$settings$iter_max),
      turn_fraction = as.numeric(fit$settings$turn_fraction),
      selection = as.character(fit$settings$selection),
      pilot_size = if (is.null(fit$settings$pilot_size)) NULL else as.integer(fit$settings$pilot_size),
      min_mean = as.numeric(test$settings$min_mean),
      fdr = as.numeric(fit$settings$fdr),
      min_range = as.numeric(fit$settings$min_range),
      baseline = as.character(test$settings$baseline),
      batch = if (is.null(test$settings$batch)) NULL else as.character(test$settings$batch),
      transform = as.character(test$settings$transform),
      normalization = as.character(test$settings$normalization)
    ),
    summary = list(
      arms = as.character(names(test$design$grid)),
      times = as.numeric(test$design$times),
      n_samples = as.integer(nrow(test$design$samples)),
      n_features_input = as.integer(n_tested + n_filtered),
      n_features_tested = as.integer(n_tested),
      n_features_filtered = as.integer(n_filtered),
      n_selected = as.integer(n_selected),
      n_assigned = as.integer(n_assigned),
      n_constant = as.integer(n_constant)
    ),
    timings = timings,
    versions = .collect_versions(test)
  )
}

# Recompute stacked cell means directly from test$values and test$design so
# fit$means and constant-row status can be checked without calling internals.
.recompute_stacked_means <- function(values, design, index) {
  cell_means <- do.call(cbind, lapply(design$cells, function(cols) {
    rowMeans(values[, cols, drop = FALSE])
  }))
  out <- matrix(NA_real_, nrow(index), length(design$times),
                dimnames = list(NULL, as.character(design$times)))
  for (arm in names(design$grid)) {
    j <- which(index$group == arm)
    if (length(j)) {
      out[j, ] <- cell_means[index$feature_id[j], design$grid[[arm]], drop = FALSE]
    }
  }
  out
}

# Save a two-stage R analysis (test + fit) atomically with a completion manifest.
save_validated_run <- function(out_dir, test, fit, input_paths = NULL,
                               producer = "save_validated_run",
                               extra_files = character()) {
  if (!inherits(test, "timecourse_test")) stop("test must be a timecourse_test object.")
  if (!inherits(fit, "timecourse_patterns")) stop("fit must be a timecourse_patterns object.")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  run_id <- .new_run_id()

  input_records <- NULL
  if (!is.null(input_paths)) {
    input_records <- lapply(names(input_paths), function(nm) {
      rec <- .file_record(input_paths[[nm]], display_name = input_paths[[nm]])
      rec$path <- input_paths[[nm]]
      rec$file <- NULL
      rec
    })
    names(input_records) <- names(input_paths)
  }

  .write_json_atomic(
    .build_in_progress_manifest(run_id, producer, input_records, fit$settings, stage = "saving"),
    file.path(out_dir, "manifest.json")
  )

  stage <- tempfile(pattern = ".staging_", tmpdir = out_dir)
  dir.create(stage, recursive = TRUE)
  on.exit(if (dir.exists(stage)) unlink(stage, recursive = TRUE), add = TRUE)

  attr(test, "run_id") <- run_id
  test_stage <- file.path(stage, "test.rds")
  saveRDS(test, test_stage)
  test_rec <- .file_record(test_stage, display_name = "test.rds")

  attr(fit, "run_id") <- run_id
  attr(fit, "test_sha256") <- test_rec$sha256
  fit_stage <- file.path(stage, "patterns.rds")
  saveRDS(fit, fit_stage)
  fit_rec <- .file_record(fit_stage, display_name = "patterns.rds")

  artifact_records <- list()
  for (f in extra_files) {
    src <- file.path(stage, f)
    if (file.exists(src)) artifact_records[[f]] <- .file_record(src, display_name = f)
  }

  manifest <- .build_complete_manifest(
    run_id = run_id,
    producer = producer,
    input_records = input_records,
    test = test,
    fit = fit,
    object_records = list(test = test_rec, patterns = fit_rec),
    artifact_records = artifact_records
  )
  .write_json_atomic(manifest, file.path(stage, "manifest.json"))

  staged_files <- list.files(stage, all.files = FALSE)
  non_manifest <- setdiff(staged_files, "manifest.json")
  for (f in non_manifest) {
    if (!file.rename(file.path(stage, f), file.path(out_dir, f))) {
      stop("Failed to commit staged file: ", f)
    }
  }
  if (!file.rename(file.path(stage, "manifest.json"), file.path(out_dir, "manifest.json"))) {
    stop("Failed to commit completion manifest.")
  }
  unlink(stage, recursive = TRUE)
  invisible(manifest)
}

# Validate a run directory before benchmarking or downstream evaluation.
# Rejects incomplete, tampered, or mixed runs. Older pre-manifest runs
# require allow_legacy = TRUE and still undergo full structural validation.
validate_run <- function(run_dir, allow_legacy = FALSE) {
  if (!dir.exists(run_dir)) stop("Run directory does not exist: ", run_dir)

  leftover_staging <- list.files(run_dir, pattern = "^\\.staging_", all.files = TRUE)
  if (length(leftover_staging)) {
    stop("Run directory '", run_dir, "' contains unfinished staging files (",
         paste(leftover_staging, collapse = ", "),
         "). Rerun to completion before benchmarking.")
  }

  manifest_path <- file.path(run_dir, "manifest.json")
  test_path <- file.path(run_dir, "test.rds")
  fit_path <- file.path(run_dir, "patterns.rds")
  manifest <- NULL
  is_legacy <- FALSE

  if (file.exists(manifest_path)) {
    manifest <- tryCatch(
      jsonlite::fromJSON(manifest_path, simplifyVector = TRUE),
      error = function(e) {
        stop("Failed to parse completion manifest '", manifest_path, "': ", conditionMessage(e))
      }
    )
    if (!is.list(manifest) || !identical(as.integer(manifest$schema_version), 1L)) {
      stop("Unsupported or malformed manifest in '", run_dir, "'.")
    }
    if (!identical(manifest$status, "complete")) {
      stage_note <- if (!is.null(manifest$stage)) paste0(" (stage: ", manifest$stage, ")") else ""
      stop("Incomplete run in '", run_dir, "': manifest status is '",
           as.character(manifest$status), "'", stage_note,
           ". Rerun demo/run_package.R to completion before benchmarking.")
    }
    if (!is.character(manifest$run_id) || length(manifest$run_id) != 1L || !nzchar(manifest$run_id)) {
      stop("Completion manifest in '", run_dir, "' is missing a valid run_id.")
    }
    if (!file.exists(test_path) || !file.exists(fit_path)) {
      stop("Incomplete run in '", run_dir, "': missing test.rds or patterns.rds.")
    }
    for (key in c("test", "patterns")) {
      rec <- manifest$objects[[key]]
      if (is.null(rec) || is.null(rec$file) || is.null(rec$sha256)) {
        stop("Manifest in '", run_dir, "' is missing object checksum for '", key, "'.")
      }
      target <- file.path(run_dir, rec$file)
      if (!file.exists(target)) {
        stop("Manifest object missing in '", run_dir, "': ", rec$file)
      }
      actual_sha <- .sha256_file(target)
      if (!identical(actual_sha, as.character(rec$sha256))) {
        stop("Checksum mismatch for ", rec$file, " in '", run_dir,
             "': file does not match completion manifest (possible mixed or modified run).")
      }
    }
    if (length(manifest$artifacts)) {
      for (nm in names(manifest$artifacts)) {
        rec <- manifest$artifacts[[nm]]
        if (is.null(rec$file) || is.null(rec$sha256)) next
        target <- file.path(run_dir, rec$file)
        if (!file.exists(target)) {
          stop("Declared run artifact missing in '", run_dir, "': ", rec$file)
        }
        actual_sha <- .sha256_file(target)
        if (!identical(actual_sha, as.character(rec$sha256))) {
          stop("Checksum mismatch for artifact ", rec$file, " in '", run_dir,
               "': directory contents do not match completion manifest.")
        }
      }
    }
  } else {
    if (!isTRUE(allow_legacy)) {
      stop("Missing completion manifest (manifest.json) in '", run_dir,
           "'. This run may be incomplete or saved before manifests were added. ",
           "Rerun demo/run_package.R, use save_validated_run(), or pass --allow-legacy ",
           "to validate an older saved run.")
    }
    is_legacy <- TRUE
    if (!file.exists(test_path) || !file.exists(fit_path)) {
      stop("Incomplete legacy run in '", run_dir, "': both test.rds and patterns.rds are required.")
    }
    message("Validating unmanifested legacy run in '", run_dir, "' (--allow-legacy).")
  }

  test <- readRDS(test_path)
  fit <- readRDS(fit_path)

  # Cross-check embedded run identity attributes when present.
  test_run_id <- attr(test, "run_id")
  fit_run_id <- attr(fit, "run_id")
  fit_test_sha <- attr(fit, "test_sha256")
  if (!is.null(test_run_id) || !is.null(fit_run_id)) {
    if (!identical(test_run_id, fit_run_id)) {
      stop("Mixed runs detected in '", run_dir, "': test.rds run_id ('",
           paste(test_run_id, collapse = ""), "') does not match patterns.rds run_id ('",
           paste(fit_run_id, collapse = ""), "').")
    }
    if (!is.null(manifest) && !identical(test_run_id, manifest$run_id)) {
      stop("Mixed runs detected in '", run_dir, "': saved object run_id does not match manifest.")
    }
  }
  if (!is.null(fit_test_sha)) {
    actual_test_sha <- .sha256_file(test_path)
    if (!identical(as.character(fit_test_sha), actual_test_sha)) {
      stop("Mixed runs detected in '", run_dir,
           "': patterns.rds was fitted from a different test.rds checksum.")
    }
  }

  # Structural object validation (runs for both manifested and legacy runs).
  if (!inherits(test, "timecourse_test")) {
    stop("test.rds in '", run_dir, "' is not a timecourse_test object.")
  }
  if (!inherits(fit, "timecourse_patterns")) {
    stop("patterns.rds in '", run_dir, "' is not a timecourse_patterns object.")
  }
  if (is.null(fit$statistics) || !is.data.frame(fit$statistics) || !is.data.frame(test$statistics)) {
    stop("Both test.rds and patterns.rds must include count test statistics from test_timecourse()/cluster_dynamic().")
  }

  # Validate sample table, value matrix, and time grid.
  ss <- test$design$samples
  if (!is.data.frame(ss) || !all(c("sample", "group", "time") %in% names(ss))) {
    stop("Invalid sample design table in test.rds.")
  }
  if (!is.matrix(test$values) || !is.numeric(test$values) || any(!is.finite(test$values))) {
    stop("test$values must be a finite numeric matrix.")
  }
  if (is.null(rownames(test$values)) || anyNA(rownames(test$values)) ||
      any(!nzchar(rownames(test$values))) || anyDuplicated(rownames(test$values))) {
    stop("Feature IDs in test$values must be unique non-empty strings.")
  }
  if (is.null(colnames(test$values)) || anyNA(colnames(test$values)) ||
      any(!nzchar(colnames(test$values))) || anyDuplicated(colnames(test$values)) ||
      !identical(colnames(test$values), as.character(ss$sample))) {
    stop("Sample IDs in test$values and test$design$samples must be unique and identically ordered.")
  }
  if (!is.numeric(test$design$times) || length(test$design$times) < 3L ||
      any(!is.finite(test$design$times)) || !identical(test$design$times, sort(unique(ss$time)))) {
    stop("Invalid time grid in test$design.")
  }
  if (!identical(as.numeric(fit$times), as.numeric(test$design$times))) {
    stop("Time grid mismatch between test.rds and patterns.rds.")
  }
  arms <- names(test$design$grid)
  if (!length(arms) || anyNA(arms) || any(!nzchar(arms)) || anyDuplicated(arms)) {
    stop("Invalid treatment arm names in test$design$grid.")
  }
  for (arm in arms) {
    if (length(test$design$grid[[arm]]) != length(test$design$times)) {
      stop("Arm '", arm, "' grid length does not match time grid.")
    }
  }

  # Verify shared settings, exclusions, and size factors match.
  for (nm in names(test$settings)) {
    if (!identical(fit$settings[[nm]], test$settings[[nm]])) {
      stop("Setting mismatch between test.rds and patterns.rds for '", nm, "'.")
    }
  }
  if (!identical(fit$filtered_ids, test$filtered_ids)) {
    stop("Filtered feature IDs differ between test.rds and patterns.rds.")
  }
  if (!isTRUE(all.equal(fit$size_factors, test$size_factors, tolerance = 1e-12))) {
    stop("Size factors differ between test.rds and patterns.rds.")
  }

  # Verify unique feature-arm keys in test$statistics and exact match with fit$statistics.
  req_stat_cols <- c("feature_id", "group", "baseMean", "stat", "pvalue", "padj", "range")
  if (!all(req_stat_cols %in% names(test$statistics)) ||
      !all(c(req_stat_cols, "dynamic") %in% names(fit$statistics))) {
    stop("Missing required columns in statistics tables.")
  }
  check_keys <- function(df, label) {
    if (anyNA(df$feature_id) || any(!nzchar(as.character(df$feature_id))) ||
        anyNA(df$group) || any(!nzchar(as.character(df$group)))) {
      stop("Missing or empty feature_id/group keys in ", label, ".")
    }
    if (anyDuplicated(df[c("feature_id", "group")])) {
      stop("Duplicate (feature_id, group) keys found in ", label, ".")
    }
    if (!all(df$feature_id %in% rownames(test$values))) {
      stop("Unknown feature IDs in ", label, " not present in test$values.")
    }
    if (!all(df$group %in% arms)) {
      stop("Unknown group names in ", label, " not present in test$design$grid.")
    }
  }
  check_keys(test$statistics, "test$statistics")
  check_keys(fit$statistics, "fit$statistics")
  if (nrow(test$statistics) != nrow(fit$statistics) ||
      !identical(as.character(test$statistics$feature_id), as.character(fit$statistics$feature_id)) ||
      !identical(as.character(test$statistics$group), as.character(fit$statistics$group)) ||
      !isTRUE(all.equal(test$statistics[, req_stat_cols], fit$statistics[, req_stat_cols],
                        tolerance = 1e-12, check.attributes = FALSE))) {
    stop("count test statistics in patterns.rds do not match test.rds (possible mixed run).")
  }

  expected_dynamic <- !is.na(test$statistics$padj) &
    test$statistics$padj < fit$settings$fdr &
    test$statistics$range >= fit$settings$min_range
  if (!is.logical(fit$statistics$dynamic) || anyNA(fit$statistics$dynamic) ||
      !identical(fit$statistics$dynamic, expected_dynamic)) {
    stop("Dynamic selection flags in patterns.rds do not match test.rds under stored fdr/min_range.")
  }

  # Verify selected IDs agree exactly with fit$assignments and fit$means.
  a <- fit$assignments
  if (!is.data.frame(a) || !all(c("feature_id", "group", "cluster", "status") %in% names(a))) {
    stop("Invalid assignments table in patterns.rds.")
  }
  check_keys(a, "fit$assignments")
  selected <- fit$statistics[fit$statistics$dynamic, c("feature_id", "group"), drop = FALSE]
  if (nrow(a) != nrow(selected) ||
      !identical(as.character(a$feature_id), as.character(selected$feature_id)) ||
      !identical(as.character(a$group), as.character(selected$group))) {
    stop("Selected feature-arm IDs in statistics do not match fit$assignments.")
  }
  if (!all(a$status %in% c("assigned", "constant"))) {
    stop("Unexpected assignment status values in patterns.rds.")
  }
  k <- nrow(fit$centers)
  assigned_mask <- a$status == "assigned"
  if (anyNA(a$cluster[assigned_mask]) || any(!a$cluster[assigned_mask] %in% seq_len(k))) {
    stop("Assigned rows in patterns.rds have invalid cluster IDs.")
  }
  if (any(!is.na(a$cluster[!assigned_mask]))) {
    stop("Constant rows in patterns.rds must have NA cluster assignments.")
  }
  counts_by_cluster <- tabulate(a$cluster[assigned_mask], nbins = k)
  if (!identical(as.integer(fit$clusters$n), as.integer(counts_by_cluster))) {
    stop("Cluster sizes in fit$clusters do not match fit$assignments.")
  }

  expected_means <- .recompute_stacked_means(test$values, test$design,
                                             a[, c("feature_id", "group"), drop = FALSE])
  if (!is.matrix(fit$means) || !identical(dim(fit$means), dim(expected_means)) ||
      !identical(colnames(fit$means), colnames(expected_means)) ||
      !isTRUE(all.equal(unname(fit$means), unname(expected_means), tolerance = 1e-12))) {
    stop("Stored profile means in patterns.rds do not match test$values (possible mixed run).")
  }
  expected_valid <- is.finite(rowSums(t(scale(t(expected_means)))))
  if (!identical(assigned_mask, expected_valid)) {
    stop("Constant/assigned status in patterns.rds does not match variance of test$values.")
  }

  # Cross-check manifest metadata against loaded objects when manifest is present.
  if (!is.null(manifest)) {
    ms <- manifest$settings
    if (!identical(.run_engine(ms), .run_engine(test$settings)) ||
        !identical(.run_method(ms), .run_method(fit$settings))) {
      stop("Manifest count engine or clustering method does not match the stored run.")
    }
    if (!identical(as.integer(ms$k_selected), as.integer(k)) ||
        !identical(as.integer(ms$seed), as.integer(fit$settings$seed)) ||
        !identical(as.integer(ms$nstart), as.integer(fit$settings$nstart)) ||
        !identical(as.integer(ms$iter_max), as.integer(fit$settings$iter_max)) ||
        !identical(if (is.null(ms$pilot_size)) NULL else as.integer(ms$pilot_size),
                   if (is.null(fit$settings$pilot_size)) NULL else as.integer(fit$settings$pilot_size)) ||
        !isTRUE(all.equal(as.numeric(ms$fdr), as.numeric(fit$settings$fdr), tolerance = 1e-12)) ||
        !isTRUE(all.equal(as.numeric(ms$min_range), as.numeric(fit$settings$min_range), tolerance = 1e-12))) {
      stop("Manifest settings in '", run_dir, "' do not match patterns.rds.")
    }
    if (!identical(as.character(manifest$summary$arms), as.character(arms)) ||
        !identical(as.numeric(manifest$summary$times), as.numeric(test$design$times))) {
      stop("Manifest design summary in '", run_dir, "' does not match test.rds.")
    }
  }

  list(test = test, fit = fit, manifest = manifest, legacy = is_legacy)
}
