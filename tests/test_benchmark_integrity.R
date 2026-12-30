# Regression tests for benchmark run integrity, staging, completion manifests,
# pooled vs per-arm reporting, coverage accounting, pilot mode, and guards.
suppressPackageStartupMessages(library(timecoursePatterns))

.script_dir <- function() {
  raw <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", raw, value = TRUE)
  if (length(hit)) dirname(normalizePath(sub("^--file=", "", hit[1L]), mustWork = FALSE)) else getwd()
}
repo_root <- normalizePath(file.path(.script_dir(), ".."))
source(file.path(repo_root, "benchmarks", "lib", "integrity.R"))

run_script <- function(rel_path, args) {
  script <- file.path(repo_root, rel_path)
  out <- suppressWarnings(
    system2("Rscript", c(script, args), stdout = TRUE, stderr = TRUE)
  )
  status <- attr(out, "status")
  if (is.null(status)) status <- 0L
  list(status = as.integer(status), output = paste(out, collapse = "\n"))
}

assert_ok <- function(res, label) {
  if (res$status != 0L) {
    stop(label, " failed (exit ", res$status, "):\n", res$output)
  }
  cat("PASS:", label, "\n")
}

assert_fail <- function(res, pattern, label) {
  if (res$status == 0L) {
    stop(label, " unexpectedly succeeded:\n", res$output)
  }
  if (!grepl(pattern, res$output, fixed = TRUE)) {
    stop(label, " failed without expected message '", pattern, "':\n", res$output)
  }
  cat("PASS:", label, "\n")
}

assert_error <- function(expr, pattern, label) {
  msg <- tryCatch({
    force(expr)
    ""
  }, error = conditionMessage)
  if (!nzchar(msg)) stop(label, " unexpectedly succeeded.")
  if (!grepl(pattern, msg, fixed = TRUE)) {
    stop(label, " raised '", msg, "', expected '", pattern, "'.")
  }
  cat("PASS:", label, "\n")
}

copy_dir <- function(src, dst) {
  dir.create(dst, recursive = TRUE, showWarnings = FALSE)
  entries <- list.files(src, all.files = TRUE, no.. = TRUE, full.names = TRUE)
  for (e in entries) {
    file.copy(e, dst, recursive = TRUE, copy.mode = TRUE)
  }
}

make_synthetic_input <- function(dir_path, seed = 101L, perturb = 1.0) {
  dir.create(dir_path, recursive = TRUE, showWarnings = FALSE)
  set.seed(seed)
  times <- c(0, 1, 3, 7)
  ss <- data.frame(
    sample = sprintf("s%02d", seq_len(21)),
    group = rep(c("shared", "A", "A", "A", "B", "B", "B"), each = 3),
    time = rep(c(0, 1, 3, 7, 1, 3, 7), each = 3),
    stringsAsFactors = FALSE
  )
  n_sig <- 90L
  n_flat <- 50L
  n_low <- 20L
  n_total <- n_sig + n_flat + n_low

  # Preserve tricky IDs: leading zeros, genomic coordinates, and literal "NA".
  fids <- sprintf("%05d", seq_len(n_total))
  fids[1L] <- "00001"
  fids[2L] <- "chr1:10-20"
  fids[3L] <- "NA"

  shapes <- rbind(
    up = c(0, 0.8, 1.8, 2.8),
    down = c(2.8, 1.8, 0.8, 0),
    peak = c(0, 2.5, 2.4, 0)
  )
  shape_idx <- rep(seq_len(3), length.out = n_sig)
  labels <- c(rownames(shapes)[shape_idx], rep("Flat", n_flat + n_low))
  base_expr <- c(runif(n_sig + n_flat, 180, 420), runif(n_low, 0.2, 2.0))

  counts <- matrix(0L, nrow = n_total, ncol = nrow(ss), dimnames = list(fids, ss$sample))
  for (j in seq_len(nrow(ss))) {
    t_idx <- match(ss$time[j], times)
    fold <- rep(0, n_total)
    if (ss$group[j] == "B") {
      # Swap up/down in arm B so pooled and per-arm behavior are both informative.
      b_idx <- c(2L, 1L, 3L)[shape_idx]
      fold[seq_len(n_sig)] <- shapes[cbind(b_idx, t_idx)]
    } else {
      fold[seq_len(n_sig)] <- shapes[cbind(shape_idx, t_idx)]
    }
    mu <- base_expr * (2^(fold * perturb))
    counts[, j] <- as.integer(rnbinom(n_total, mu = mu, size = 25))
  }
  counts[n_total, ] <- 0L

  counts_df <- data.frame(feature_id = fids, counts, check.names = FALSE, stringsAsFactors = FALSE)
  write.table(counts_df, file.path(dir_path, "counts.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  write.table(ss, file.path(dir_path, "samplesheet.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

  # Partial truth: omit every 5th feature in A and blank one label in B.
  truth_a <- data.frame(feature_id = fids, group = "A", label = labels, stringsAsFactors = FALSE)
  truth_b <- data.frame(feature_id = fids, group = "B", label = labels, stringsAsFactors = FALSE)
  truth_a <- truth_a[seq_len(n_total) %% 5L != 0L, , drop = FALSE]
  truth_b$label[1L] <- ""
  truth <- rbind(truth_a, truth_b)
  write.table(truth, file.path(dir_path, "truth.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  invisible(list(fids = fids, ss = ss))
}

tmp <- tempfile("tcp-integrity-")
dir.create(tmp, recursive = TRUE)
on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

input_a <- file.path(tmp, "input_a")
input_c <- file.path(tmp, "input_c")
make_synthetic_input(input_a, seed = 101L, perturb = 1.0)
make_synthetic_input(input_c, seed = 202L, perturb = 1.25)

# ---------------------------------------------------------------------------
# 1. Clean run, manifest verification, pooled + per-arm reporting, and exact
#    reproduction of stored reference assignments.
# ---------------------------------------------------------------------------
run_a <- file.path(tmp, "run_a")
assert_ok(
  run_script("demo/run_package.R", c(input_a, run_a, "3", "2", "42")),
  "clean run_package.R run_a"
)

manifest_a <- jsonlite::fromJSON(file.path(run_a, "manifest.json"), simplifyVector = TRUE)
stopifnot(
  identical(manifest_a$status, "complete"),
  nzchar(manifest_a$run_id),
  identical(manifest_a$settings$seed, 42L),
  identical(manifest_a$settings$engine, "DESeq2"),
  identical(manifest_a$settings$method, "kmeans"),
  identical(manifest_a$settings$k_selected, 3L),
  nzchar(manifest_a$inputs$counts$sha256),
  nzchar(manifest_a$objects$test$sha256),
  nzchar(manifest_a$objects$patterns$sha256),
  nzchar(manifest_a$versions$timecoursePatterns)
)
cat("PASS: manifest.json schema and metadata complete\n")

assert_ok(
  run_script("benchmarks/compare.R", c(run_a, "2", "ward", file.path(input_a, "truth.tsv"))),
  "clean benchmark with partial truth"
)

runs_a <- read.delim(file.path(run_a, "benchmark", "runs.tsv"),
                     colClasses = c(scope = "character", group = "character",
                                    method = "character", pilot_mode = "character",
                                    warnings = "character"),
                     quote = "", na.strings = "NA")
summary_a <- read.delim(file.path(run_a, "benchmark", "summary.tsv"),
                        colClasses = c(scope = "character", group = "character",
                                       arms_included = "character"),
                        quote = "")
assign_a <- read.delim(file.path(run_a, "benchmark", "assignments.tsv"),
                       colClasses = c(scope = "character", group = "character",
                                      feature_id = "character", status = "character",
                                      truth = "character"),
                       quote = "", na.strings = character())
fit_a <- readRDS(file.path(run_a, "patterns.rds"))

stopifnot(
  setequal(unique(runs_a$scope), c("pooled", "per_arm")),
  setequal(unique(runs_a$group[runs_a$scope == "per_arm"]), c("A", "B")),
  all(runs_a$pilot_mode == "full"),
  all(is.na(runs_a$pilot_size)),
  all(runs_a$coverage == runs_a$assigned / runs_a$n),
  all(runs_a$truth_missing_n > 0L),
  all(summary_a$n_filtered_features > 0L),
  all(summary_a$n_excluded_gate > 0L)
)

pooled_tcp_1 <- runs_a[runs_a$scope == "pooled" & runs_a$method == "tcp" & runs_a$run == 1L, ]
stopifnot(nrow(pooled_tcp_1) == 1L, abs(pooled_tcp_1$ari_stored - 1) < 1e-12)

pooled_assign <- assign_a[assign_a$scope == "pooled", ]
stopifnot(
  identical(pooled_assign$feature_id, fit_a$assignments$feature_id),
  identical(pooled_assign$group, fit_a$assignments$group),
  identical(as.integer(pooled_assign$tcp_1), as.integer(fit_a$assignments$cluster)),
  all(c("00001", "chr1:10-20", "NA") %in% pooled_assign$feature_id)
)
cat("PASS: clean benchmark reproduces reference assignments, preserves IDs, and reports pooled + per-arm\n")

# ---------------------------------------------------------------------------
# 2. Pilot mode settings and convergence warning capture.
# ---------------------------------------------------------------------------
assert_ok(
  run_script("benchmarks/compare.R", c(run_a, "1", "tcp", "--pilot-size=40")),
  "benchmark pilot mode override"
)
runs_pilot <- read.delim(file.path(run_a, "benchmark", "runs.tsv"),
                         colClasses = c(scope = "character", group = "character",
                                        method = "character", pilot_mode = "character",
                                        warnings = "character"),
                         quote = "", na.strings = "NA")
stopifnot(
  all(runs_pilot$pilot_mode == "pilot"),
  all(runs_pilot$pilot_size == 40L)
)

# Force real kmeans convergence warnings in pilot mode: some pilot starts do not
# converge in 3 iterations while the winning start converges and refines cleanly.
set.seed(123L)
n_warn <- 220L
ss_w <- data.frame(sample = sprintf("w%02d", 1:12),
                   group = "A",
                   time = rep(c(0, 1, 2, 3), each = 3),
                   stringsAsFactors = FALSE)
vals_w <- matrix(rnorm(n_warn * 12L), nrow = n_warn, ncol = 12L,
                 dimnames = list(sprintf("w%04d", seq_len(n_warn)), ss_w$sample))
design_w <- timecoursePatterns:::.design(vals_w, ss_w, "shared")
stats_w <- data.frame(
  feature_id = rownames(vals_w), group = "A",
  baseMean = 100, stat = 20, pvalue = 1e-4, padj = 1e-3, range = 2.0,
  stringsAsFactors = FALSE
)
test_w <- structure(
  list(statistics = stats_w, values = vals_w, design = design_w,
       settings = list(min_mean = 10, baseline = "shared", batch = NULL,
                       transform = "vst", normalization = "median_of_ratios", DESeq2 = "test"),
       filtered_ids = character(), size_factors = list(transform = rep(1, 12), arms = list(A = rep(1, 12)))),
  class = "timecourse_test"
)
fit_w <- suppressWarnings(cluster_dynamic(test_w, k = 10L, resamples = 0L, seed = 11L,
                                          nstart = 20L, iter_max = 3L, pilot_size = 200L))
run_warn <- file.path(tmp, "run_warn")
save_validated_run(run_warn, test_w, fit_w)
assert_ok(
  run_script("benchmarks/compare.R", c(run_warn, "1", "tcp", "--scope=pooled")),
  "pilot mode with low iter_max warning capture"
)
runs_warn <- read.delim(file.path(run_warn, "benchmark", "runs.tsv"),
                        colClasses = c(pilot_mode = "character", warnings = "character"),
                        quote = "", na.strings = "NA")
stopifnot(
  runs_warn$pilot_mode == "pilot",
  runs_warn$pilot_size == 200L,
  runs_warn$n_warnings > 0L,
  grepl("did not converge", runs_warn$warnings, fixed = TRUE)
)
cat("PASS: pilot settings and convergence warnings recorded in runs.tsv\n")

# Reproduce an alternative fit in both scopes and catch metadata drift.
alt <- test_w
alt$settings$engine <- "edgeR"
alt$settings$edgeR <- "fixture"
fit_alt <- cluster_dynamic(alt, k = 3L, method = "rare")
run_alt <- file.path(tmp, "run_alt")
save_validated_run(run_alt, alt, fit_alt)
assert_ok(run_script("benchmarks/compare.R", c(run_alt, "1", "tcp")),
          "alternative clustering method")
runs_alt <- read.delim(file.path(run_alt, "benchmark", "runs.tsv"))
stopifnot(all(runs_alt$tcp_method == "rare"), all(runs_alt$count_engine == "edgeR"),
          all(runs_alt$ari_stored == 1))
path_alt <- file.path(run_alt, "manifest.json")
manifest_alt <- jsonlite::read_json(path_alt)
for (field in c("method", "engine")) {
  bad <- manifest_alt
  bad$settings[[field]] <- "changed"
  jsonlite::write_json(bad, path_alt, auto_unbox = TRUE, digits = NA)
  assert_error(validate_run(run_alt), "Manifest count engine or clustering method",
               paste("reject changed", field))
}

# ---------------------------------------------------------------------------
# 3. Constant selected rows and explicit assignment coverage reporting.
# ---------------------------------------------------------------------------
test_const <- test_w
test_const$values[1L, ] <- 5.0
test_const$statistics$range[1L] <- 0.0
fit_const <- cluster_dynamic(test_const, k = 3L, min_range = 0, resamples = 0L, seed = 42L, nstart = 5L)
stopifnot(sum(fit_const$assignments$status == "constant") == 1L)
run_const <- file.path(tmp, "run_const")
save_validated_run(run_const, test_const, fit_const)
assert_ok(
  run_script("benchmarks/compare.R", c(run_const, "1", "ward")),
  "benchmark with constant selected row"
)
runs_const <- read.delim(file.path(run_const, "benchmark", "runs.tsv"), quote = "")
assign_const <- read.delim(file.path(run_const, "benchmark", "assignments.tsv"),
                           colClasses = c(feature_id = "character", status = "character"),
                           quote = "")
stopifnot(
  all(runs_const$n_constant == 1L),
  all(runs_const$assigned == runs_const$n - 1L),
  all(runs_const$n_unassigned == 1L),
  all(abs(runs_const$coverage - (runs_const$n - 1L) / runs_const$n) < 1e-12),
  all(abs(runs_const$varying_coverage - 1) < 1e-12),
  all(is.na(assign_const$tcp_1[assign_const$status == "constant"])),
  all(is.na(assign_const$ward_1[assign_const$status == "constant"]))
)
cat("PASS: constant rows and coverage reported accurately\n")

# ---------------------------------------------------------------------------
# 4. Regression tests: Mixing two runs fails clearly.
# ---------------------------------------------------------------------------
run_b <- file.path(tmp, "run_b")
run_c <- file.path(tmp, "run_c")
assert_ok(run_script("demo/run_package.R", c(input_a, run_b, "3", "0", "99")), "clean run_b (seed 99)")
assert_ok(run_script("demo/run_package.R", c(input_c, run_c, "3", "0", "42")), "clean run_c (different counts)")

# 4a: Swap patterns.rds from run_b into run_a (keeping run_a's manifest.json).
mix_a <- file.path(tmp, "mix_manifest_swap")
copy_dir(run_a, mix_a)
invisible(file.copy(file.path(run_b, "patterns.rds"), file.path(mix_a, "patterns.rds"), overwrite = TRUE))
assert_fail(
  run_script("benchmarks/compare.R", c(mix_a, "1", "ward")),
  "Checksum mismatch",
  "mixed runs with manifest fails on checksum"
)

# 4b: Mix run_a test.rds + run_b patterns.rds without manifest (same dataset, different runs).
mix_b <- file.path(tmp, "mix_no_manifest_run_id")
dir.create(mix_b)
invisible(file.copy(file.path(run_a, "test.rds"), file.path(mix_b, "test.rds")))
invisible(file.copy(file.path(run_b, "patterns.rds"), file.path(mix_b, "patterns.rds")))
assert_fail(
  run_script("benchmarks/compare.R", c(mix_b, "1", "ward")),
  "Missing completion manifest",
  "mixed unmanifested run rejected by default"
)
assert_fail(
  run_script("benchmarks/compare.R", c(mix_b, "1", "ward", "--allow-legacy")),
  "Mixed runs detected",
  "mixed runs with run_id mismatch rejected even under --allow-legacy"
)

# 4c: Strip run_id/test_sha256 from run_c test.rds + run_a patterns.rds (legacy mixed runs).
mix_c <- file.path(tmp, "mix_legacy_stripped")
dir.create(mix_c)
t_c <- readRDS(file.path(run_c, "test.rds"))
f_a <- readRDS(file.path(run_a, "patterns.rds"))
attr(t_c, "run_id") <- NULL
attr(f_a, "run_id") <- NULL
attr(f_a, "test_sha256") <- NULL
saveRDS(t_c, file.path(mix_c, "test.rds"))
saveRDS(f_a, file.path(mix_c, "patterns.rds"))
assert_fail(
  run_script("benchmarks/compare.R", c(mix_c, "1", "ward", "--allow-legacy")),
  "Size factors differ between test.rds and patterns.rds",
  "stripped legacy mixed runs rejected by structural validation"
)

# 4d: Structural tamper tests (duplicate keys, selected ID mismatch, time grid, values).
legacy_base <- file.path(tmp, "legacy_base")
dir.create(legacy_base)
t_a <- readRDS(file.path(run_a, "test.rds"))
attr(t_a, "run_id") <- NULL
saveRDS(t_a, file.path(legacy_base, "test.rds"))
saveRDS(f_a, file.path(legacy_base, "patterns.rds"))

tamper_dup <- file.path(tmp, "tamper_dup")
copy_dir(legacy_base, tamper_dup)
f_dup <- f_a
f_dup$assignments$feature_id[2L] <- f_dup$assignments$feature_id[1L]
f_dup$assignments$group[2L] <- f_dup$assignments$group[1L]
saveRDS(f_dup, file.path(tamper_dup, "patterns.rds"))
assert_error(validate_run(tamper_dup, allow_legacy = TRUE), "Duplicate", "duplicate feature-arm key rejected")

tamper_grid <- file.path(tmp, "tamper_grid")
copy_dir(legacy_base, tamper_grid)
f_grid <- f_a
f_grid$times <- f_grid$times + 1
saveRDS(f_grid, file.path(tamper_grid, "patterns.rds"))
assert_error(validate_run(tamper_grid, allow_legacy = TRUE), "Time grid mismatch", "mismatched time grid rejected")

tamper_sel <- file.path(tmp, "tamper_sel")
copy_dir(legacy_base, tamper_sel)
f_sel <- f_a
f_sel$assignments <- f_sel$assignments[-1L, , drop = FALSE]
saveRDS(f_sel, file.path(tamper_sel, "patterns.rds"))
assert_error(validate_run(tamper_sel, allow_legacy = TRUE), "Selected feature-arm IDs", "selected ID mismatch rejected")

tamper_vals <- file.path(tmp, "tamper_vals")
copy_dir(legacy_base, tamper_vals)
t_mod <- t_a
t_mod$values <- t_mod$values + 1.0
saveRDS(t_mod, file.path(tamper_vals, "test.rds"))
assert_error(validate_run(tamper_vals, allow_legacy = TRUE), "Stored profile means", "mismatched test$values rejected")

# ---------------------------------------------------------------------------
# 5. Regression tests: Interrupted rerun after testing fails clearly.
# ---------------------------------------------------------------------------
rerun_fail <- file.path(tmp, "rerun_fail")
copy_dir(run_a, rerun_fail)
# k = 99999 succeeds through test_timecourse() and fails in cluster_dynamic().
res_interrupted <- run_script("demo/run_package.R", c(input_a, rerun_fail, "99999", "0", "42"))
assert_fail(res_interrupted, "Reduce k", "rerun interrupted after testing exits non-zero")

manifest_int <- jsonlite::fromJSON(file.path(rerun_fail, "manifest.json"), simplifyVector = TRUE)
stopifnot(
  identical(manifest_int$status, "in_progress"),
  identical(manifest_int$stage, "clustering"),
  length(list.files(rerun_fail, pattern = "^\\.staging_", all.files = TRUE)) == 0L
)
assert_fail(
  run_script("benchmarks/compare.R", c(rerun_fail, "1", "ward")),
  "Incomplete run",
  "benchmark rejects interrupted rerun"
)
assert_fail(
  run_script("benchmarks/compare.R", c(rerun_fail, "1", "ward", "--allow-legacy")),
  "Incomplete run",
  "--allow-legacy cannot bypass an in_progress manifest"
)

# 5b: Leftover staging directory from a hard-killed process is rejected.
killed_dir <- file.path(tmp, "killed_staging")
copy_dir(run_a, killed_dir)
dir.create(file.path(killed_dir, ".staging_killed"))
assert_fail(
  run_script("benchmarks/compare.R", c(killed_dir, "1", "ward")),
  "unfinished staging files",
  "leftover staging directory rejected"
)

# 5c: Fresh directory with only test.rds (no patterns.rds or manifest).
partial_fresh <- file.path(tmp, "partial_fresh")
dir.create(partial_fresh)
invisible(file.copy(file.path(run_a, "test.rds"), file.path(partial_fresh, "test.rds")))
assert_fail(
  run_script("benchmarks/compare.R", c(partial_fresh, "1", "ward")),
  "Missing completion manifest",
  "fresh partial run rejected by default"
)
assert_fail(
  run_script("benchmarks/compare.R", c(partial_fresh, "1", "ward", "--allow-legacy")),
  "Incomplete legacy run",
  "fresh partial run rejected under --allow-legacy"
)

# 5d: Clean rerun recovers an interrupted directory.
assert_ok(
  run_script("demo/run_package.R", c(input_a, rerun_fail, "3", "2", "42")),
  "clean rerun recovers interrupted directory"
)
assert_ok(
  run_script("benchmarks/compare.R", c(rerun_fail, "1", "ward")),
  "benchmark succeeds after recovery"
)

# ---------------------------------------------------------------------------
# 6. Older saved (legacy) run handling.
# ---------------------------------------------------------------------------
assert_fail(
  run_script("benchmarks/compare.R", c(legacy_base, "1", "ward")),
  "--allow-legacy",
  "older unmanifested run requires --allow-legacy"
)
assert_ok(
  run_script("benchmarks/compare.R", c(legacy_base, "1", "ward", "--allow-legacy")),
  "valid legacy run succeeds with --allow-legacy"
)

# ---------------------------------------------------------------------------
# 7. 5,000-row pairwise guard remains enforced.
# ---------------------------------------------------------------------------
set.seed(5005L)
n_big <- 5005L
vals_big <- matrix(rnorm(n_big * 12L), nrow = n_big, ncol = 12L,
                   dimnames = list(sprintf("b%05d", seq_len(n_big)), ss_w$sample))
design_big <- timecoursePatterns:::.design(vals_big, ss_w, "shared")
stats_big <- data.frame(
  feature_id = rownames(vals_big), group = "A",
  baseMean = 100, stat = 20, pvalue = 1e-4, padj = 1e-3, range = 2.0,
  stringsAsFactors = FALSE
)
test_big <- structure(
  list(statistics = stats_big, values = vals_big, design = design_big,
       settings = list(min_mean = 10, baseline = "shared", batch = NULL,
                       transform = "vst", normalization = "median_of_ratios", DESeq2 = "test"),
       filtered_ids = character(), size_factors = list(transform = rep(1, 12), arms = list(A = rep(1, 12)))),
  class = "timecourse_test"
)
fit_big <- cluster_dynamic(test_big, k = 3L, resamples = 0L, seed = 42L, nstart = 2L, pilot_size = 500L)
run_big <- file.path(tmp, "run_big")
save_validated_run(run_big, test_big, fit_big)
assert_fail(
  run_script("benchmarks/compare.R", c(run_big, "1", "ward")),
  "5,000",
  "5,000-row pairwise guard rejects Ward"
)
assert_ok(
  run_script("benchmarks/compare.R", c(run_big, "1", "tcp", "--scope=pooled")),
  "5,000-row run succeeds with tcp alone in pilot mode"
)

cat("All benchmark integrity regression tests passed.\n")
