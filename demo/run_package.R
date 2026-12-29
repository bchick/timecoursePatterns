# Run from the repository root. Stage outputs and commit a completion manifest
# last so interrupted reruns cannot leave stale patterns beside a new test.
library(timecoursePatterns)

.script_dir <- function() {
  raw <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", raw, value = TRUE)
  if (length(hit)) dirname(normalizePath(sub("^--file=", "", hit[1L]), mustWork = FALSE)) else getwd()
}
source(file.path(.script_dir(), "..", "benchmarks", "lib", "integrity.R"))

raw_args <- commandArgs(trailingOnly = TRUE)
flag_args <- grep("^--", raw_args, value = TRUE)
pos_args <- grep("^--", raw_args, value = TRUE, invert = TRUE)

opt <- list(
  pilot_size = NULL,
  fdr = 0.01,
  min_range = 0.5,
  nstart = 25L,
  iter_max = 100L,
  selection = "silhouette",
  min_mean = 10
)

for (flag in flag_args) {
  if (grepl("^--pilot-size=", flag)) {
    val <- sub("^--pilot-size=", "", flag)
    opt$pilot_size <- if (tolower(val) %in% c("null", "full", "none")) NULL else as.integer(val)
  } else if (grepl("^--fdr=", flag)) {
    opt$fdr <- as.numeric(sub("^--fdr=", "", flag))
  } else if (grepl("^--min-range=", flag)) {
    opt$min_range <- as.numeric(sub("^--min-range=", "", flag))
  } else if (grepl("^--nstart=", flag)) {
    opt$nstart <- as.integer(sub("^--nstart=", "", flag))
  } else if (grepl("^--iter-max=", flag)) {
    opt$iter_max <- as.integer(sub("^--iter-max=", "", flag))
  } else if (grepl("^--min-mean=", flag)) {
    opt$min_mean <- as.numeric(sub("^--min-mean=", "", flag))
  } else if (grepl("^--selection=", flag)) {
    opt$selection <- sub("^--selection=", "", flag)
  } else {
    stop("Unknown option: ", flag)
  }
}

if (!length(pos_args)) pos_args <- c("demo", "results_package/demo", "10", "20", "2298")
if (length(pos_args) < 2L || length(pos_args) > 5L) {
  stop("Usage: run_package.R INPUT_DIR OUTPUT_DIR [K[,K...]] [RESAMPLES] [SEED] [--pilot-size=N] [--fdr=X] [--min-range=X] [--nstart=N] [--iter-max=N] [--min-mean=X] [--selection=silhouette|stability]")
}

input <- pos_args[1]
out <- pos_args[2]
k <- if (length(pos_args) >= 3L) as.numeric(strsplit(pos_args[3], ",", fixed = TRUE)[[1]]) else 10
resamples <- if (length(pos_args) >= 4L) as.numeric(pos_args[4]) else 0
seed <- if (length(pos_args) >= 5L) as.numeric(pos_args[5]) else 42

paths <- c(counts = file.path(input, "counts.tsv"),
           samplesheet = file.path(input, "samplesheet.tsv"))
dat <- read_timecourse(paths[["counts"]], paths[["samplesheet"]])

input_records <- lapply(names(paths), function(nm) {
  rec <- .file_record(paths[[nm]], display_name = paths[[nm]])
  list(path = paths[[nm]], sha256 = rec$sha256, bytes = rec$bytes)
})
names(input_records) <- names(paths)

dir.create(out, showWarnings = FALSE, recursive = TRUE)
run_id <- .new_run_id()
requested_settings <- list(
  k_requested = as.integer(k),
  resamples = as.integer(resamples),
  seed = as.integer(seed),
  nstart = as.integer(opt$nstart),
  iter_max = as.integer(opt$iter_max),
  fdr = as.numeric(opt$fdr),
  min_range = as.numeric(opt$min_range),
  min_mean = as.numeric(opt$min_mean),
  selection = as.character(opt$selection),
  pilot_size = opt$pilot_size
)

# Mark any existing or new output directory in_progress before running so an
# interrupted rerun cannot silently pass validation against prior artifacts.
.write_json_atomic(
  .build_in_progress_manifest(run_id, "demo/run_package.R", input_records,
                              requested_settings, stage = "testing"),
  file.path(out, "manifest.json")
)

stage <- tempfile(pattern = ".staging_", tmpdir = out)
dir.create(stage, recursive = TRUE)

tryCatch({
  test_time <- system.time(
    test <- test_timecourse(dat$counts, dat$samples, min_mean = opt$min_mean)
  )
  attr(test, "run_id") <- run_id
  test_stage <- file.path(stage, "test.rds")
  saveRDS(test, test_stage)
  test_rec <- .file_record(test_stage, display_name = "test.rds")

  .write_json_atomic(
    .build_in_progress_manifest(run_id, "demo/run_package.R", input_records,
                                requested_settings, stage = "clustering",
                                test_elapsed_s = test_time[["elapsed"]]),
    file.path(out, "manifest.json")
  )

  fit_time <- system.time(
    fit <- cluster_dynamic(test, k = k, fdr = opt$fdr, min_range = opt$min_range,
                           seed = seed, resamples = resamples,
                           nstart = opt$nstart, iter_max = opt$iter_max,
                           selection = opt$selection, pilot_size = opt$pilot_size)
  )
  attr(fit, "run_id") <- run_id
  attr(fit, "test_sha256") <- test_rec$sha256
  fit_stage <- file.path(stage, "patterns.rds")
  saveRDS(fit, fit_stage)
  fit_rec <- .file_record(fit_stage, display_name = "patterns.rds")

  print(fit)
  print(fit$diagnostics, row.names = FALSE)

  write_tsv <- function(x, name) {
    write.table(x, file.path(stage, paste0(name, ".tsv")), quote = FALSE, sep = "\t", row.names = FALSE)
  }
  artifact_names <- c("statistics.tsv", "assignments.tsv", "clusters.tsv",
                      "diagnostics.tsv", "centers.tsv", "trajectories.pdf", "run.txt")
  for (name in c("statistics", "assignments", "clusters", "diagnostics")) {
    write_tsv(fit[[name]], name)
  }
  write_tsv(data.frame(cluster = fit$clusters$cluster, fit$centers, check.names = FALSE), "centers")

  arms <- names(test$design$grid)
  has_comparison <- length(arms) == 2L
  if (has_comparison) {
    write_tsv(compare_arms(fit, arms[1], arms[2]), "comparison")
    artifact_names <- c(artifact_names, "comparison.tsv")
  }

  cols <- ceiling(sqrt(nrow(fit$centers)))
  pdf(file.path(stage, "trajectories.pdf"), width = cols * 3.6,
      height = ceiling(nrow(fit$centers) / cols) * 2.8)
  plot(fit)
  invisible(dev.off())

  writeLines(c(paste("run_id:", run_id),
               capture.output(print(tools::md5sum(unname(paths)))),
               capture.output(print(fit$settings)), "DESeq2 including transformation",
               capture.output(print(test_time)), "Clustering including resampling",
               capture.output(print(fit_time)), capture.output(sessionInfo())),
             file.path(stage, "run.txt"))

  artifact_records <- lapply(artifact_names, function(f) {
    .file_record(file.path(stage, f), display_name = f)
  })
  names(artifact_records) <- artifact_names

  manifest <- .build_complete_manifest(
    run_id = run_id,
    producer = "demo/run_package.R",
    input_records = input_records,
    test = test,
    fit = fit,
    object_records = list(test = test_rec, patterns = fit_rec),
    artifact_records = artifact_records,
    timings = list(test_elapsed_s = unname(test_time[["elapsed"]]),
                   cluster_elapsed_s = unname(fit_time[["elapsed"]]))
  )
  .write_json_atomic(manifest, file.path(stage, "manifest.json"))

  # Commit staged outputs atomically. Remove stale comparison.tsv if switching to
  # a non-two-arm run, and move manifest.json last so completion is atomic.
  if (!has_comparison && file.exists(file.path(out, "comparison.tsv"))) {
    unlink(file.path(out, "comparison.tsv"))
  }
  staged_files <- c("test.rds", "patterns.rds", artifact_names)
  for (f in staged_files) {
    if (!file.rename(file.path(stage, f), file.path(out, f))) {
      stop("Failed to commit staged file: ", f)
    }
  }
  if (!file.rename(file.path(stage, "manifest.json"), file.path(out, "manifest.json"))) {
    stop("Failed to commit completion manifest.")
  }
  unlink(stage, recursive = TRUE)
  # Clean up any leftover staging directories from previously killed runs.
  old_stages <- list.files(out, pattern = "^\\.staging_", all.files = TRUE, full.names = TRUE)
  if (length(old_stages)) unlink(old_stages, recursive = TRUE)
}, finally = {
  if (dir.exists(stage)) unlink(stage, recursive = TRUE)
})
