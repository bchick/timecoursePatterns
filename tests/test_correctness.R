#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Tier 3: does timecoursePatterns recover trajectory classes it has never seen?
#
#   Rscript tests/test_correctness.R
#   CLUSTER_METHOD=kmeans Rscript tests/test_correctness.R
#
# CLUSTER_METHOD sets cluster.method (default degpatterns). The assertions are
# the same for every method; each has its own golden table.
#
# Tiers 1 and 2 check that the pipeline runs and keeps reproducing itself.
# Neither can tell you whether the answer is right, because neither knows what
# the answer should be. This tier does: it simulates counts from five known
# trajectory shapes plus a flat background, runs the whole workflow, and
# compares what came back against what went in.
#
# The design is deliberately two arms sharing one unstimulated baseline. That
# is the pipeline's headline feature and the bundled demo, being a single-arm
# timecourse, does not exercise it at all.
#
# Golden summary tables are diffed; regenerate with UPDATE_GOLDEN=1.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(stats)
})

REPO <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=",
  commandArgs(trailingOnly = FALSE), value = TRUE)[1])), ".."), mustWork = FALSE)
if (is.na(REPO) || !dir.exists(file.path(REPO, "workflow"))) REPO <- normalizePath(".")
setwd(REPO)

source("tests/helpers/simulate.R")

P <- 0L; F <- 0L
ok <- function(msg) { cat(sprintf("  PASS %s\n", msg)); P <<- P + 1L }
no <- function(msg) { cat(sprintf("  FAIL %s\n", msg)); F <<- F + 1L }
chk <- function(cond, msg) if (isTRUE(cond)) ok(msg) else no(msg)
grp <- function(msg) cat(sprintf("\n%s\n", msg))

# Adjusted Rand index. mclust has one, but computing it here keeps the tier's
# only dependency the pipeline itself.
adj_rand <- function(a, b) {
  tab <- table(a, b)
  n <- sum(tab)
  cn <- function(x) sum(choose(x, 2))
  idx <- cn(as.vector(tab))
  ea <- cn(rowSums(tab)); eb <- cn(colSums(tab))
  exp <- ea * eb / choose(n, 2)
  mx <- (ea + eb) / 2
  (idx - exp) / (mx - exp)
}

# Deliberately NOT under tempdir(): R removes its own temporary directory when
# the session ends, and quit() does not run on.exit handlers, so a sandbox
# placed there is gone before anyone can look at it. Cleanup is explicit,
# in finish() below.
# Separate runners can share /tmp while reusing the same process ID.
sandbox <- tempfile("timecoursePatterns-tier3-", tmpdir = dirname(tempdir()))
stopifnot(dir.create(sandbox))

finish <- function() {
  if (F == 0L && !identical(Sys.getenv("KEEP_SANDBOX"), "1")) {
    unlink(sandbox, recursive = TRUE)
  } else {
    cat(sprintf("\nSandbox kept: %s\n", sandbox))
  }
  cat(sprintf("\n----------------------------------------\n%d passed, %d failed\n", P, F))
  quit(status = as.integer(F > 0))
}

CLUSTER_METHOD <- Sys.getenv("CLUSTER_METHOD", "degpatterns")
cat(sprintf("timecoursePatterns tier 3: recovery of known trajectory classes (cluster.method: %s)\n",
            CLUSTER_METHOD))
grp("Simulating")
sim <- simulate(file.path(sandbox, "data"))
cat(sprintf("  %d features (%d per dynamic shape, %d flat), %d libraries, %d timepoints\n",
            length(sim$truth), SIM$n_per_shape, SIM$n_flat, nrow(sim$meta), length(SIM$times)))
cat(sprintf("  two arms sharing %d baseline libraries\n", sum(sim$meta$group == "shared")))

cfg <- file.path(sandbox, "config.yaml")
writeLines(c(
  "input:",
  sprintf("  samplesheet: %s", file.path(sandbox, "data", "samplesheet.tsv")),
  sprintf("  counts: %s", file.path(sandbox, "data", "counts.tsv")),
  "  features: null",
  "  baseline_group: shared",
  "  time_unit: min",
  "output:",
  sprintf("  dir: %s", file.path(sandbox, "results")),
  "cluster:",
  sprintf("  method: %s", CLUSTER_METHOD),
  "report:",
  "  title: \"timecoursePatterns tier 3\""
), cfg)

grp("Running the workflow")
runner <- if (nzchar(Sys.getenv("CONDA_PREFIX"))) character(0) else c("pixi", "run", "--frozen")
cmd <- c(runner, "snakemake", "--configfile", cfg, "-j", "4")
logf <- file.path(sandbox, "run.log")
st <- system2(cmd[1], cmd[-1], stdout = logf, stderr = logf)
if (st != 0) {
  cat(paste(tail(readLines(logf), 30), collapse = "\n"), "\n")
  no("pipeline completed"); finish()
}
ok("pipeline completed")

res_dir <- file.path(sandbox, "results")
arms <- c("A", "B")

# --- 1. are the flat features excluded? ------------------------------------
grp("Dynamic selection separates real shapes from flat noise")
selected_ids <- list()
for (arm in arms) {
  d <- read.delim(gzfile(file.path(res_dir, "differential", sprintf("%s_results.tsv.gz", arm))),
                  stringsAsFactors = FALSE)
  d$truth <- sim$truth[d$feature_id]
  d$dynamic <- as.logical(d$dynamic)
  selected_ids[[arm]] <- d$feature_id[d$dynamic]
  flat <- d[d$truth == "Flat", ]
  real <- d[d$truth != "Flat", ]
  fpr <- mean(flat$dynamic)
  tpr <- mean(real$dynamic)
  cat(sprintf("  arm %s: true positive rate %.3f, false positive rate %.3f\n", arm, tpr, fpr))
  # Observed at calibration: arm A fpr 0.000, tpr 1.000; arm B fpr 0.000, tpr 1.000.
  chk(fpr <= 0.05, sprintf("arm %s: flat features rarely called dynamic (%.3f <= 0.05)", arm, fpr))
  chk(tpr >= 0.80, sprintf("arm %s: real shapes usually called dynamic (%.3f >= 0.80)", arm, tpr))
}

# --- 2. does the clustering recover the shapes? ----------------------------
#
# What this can and cannot assert.
#
# degPatterns chooses its own number of clusters, by cutting the diana tree at
# the divisive coefficient, and on this simulation it returns three: it merges
# Transient with Transient Increasing, and Sustained with Late Increasing.
# Those pairs correlate strongly once each feature is z-scored, so the merge
# is a defensible reading of the data rather than a defect, and it does not
# go away by lowering minc or by setting n_clusters (nClusters sets the cut,
# but minc then drops the undersized groups it creates).
#
# So this tier does NOT assert that each of the five shapes comes back under
# its own name. That would be asserting a fiction. It asserts the properties
# the method does guarantee, which are the ones that matter scientifically:
# a rising feature is never called falling, and no recovered class is a
# random mixture. The confusion matrix is printed either way, so a change in
# granularity is visible even when it does not trip an assertion.
grp("Recovered classes against ground truth")
INCREASING <- c("Transient Increasing", "Sustained Increasing", "Late Increasing")
summaries <- list()
for (arm in arms) {
  cl <- read.delim(file.path(res_dir, "clusters", sprintf("%s_clusters.tsv", arm)),
                   stringsAsFactors = FALSE)
  ids <- selected_ids[[arm]]
  chk(!anyDuplicated(cl$feature_id) && setequal(ids, cl$feature_id),
      sprintf("arm %s: every selected ID accounted for exactly once", arm))
  cl <- cl[cl$supercluster_label != "Unassigned", ]
  cl$truth <- sim$truth[cl$feature_id]
  cl <- cl[cl$truth != "Flat", ]

  ari <- adj_rand(cl$truth, cl$supercluster_label)
  n_rec <- length(unique(cl$supercluster_label))
  cat(sprintf("  arm %s: %d features, %d recovered classes, ARI %.3f\n",
              arm, nrow(cl), n_rec, ari))
  tab <- table(cl$truth, cl$supercluster_label)
  cat("\n  arm ", arm, ": ground truth (rows) against recovered label (columns)\n", sep = "")
  print(tab)
  cat("\n")

  # Observed at calibration: ARI 0.726 (arm A) and 0.720 (arm B). Floors sit
  # below that so noise cannot make the suite flap, while a real regression
  # in clustering or labelling still trips them.
  chk(ari >= 0.65, sprintf("arm %s: ARI %.3f >= 0.65", arm, ari))
  chk(n_rec >= 3 && n_rec <= 8,
      sprintf("arm %s: recovered class count %d in range 3 to 8", arm, n_rec))

  # Direction fidelity. The one thing that must never happen: a feature whose
  # accessibility rises being placed in a class named for falling, or the
  # reverse. This is what a user actually acts on.
  rising <- cl[cl$truth %in% INCREASING, ]
  falling <- cl[cl$truth == "Decreasing", ]
  bad_rise <- sum(grepl("Decreasing", rising$supercluster_label, fixed = TRUE))
  bad_fall <- sum(grepl("Increasing", falling$supercluster_label, fixed = TRUE))
  chk(bad_rise == 0,
      sprintf("arm %s: no rising feature landed in a Decreasing class (%d of %d)",
              arm, bad_rise, nrow(rising)))
  chk(bad_fall == 0,
      sprintf("arm %s: no falling feature landed in an Increasing class (%d of %d)",
              arm, bad_fall, nrow(falling)))

  # Purity, measured against the shape FAMILY rather than the individual
  # shape. Measuring against individual shapes cannot work here: the two
  # shapes degPatterns merges are simulated in equal numbers, so an entirely
  # defensible merge scores exactly 0.50 and is indistinguishable from a coin
  # flip. Grouping the five shapes into the three families the method is
  # actually claiming to separate puts the question the right way round: a
  # class may mix Transient with Transient Increasing, but it must not mix
  # either with something that falls.
  fam <- c(Decreasing = "falls", Transient = "spikes",
           `Transient Increasing` = "spikes",
           `Sustained Increasing` = "rises", `Late Increasing` = "rises")
  ftab <- table(fam[cl$truth], cl$supercluster_label)
  fpurity <- apply(ftab, 2, function(c) max(c) / sum(c))
  worst <- min(fpurity)
  chk(worst >= 0.95,
      sprintf("arm %s: least pure recovered class is %.0f%% one shape family (>= 95%%)",
              arm, 100 * worst))
  # Fine-grained purity is reported but not asserted, so that a change in
  # clustering granularity is visible without failing the suite.
  cat(sprintf("  arm %s: per-class purity against individual shapes: %s\n",
              arm, paste(sprintf("%s=%.2f", colnames(tab),
                                 apply(tab, 2, function(c) max(c) / sum(c))),
                         collapse = ", ")))

  # Informational: which shapes, if any, came back under their own name.
  named <- intersect(rownames(tab), colnames(tab))
  exact <- vapply(named, function(sh) tab[sh, sh] == max(tab[sh, ]), logical(1))
  cat(sprintf("  arm %s: %d of %d shapes recovered under their own name (%s)\n\n",
              arm, sum(exact), nrow(tab),
              if (any(exact)) paste(named[exact], collapse = ", ") else "none"))

  summaries[[arm]] <- data.frame(
    arm = arm, truth = rownames(tab),
    recovered = colnames(tab)[apply(tab, 1, which.max)],
    purity = round(apply(tab, 1, max) / rowSums(tab), 3))
}

# --- 4. the shared baseline and the cross-arm table ------------------------
grp("Shared baseline and cross-arm comparison")
ct <- read.delim(file.path(res_dir, "clusters", "cross_arm_crosstab.tsv"),
                 stringsAsFactors = FALSE)
chk(all(c("arm_a", "class_a", "arm_b", "class_b", "n") %in% colnames(ct)),
    "cross-arm crosstab has the expected columns")
chk(nrow(ct) > 0, sprintf("cross-arm crosstab is populated (%d cells)", nrow(ct)))
lib <- read.delim(file.path(res_dir, "qc", "library_sizes.tsv"), stringsAsFactors = FALSE)
chk(sum(lib$group == "shared") == SIM$n_reps,
    sprintf("the %d baseline libraries appear once, not once per arm", SIM$n_reps))

# --- 5. golden summary ------------------------------------------------------
grp("Golden summary")
gold_dir <- file.path(REPO, "tests", "golden")
dir.create(gold_dir, recursive = TRUE, showWarnings = FALSE)
gold <- file.path(gold_dir, if (CLUSTER_METHOD == "degpatterns") "tier3_recovery.tsv" else
                  sprintf("tier3_recovery_%s.tsv", CLUSTER_METHOD))
# Row names must be dropped before comparing. rbind() of the per-arm frames
# produces names like "A.Decreasing", while the same table read back from TSV
# is numbered 1..n, and all.equal() compares row names too: the golden would
# fail on every run while the numbers were identical.
now <- do.call(rbind, summaries)
rownames(now) <- NULL
if (identical(Sys.getenv("UPDATE_GOLDEN"), "1") || !file.exists(gold)) {
  write.table(now, gold, sep = "\t", quote = FALSE, row.names = FALSE)
  cat(sprintf("  %s golden: %s\n",
              if (file.exists(gold)) "updated" else "created", basename(gold)))
} else {
  before <- read.delim(gold, stringsAsFactors = FALSE)
  rownames(before) <- NULL
  if (isTRUE(all.equal(before, now, tolerance = 0.05))) {
    ok("golden recovery table matches")
  } else {
    no("golden recovery table differs. If intended: UPDATE_GOLDEN=1 Rscript tests/test_correctness.R")
    print(before); print(now)
  }
}

finish()
