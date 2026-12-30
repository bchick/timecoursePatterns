# Verify the curated tables without fetching data or installing competitors.
args <- commandArgs(TRUE)
stopifnot(length(args) <= 1L)
root <- if (length(args)) args[1] else "benchmarks/results/investigations"
read <- function(name, key, n) {
  x <- read.delim(file.path(root, paste0(name, ".tsv")), stringsAsFactors = FALSE)
  stopifnot(nrow(x) == n, !anyNA(x[key]), !anyDuplicated(x[key]))
  x
}
a <- read("calibration", c("seed", "method"), 272L * 4L)
stopifnot(setequal(a$method, c("package", "deseq_bh", "known_lrt", "qlf")),
          all(table(a$seed, a$method) == 1L),
          all(table(a$scenario, a$method)["null", ] == 192L),
          all(a$available <= a$tested), all(a$tp >= 0 & a$tp <= a$signals),
          all(a$fp >= 0 & a$fp + a$tp <= a$before_range & a$before_range <= a$available),
          all((a$signals == 0) == (a$scenario == "null")),
          isTRUE(all.equal(a$fdp, a$fp / pmax(1, a$tp + a$fp))))
design <- unique(a[c("reps", "times", "dispersion", "batch", "trial", "scenario", "seed", "tested")])
stopifnot(nrow(design) == 272L, all(with(design, table(reps, times, dispersion, batch)) == 17L))

p <- read("public", c("study", "arm"), 4L)
for (study_id in c("fission", "jazD")) {
  s <- read(paste0(study_id, "_split"), "sample", if (study_id == "jazD") 30L else 36L)
  first <- subset(s, !held)
  last <- subset(s, held)
  stopifnot(all(with(first, table(group, time)) == 2L), all(with(last, table(group, time)) == 1L),
            setequal(first$time, last$time), setequal(first$group, last$group),
            setequal(first$group, p$arm[p$study == study_id]))
  r <- subset(p, p$study == study_id)
  stopifnot(all(r$assigned >= r$projectable & r$projectable >= r$retained),
            all(r$both_assigned <= r$assigned & r$same_cluster <= r$both_assigned),
            all(r$either_selected + r$both_selected == sum(r$selected)),
            all(r$expected_agreement >= 0 & r$expected_agreement <= 1))
}
o <- read("ore1", c("group", "time", "held"), 20L)
stopifnot(all(is.finite(o$value)), all(o$gene == "ORE1"))
y <- read("sensitivity", c("held", "arm"), 6L)
stopifnot(all(y$overlap <= pmin(y$lrt, y$qlf)),
          all(y$lrt_retained <= y$lrt_projectable & y$lrt_projectable <= y$lrt),
          all(y$qlf_retained <= y$qlf_projectable & y$qlf_projectable <= y$qlf))
ref <- merge(subset(p, study == "fission"), subset(y, held == "r3"), by = "arm")
stopifnot(nrow(ref) == 2L, all(ref$selected == ref$lrt), all(ref$retained == ref$lrt_retained),
          all(ref$projectable == ref$lrt_projectable))

r <- read("rare", c("seed", "method", "outliers"), 480L)
stopifnot(all(with(r, table(rare, noise, outliers, method)) == 10L),
          all(r$hits >= 0 & r$hits <= pmin(r$size, r$rare)),
          isTRUE(all.equal(r$f1, 2 * r$hits / (r$rare + r$size))), all(abs(r$ari) <= 1))
key <- c("dataset", "draw", "seed", "method")
m <- read("methods", key, 396L)
b <- read("subsets", key, 40L)
stopifnot(all(is.na(m$truth_ari) == (m$dataset %in% c("fission", "jazD"))),
          all(with(m, table(method, seed)) == 22L),
          all(with(b, table(method, dataset)) == 10L))
for (x in list(m, b)) {
  stopifnot(all(x$assigned == x$n), all(x$seconds >= 0), all(abs(x$repeat_ari) <= 1),
            all(abs(x$seed_ari) <= 1), all(x$k_train == 5 & x$k_test == 5))
}
# Development build follow-ups on independent synthetic measurements
# and the exact public rows used by the previous matched comparison.
z <- read("rare_methods", c("seed", "method", "outliers", "reject"), 960L)
stopifnot(all(with(z, table(rare, noise, shape, outliers, method, reject)) == 10L),
          all(z$hits >= 0 & z$hits <= pmin(z$size, z$rare)),
          isTRUE(all.equal(z$f1, 2 * z$hits / (z$rare + z$size))),
          all(is.finite(z$radius) & z$radius > 0), all(abs(z$ari) <= 1),
          all(z$coverage > 0 & z$coverage <= 1), all(z$coverage[!z$reject] == 1),
          all(z$rejected_noise >= 0 & z$rejected_noise <= z$outliers),
          all(z$rejected_noise[!z$reject] == 0))
u <- read("package_methods", c("dataset", "draw", "method"), 80L)
stopifnot(all(with(u, table(dataset, method)) == 10L),
          all(abs(u$repeat_ari) <= 1), all(u$n == 1000L),
          all(u$iter_max == ifelse(u$method == "fuzzy", 500L, 100L)))
b$method <- ifelse(b$method == "tcp", "kmeans", "medoids")
joined <- merge(u, b, by = c("dataset", "draw", "method"))
stopifnot(nrow(joined) == nrow(b),
          isTRUE(all.equal(joined$repeat_ari.x, joined$repeat_ari.y)))
cat("Verified calibration, sample splits, cross-arm coverage, rare F1 and matched comparisons.\n")
