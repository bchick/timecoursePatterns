# Match every method by row ID on the same matrices. Fit the validation
# rows independently, without reusing the training partition.
library(timecoursePatterns)
# Mfuzz uses cmeans and exprs from its attached dependencies.
suppressPackageStartupMessages(library(Mfuzz))
stopifnot(requireNamespace("TCseq"), requireNamespace("mclust"))
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 2:3, !file.exists(args[2]))
k <- 5L
methods <- c("tcp", "ward", "mfuzz", "tcseq_cm", "tcseq_km", "tcseq_pam")
run <- function(x, method, seed) {
  id <- rownames(x)
  stopifnot(!anyDuplicated(id), length(id) == nrow(x), all(is.finite(x)))
  z <- t(scale(t(x)))
  stopifnot(all(is.finite(z)))
  set.seed(seed)
  warnings <- character()
  start <- proc.time()[["elapsed"]]
  cl <- withCallingHandlers(switch(method,
    tcp = fit_trajectories(x, k, seed)$cluster,
    ward = cutree(hclust(dist(z), method = "ward.D2"), k),
    mfuzz = {
      eset <- Biobase::ExpressionSet(assayData = z)
      Mfuzz::mfuzz(eset, centers = k, m = Mfuzz::mestimate(eset))$cluster
    },
    tcseq_cm = TCseq::timeclust(z, algo = "cm", k = k, standardize = FALSE)@cluster,
    tcseq_km = TCseq::timeclust(z, algo = "km", k = k, standardize = FALSE,
                                nstart = 25, iter.max = 100)@cluster,
    tcseq_pam = TCseq::timeclust(z, algo = "pam", k = k, standardize = FALSE)@cluster
  ), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  elapsed <- proc.time()[["elapsed"]] - start
  stopifnot(length(cl) == nrow(x), !anyNA(cl), all(cl %in% seq_len(k)))
  if (!is.null(names(cl))) {
    stopifnot(setequal(names(cl), id))
    cl <- cl[id]
  }
  if (length(warnings)) message(method, " ", paste(unique(warnings), collapse = " / "))
  list(cl = as.integer(cl), seconds = elapsed, warnings = length(warnings))
}
compare <- function(dataset, draw, x, y, truth = NULL, candidates = methods, seeds = 42:44) {
  stopifnot(identical(dimnames(x), dimnames(y)))
  message(dataset, " draw ", draw)
  do.call(rbind, lapply(candidates, function(method) {
    ref <- NULL
    do.call(rbind, lapply(seeds, function(seed) {
      a <- run(x, method, seed)
      b <- run(y, method, seed)
      if (is.null(ref)) ref <<- a$cl
      data.frame(dataset, draw, seed, method, n = nrow(x), assigned = sum(!is.na(a$cl)),
                 k_train = length(unique(a$cl)), k_test = length(unique(b$cl)),
                 truth_ari = if (is.null(truth)) NA_real_ else mclust::adjustedRandIndex(truth, a$cl),
                 repeat_ari = mclust::adjustedRandIndex(a$cl, b$cl),
                 seed_ari = mclust::adjustedRandIndex(ref, a$cl),
                 seconds = a$seconds, warnings = a$warnings + b$warnings)
    }))
  }))
}
public_draw <- function(name, draw, ...) {
  pair <- readRDS(file.path(args[1], paste0(name, ".rds")))
  stopifnot(identical(dimnames(pair$train), dimnames(pair$test)))
  set.seed(187 + draw)
  i <- sample.int(nrow(pair$train), min(1000L, nrow(pair$train)))
  compare(name, draw, pair$train[i, ], pair$test[i, ], ...)
}
if (length(args) == 3L) {
  # Follow up the initial PAM comparison on alternative profile subsets.
  stopifnot(args[3] == "subsets")
  runs <- expand.grid(name = c("fission", "jazD"), draw = 2:11, stringsAsFactors = FALSE)
  raw <- lapply(seq_len(nrow(runs)), function(i) {
    public_draw(runs$name[i], runs$draw[i], candidates = c("tcp", "tcseq_pam"), seeds = 42)
  })
  write.table(do.call(rbind, raw), args[2], row.names = FALSE, sep = "\t", quote = FALSE)
  quit(status = 0)
}
public <- lapply(c("fission", "jazD"), public_draw, draw = 1L)
shapes <- rbind(0:5, 5:0, c(0, 0, 0, 1, 3, 5), c(0, 3, 5, 2, 1, 0), c(5, 2, 0, 1, 4, 5))
sim <- lapply(1:10, function(draw) {
  set.seed(92000 + draw)
  truth <- sample(rep(1:5, c(400, 250, 200, 100, 50)))
  z <- shapes[truth, ]
  dimnames(z) <- list(paste0("gene", seq_len(nrow(z))), paste0("t", 1:6))
  a <- matrix(rnorm(length(z)), nrow(z))
  b <- matrix(rnorm(length(z)), nrow(z))
  do.call(rbind, lapply(c(0.35, 0.85), function(noise) {
    compare(paste0("sd", noise), draw, z + noise * a, z + noise * b, truth)
  }))
})
results <- do.call(rbind, c(public, sim))
stopifnot(nrow(results) == 22 * length(methods) * 3,
          !anyDuplicated(results[c("dataset", "draw", "seed", "method")]))
write.table(results, args[2], row.names = FALSE, sep = "\t", quote = FALSE)
print(aggregate(cbind(repeat_ari, seconds) ~ dataset + method, results, mean))
