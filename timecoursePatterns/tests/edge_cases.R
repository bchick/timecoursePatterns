library(timecoursePatterns)

reject <- function(expr, pattern) {
  msg <- tryCatch({force(expr); ""}, error = conditionMessage)
  if (!grepl(pattern, msg, fixed = TRUE)) stop("Expected '", pattern, "', got '", msg, "'.")
}

# A shared baseline and different replicate values make order-dependent
# bootstrap sampling visible even when full-data cell means match.
ss <- data.frame(sample = sprintf("s%02d", 1:15),
                 group = rep(c("shared", "A", "A", "B", "B"), each = 3),
                 time = rep(c(0, 1, 4, 1, 4), each = 3))
set.seed(83)
x <- matrix(rnorm(60 * 15), 60, dimnames = list(paste0("id", 1:60), ss$sample))
fit <- cluster_trajectories(x, ss, k = 2:3, resamples = 4)
shuffled <- ss[c(14, 8, 3, 13, 1, 5, 2, 10, 4, 6, 12, 9, 15, 7, 11), ]
stopifnot(identical(fit, cluster_trajectories(x, shuffled, k = 2:3, resamples = 4)),
          identical(predict(fit, x, ss), predict(fit, x, shuffled)),
          all(fit$diagnostics$converged), all(fit$diagnostics$iterations > 0L))

# Confounding can be global, or restricted to one arm despite a full-rank
# joint model. These checks precede the optional DESeq2 dependency.
cts <- round(abs(x) * 100)
global <- transform(ss, batch = ifelse(group == "B", "y", "x"))
reject(test_timecourse(cts, global, batch = "batch"), "confounded with group and time")
local_batch <- transform(ss, batch = c(rep("x", 6), rep("y", 3), rep(c("x", "y"), 3)))
reject(test_timecourse(cts, local_batch, batch = "batch"), "confounded in arm A")

# Three distinct shapes. A rare pair should survive the full fit. A pilot
# that misses it entirely cannot seed three centers on these exact repeats.
meta <- data.frame(sample = letters[1:8], time = rep(1:4, each = 2))
shapes <- rbind(up = 1:4, down = 4:1, dip = c(1, -2, -1, 1))
values <- shapes[rep(1:3, c(100, 100, 2)), meta$time]
dimnames(values) <- list(sprintf("%03d", 1:202), meta$sample)
rare <- cluster_trajectories(values, meta, k = 3, resamples = 2)
stopifnot(all(rare$clusters$n == c(100, 100, 2)),
          all(rare$assignments$cluster[201:202] == 3L),
          all(rare$assignments$label[201:202] == "Dip and recovery"),
          all(rare$assignments$stability == 1))
reject(cluster_trajectories(values, meta, k = 3, pilot_size = 10, seed = 1),
       "Too few distinct profiles in the pilot")
single <- cluster_trajectories(values[-202, ], meta, k = 3, resamples = 2)
stopifnot(single$clusters$n[3] == 1, single$clusters$silhouette[3] == 0,
          single$clusters$stability[3] == 0, single$assignments$stability[201] == 0,
          is.finite(single$assignments$margin[201]))

# With seed 42 the first cell draws its first replicate twice. A single
# newly flat row scores zero. An unusable draw stops the whole comparison.
fragile <- values[c(1, 2, 101, 102, 201), ]
fragile[5, ] <- c(0, 2, rep(0, 6))
partial <- cluster_trajectories(fragile, meta, k = 2, resamples = 1, seed = 42)
stopifnot(partial$assignments$stability[5] == 0, all(is.finite(partial$assignments$stability)))
before <- .Random.seed
reject(cluster_trajectories(fragile, meta, k = 2:3, resamples = 2, seed = 42),
       "resample 1 for k = 3")
stopifnot(identical(before, .Random.seed))

# A deliberately short iteration budget flags a winning Hartigan-Wong
# start. Check a successful Lloyd retry, a failed one and a resample retry.
set.seed(201)
noisy <- matrix(rnorm(40 * 4), 40, dimnames = list(paste0("row", 1:40), letters[1:4]))
retry <- suppressWarnings(fit_trajectories(noisy, 4, seed = 6, nstart = 1, iter_max = 2))
stopifnot(retry$converged, retry$fallback, retry$initial_ifault == 2L,
          retry$algorithm == "Lloyd", retry$iter <= 2L, all(retry$size > 0))
reject(suppressWarnings(fit_trajectories(noisy, 4, seed = 6, nstart = 1, iter_max = 1)),
       "Clustering did not converge")
replicated <- noisy[, meta$time]
colnames(replicated) <- meta$sample
diag_fit <- function(seed, resamples) {
  suppressWarnings(cluster_trajectories(replicated, meta, k = 4, seed = seed, nstart = 1,
                                        iter_max = 2, resamples = resamples))$diagnostics
}
main <- diag_fit(6, 0)
draw <- diag_fit(5, 1)
pilot <- cluster_trajectories(replicated, meta, k = 4, pilot_size = 20)$diagnostics
stopifnot(main$converged, main$fallback, main$initial_ifault == retry$initial_ifault,
          main$iterations == retry$iter, main$resample_fallbacks == 0L,
          draw$converged, !draw$fallback, draw$algorithm == "Hartigan-Wong",
          draw$resample_fallbacks == 1L, draw$initial_ifault == 0L,
          pilot$converged, !pilot$fallback, pilot$algorithm == "Lloyd", is.na(pilot$initial_ifault))
