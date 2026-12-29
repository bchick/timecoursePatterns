library(timecoursePatterns)

reject <- function(expr, pattern) {
  msg <- tryCatch({force(expr); ""}, error = conditionMessage)
  if (!grepl(pattern, msg, fixed = TRUE)) stop("Expected '", pattern, "', got '", msg, "'.")
}

# Non-syntactic IDs and fractional sample values, including negatives.
ss <- data.frame(sample = paste0("s", 1:14),
                 group = rep(c("shared", rep(c("a", "b"), each = 3)), each = 2),
                 time = c(0, 0, rep(rep(c(1, 3, 7), each = 2), 2)))
z <- rbind("001" = c(0, 1, 2, 3), "1" = c(0, 1.1, 2, 3),
           "chr1:1-2" = c(0, -1, -2, -3), "chr1.1.2" = c(0, -1, -2.1, -3),
           dip = c(0, -2, -1, 0), dip2 = c(0, -2.1, -1, 0), flat = rep(0, 4))
x <- z[, match(ss$time, unique(ss$time))] / 4
colnames(x) <- ss$sample
x[, 9:14] <- x[c(3, 4, 1, 2, 5, 6, 7), 9:14]
set.seed(77)
before <- .Random.seed
fit <- cluster_trajectories(x[, 14:1], ss, k = 3, resamples = 4, nstart = 3)
stopifnot(identical(before, .Random.seed),
          identical(fit, cluster_trajectories(x, ss, k = 3, resamples = 4, nstart = 3)),
          identical(fit$times, c(0, 1, 3, 7)),
          identical(fit$assignments$feature_id, rep(rownames(z), 2)),
          all(fit$means[1:7, ] == z / 4), sum(fit$clusters$n) == 12,
          sum(is.na(fit$assignments$cluster)) == 2,
          all(fit$assignments$stability[!is.na(fit$assignments$cluster)] == 1),
          all(fit$assignments$label[5:6] == "Dip and recovery"))
arms <- compare_arms(fit, "a", "b")
stopifnot(all(!arms$same_cluster[1:4]), all(arms$same_cluster[5:6]),
          all(arms$profile_rms[5:6] == 0), is.na(arms$profile_rms[7]))
projected <- predict(fit, x, ss)
stopifnot(identical(projected$cluster, fit$assignments$cluster),
          identical(predict(fit, x[7, , drop = FALSE], ss)$status, rep("constant", 2)))
tune <- cluster_trajectories(x, ss, k = 3:2, resamples = 5, selection = "stability")
stopifnot(sum(tune$diagnostics$selected) == 1L,
          which(tune$diagnostics$selected) == which.max(tune$diagnostics$stability))
overlap <- timecoursePatterns:::.peer_overlap
stopifnot(all(overlap(c(1, 1, 2, 2), c(2, 2, 1, 1), 2) == 1),
          all(overlap(c(1, 1, 2, 2), c(1, 1, 1, 2), 2) == c(0.5, 0.5, 0, 0)),
          all(overlap(c(1, 1, 1, 2), c(2, 2, NA, 1), 2) == c(0.5, 0.5, 0, 0)))
# Uneven spacing changes the area relative to the endpoint chord.
label <- function(times) timecoursePatterns:::.describe(matrix(c(-1, 0, 1), 1), times, 0.25)$label
stopifnot(label(c(0, 8, 10)) == "Late increasing",
          label(c(0, 2, 10)) == "Sustained increasing")
reject(cluster_trajectories(x, ss[-1, ], 2), "Sample IDs")
reject(cluster_trajectories(x, transform(ss, sample = "a"), 2), "Sample IDs")
reject(cluster_trajectories(x, transform(ss, time = "zero"), 2), "numeric timepoints")
reject(cluster_trajectories(x, ss, 2:3, selection = "stability"), "two resamples")
reject(cluster_trajectories(x[, -1], ss[-1, ], 3, 2), "two samples")
reject(cluster_trajectories(x[, -c(9, 10)], ss[-c(9, 10), ], 2), "missing")
reject(cluster_trajectories(x, ss, 13), "Reduce k")
reject(test_timecourse(x, ss), "integer counts")
reject(test_timecourse(round(abs(x)), ss, size_factors = rep(1, 14)), "named")
reject(test_timecourse(round(abs(x)), ss, batch = "time"), "confounded")
reject(compare_arms(fit, "a", "a"), "two different")
reject(predict(fit, x, transform(ss, time = time * 2)), "grid")
reject(fit_trajectories(z, 3, 42), "constant")
stopifnot(inherits(fit_trajectories(z[-7, ], 3, 42), "kmeans"))

tsv <- tempfile()
meta <- tempfile()
writeLines(c("feature_id\t001\t002\t003", "0001\t0.1\t1\t-2", "NA\t0\t0\t0"), tsv)
writeLines(c("sample\ttime", "001\t0", "002\t1", "003\t2"), meta)
dat <- read_timecourse(tsv, meta)
stopifnot(identical(colnames(dat$counts), dat$samples$sample),
          identical(rownames(dat$counts), c("0001", "NA")), dat$counts[1, 1] == 0.1)

# Independent, direct pairwise calculation of correlation silhouettes.
auto <- cluster_trajectories(x, ss, k = 2:3)
ok <- !is.na(auto$assignments$cluster)
group <- auto$assignments$cluster[ok]
distances <- 1 - cor(t(auto$profiles[ok, ]))
direct <- vapply(seq_along(group), function(i) {
  peers <- setdiff(which(group == group[i]), i)
  if (!length(peers)) return(0)
  a <- mean(distances[i, peers])
  b <- min(tapply(distances[i, ], group, mean)[-group[i]])
  (b - a) / max(a, b)
}, numeric(1))
stopifnot(max(abs(auto$assignments$silhouette[ok] - direct)) < 1e-10,
          which(auto$diagnostics$selected) == which.max(auto$diagnostics$silhouette))

set.seed(991)
big <- matrix(rnorm(300 * 14), 300, dimnames = list(as.character(1:300), ss$sample))
before <- .Random.seed
pilot <- cluster_trajectories(big, ss, k = 5, nstart = 3, pilot_size = 60)
stopifnot(identical(before, .Random.seed), sum(pilot$clusters$n) == 600)
for (j in seq_len(5)) {
  rows <- pilot$assignments$cluster == j
  stopifnot(max(abs(colMeans(pilot$profiles[rows, , drop = FALSE]) - pilot$centers[j, ])) < 1e-10)
}
reject(cluster_trajectories(x, ss, 3, pilot_size = 3), "pilot_size")
