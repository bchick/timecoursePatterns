# Shared fixture for the workflow and standalone package.
# --- simulation parameters -------------------------------------------------
SIM <- list(
  seed = 20260922L,
  times = c(0, 30, 60, 120, 240),
  n_reps = 3L,
  # Flat features must DOMINATE, as they do in real data. An earlier version
  # used 2,000 dynamic against 1,200 flat, and the false positive rate came
  # out at 25% rather than the 1% that padj < 0.01 implies. That was the
  # simulation's fault, not the pipeline's: DESeq2 estimates size factors by
  # median of ratios, which assumes most features are unchanged. With half of
  # them moving coherently with time, the size factors absorb part of the
  # time signal and the genuinely flat features come out looking
  # anti-correlated with it. At 300 per shape against 4,000 flat the median
  # is governed by flat features again.
  n_per_shape = 300L,
  n_flat = 4000L,
  amplitude = 1.6,        # log2 units of excursion; the signal-to-noise knob
  arm_b_scale = 0.6,      # second arm shows the same shapes, attenuated
  base_log2_mean = c(5, 10),
  disp_asymptote = 0.02,  # DESeq2-like dispersion trend: a + b / mu
  disp_extra = 3
)

# Five shapes the method is supposed to be able to name, plus flat. Each is a
# relative profile over SIM$times; the labeller never sees these.
#
# The tails matter more than the peaks. An earlier version gave Transient and
# Transient Increasing profiles correlating at about 0.95, differing only in
# where they ended; degPatterns clusters on correlation, so it merged them,
# and the test failed for a reason that had nothing to do with the pipeline.
# These correlate at about 0.54 and separate cleanly. Three of the five sit
# in the Increasing class, which is what makes the default split.k of 3 the
# right number rather than an over-split.
SHAPES <- list(
  Decreasing             = c( 1.2,  0.4, -0.1, -0.6, -0.9),  # peaks at t0
  Transient              = c(-0.4,  1.6,  0.3, -0.6, -0.9),  # spikes, ends below its mean
  `Transient Increasing` = c(-1.4,  1.3,  0.8,  0.5,  0.4),  # spikes, ends above but well down
  `Sustained Increasing` = c(-1.3, -0.2,  0.5,  1.0,  1.0),  # rises and holds
  `Late Increasing`      = c(-0.6, -0.8, -0.7,  0.5,  1.6)   # flat, then rises late
)

# --- simulate ---------------------------------------------------------------
simulate <- function(dir) {
  set.seed(SIM$seed)
  times <- SIM$times
  shape_names <- c(names(SHAPES), "Flat")
  truth <- rep(shape_names, c(rep(SIM$n_per_shape, length(SHAPES)), SIM$n_flat))
  n <- length(truth)
  ids <- sprintf("feat_%05d", seq_len(n))

  base_mu <- 2^runif(n, SIM$base_log2_mean[1], SIM$base_log2_mean[2])

  # One library per (arm, time, replicate); the t = 0 libraries are shared,
  # so they appear once and are joined to both arms by the sentinel group.
  meta <- rbind(
    data.frame(group = "shared", time = 0, replicate = paste0("r", seq_len(SIM$n_reps))),
    do.call(rbind, lapply(c("A", "B"), function(a) {
      do.call(rbind, lapply(times[-1], function(t) {
        data.frame(group = a, time = t, replicate = paste0("r", seq_len(SIM$n_reps)))
      }))
    }))
  )
  meta$sample <- sprintf("%s_t%03d_%s", meta$group, meta$time, meta$replicate)
  meta <- meta[, c("sample", "group", "time", "replicate")]

  counts <- matrix(0L, nrow = n, ncol = nrow(meta), dimnames = list(ids, meta$sample))
  for (j in seq_len(nrow(meta))) {
    ti <- match(meta$time[j], times)
    scale <- if (meta$group[j] == "B") SIM$arm_b_scale else 1
    prof <- vapply(truth, function(s) {
      if (s == "Flat") 0 else SHAPES[[s]][ti]
    }, numeric(1))
    mu <- base_mu * 2^(SIM$amplitude * scale * prof)
    disp <- SIM$disp_asymptote + SIM$disp_extra / mu
    counts[, j] <- rnbinom(n, mu = mu, size = 1 / disp)
  }

  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  write.table(data.frame(feature_id = ids, counts, check.names = FALSE),
              file.path(dir, "counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(meta, file.path(dir, "samplesheet.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  list(truth = setNames(truth, ids), meta = meta)
}
