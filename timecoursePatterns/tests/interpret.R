library(timecoursePatterns)
ss <- data.frame(sample = letters[1:3], time = 0:2)
x <- rbind(up = 0:2, high = c(0, 1, 3), down = 2:0, low = c(4, 1, 0), flat = c(1, 1, 1))
colnames(x) <- ss$sample
fit <- cluster_trajectories(x, ss, k = 2)
other <- cluster_trajectories(x[4:1, ], ss, k = 2)
cmp <- compare_patterns(fit, other)
stopifnot(cmp$comparable == 4L, cmp$total == 5L, cmp$adjusted_rand == 1,
          cmp$pairs$status_y[cmp$pairs$feature_id == "flat"] == "absent",
          sum(cmp$jaccard == 1) == 2, sum(cmp$counts) == 4)
multi <- rbind(transform(ss, group = "left"),
               transform(ss, group = "right", sample = LETTERS[1:3]))
xx <- cbind(x, x)
colnames(xx) <- multi$sample
joint <- cluster_trajectories(xx, multi, k = 2)
stopifnot(compare_patterns(joint, fit, "left", "all")$adjusted_rand == 1,
          compare_patterns(joint, fit)$comparable == 0L)
sets <- list(rises = c("up", "high", "high", "absent"), quiet = "flat")
enr <- enrich_patterns(joint, sets, rownames(x))
stopifnot(nrow(enr) == 8L, min(enr$pvalue) == phyper(1, 2, 3, 2, lower.tail = FALSE),
          max(enr$overlap) == 2L, isTRUE(all.equal(enr$padj, p.adjust(enr$pvalue, "BH"))),
          inherits(try(enrich_patterns(fit, sets, "high"), silent = TRUE), "try-error"))
pdf(tempfile())
dat <- plot_feature(joint, "up")
dev.off()
stopifnot(nrow(dat) == 6L, identical(dat$value, dat$mean))
if (requireNamespace("knitr", quietly = TRUE) && capabilities("png")) {
  f <- tempfile(fileext = ".html")
  fit$assignments$group <- "<script>"
  report_patterns(fit, f, title = "<Test> & report")
  html <- paste(readLines(f), collapse = "")
  stopifnot(grepl("&lt;Test&gt; &amp; report", html, fixed = TRUE),
            !grepl("<script>", html, fixed = TRUE), grepl("data:image/png;base64,", html),
            inherits(try(report_patterns(fit, f), silent = TRUE), "try-error"))
}
