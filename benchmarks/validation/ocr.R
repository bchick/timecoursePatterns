# Same-study comparison. BED coordinates are 0-based, half-open on both sides.
library(timecoursePatterns)
source("benchmarks/lib/integrity.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
fit <- validate_run(args[1])$fit
bed <- function(path) {
  b <- read.delim(path, header = FALSE, colClasses = "character")
  GenomicRanges::GRanges(b$V1, IRanges::IRanges(as.integer(b$V2) + 1L, as.integer(b$V3)), id = b$V4)
}
peaks <- bed(args[2])
stopifnot(!anyDuplicated(peaks$id),
          setequal(peaks$id, c(fit$statistics$feature_id, fit$filtered_ids)))
files <- c(Conserved = "conserved.allSamps.peaks.TotalSet.bed",
           Naive = "naive.specific.sig.bed", Early = "early.activation.specific.sig.bed",
           Activation = "activation.specific.sig.bed", Late = "late.activation.specific.sig.bed")
refs <- lapply(names(files), function(nm) {
  x <- bed(file.path(args[3], files[[nm]]))
  x$category <- nm
  x
})
regions <- do.call(c, refs)
hits <- GenomicRanges::findOverlaps(regions, peaks, ignore.strand = TRUE)
q <- S4Vectors::queryHits(hits)
p <- S4Vectors::subjectHits(hits)
unique_hit <- function(ids) !duplicated(ids) & !duplicated(ids, fromLast = TRUE)
ok <- unique_hit(q) & unique_hit(p) & unique_hit(regions$id)[q]
ref <- regions$category[q[ok]]
ids <- peaks$id[p[ok]]
a <- fit$assignments
cluster <- a$cluster[match(ids, a$feature_id)]
stopifnot(!anyDuplicated(ids))
sel <- !is.na(cluster)
ari <- mclust::adjustedRandIndex(ref[sel], cluster[sel])
message("Mapped ", length(ids), " of ", length(regions), ". Assigned ", sum(sel),
        ". ARI on mapped assigned peaks ", signif(ari, 5))
tab <- table(factor(ref, levels = names(files)), factor(cluster, levels = fit$clusters$cluster))
# F1 conditional on selection and a one-to-one reference match.
f1 <- 2 * tab / outer(rowSums(tab), colSums(tab), "+")
best <- max.col(f1, ties.method = "first")
summary <- data.frame(class = names(files), regions = lengths(refs),
                      mapped = as.integer(table(factor(ref, levels = names(files)))),
                      selected = rowSums(tab), best_cluster = best, label = fit$clusters$label[best],
                      best_f1 = apply(f1, 1, max), unclass(tab), check.names = FALSE)
write.table(summary, stdout(), sep = "\t", quote = FALSE, row.names = FALSE)
