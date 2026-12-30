# Keep one library per cell entirely outside discovery and selection.
library(timecoursePatterns)
args <- commandArgs(TRUE)
stopifnot(length(args) == 2, !file.exists(args[2]))
out <- args[2]
stopifnot(dir.create(out))
cfg <- yaml::read_yaml("config/config.yaml")
write_tab <- function(x, file) {
  write.table(x, file.path(out, file), sep = "\t", row.names = FALSE, quote = FALSE)
}
split_samples <- function(x, s, times) {
  stopifnot(!anyDuplicated(s$sample), identical(colnames(x), s$sample),
            !anyDuplicated(rownames(x)), all(is.finite(x)), all(x >= 0),
            length(unique(s$group)) == 2, setequal(s$time, times),
            all(table(s$group, s$time) == 3L))
  s <- s[order(s$sample, method = "radix"), ]
  s$held <- !duplicated(s[c("group", "time")], fromLast = TRUE)
  stopifnot(all(table(s$group[s$held], s$time[s$held]) == 1))
  s
}

evaluate <- function(study, s, fit, val, selected_ids) {
  train <- fit$assignments
  held <- s[s$held, ]
  stopifnot(setequal(held$sample, colnames(val)), all(fit$diagnostics$converged))
  pred <- predict(fit, newdata = val, samples = held)
  arms <- sort(unique(s$group))
  cmp <- compare_arms(fit, arms[1], arms[2])
  paired <- subset(cmp, !is.na(same_cluster))
  counts <- table(factor(paired$cluster_a, 1:5), factor(paired$cluster_b, 1:5))
  expected <- sum(rowSums(counts) * colSums(counts)) / sum(counts)^2
  # Build a fully matched pair of profile matrices for the method comparison.
  ix <- lapply(arms, function(g) {
    rows <- which(train$group == g & train$status == "assigned")
    a <- train[rows, ]
    b <- pred[pred$group == g, ]
    stopifnot(!anyDuplicated(a$feature_id), !anyDuplicated(b$feature_id))
    j <- match(a$feature_id, b$feature_id)
    keep <- !is.na(b$cluster[j])
    same <- a$cluster[keep] == b$cluster[j[keep]]
    vs <- held[held$group == g, ]
    samples <- vs$sample[match(fit$times, vs$time)]
    test <- val[a$feature_id[keep], samples, drop = FALSE]
    train_means <- fit$means[rows[keep], , drop = FALSE]
    rownames(train_means) <- rownames(test) <- paste(g, a$feature_id[keep], sep = "/")
    summary <- data.frame(study, arm = g, selected = length(selected_ids[[g]]), assigned = nrow(a),
               stability = mean(a$stability), projectable = sum(keep), retained = sum(same),
               either_selected = length(unique(unlist(selected_ids))),
               both_selected = length(Reduce(intersect, selected_ids)),
               both_assigned = nrow(paired), same_cluster = sum(paired$same_cluster),
               expected_agreement = expected, fallback = fit$diagnostics$fallback,
               resample_fallbacks = fit$diagnostics$resample_fallbacks)
    list(train = train_means, test = test, summary = summary)
  })
  matrices <- lapply(c("train", "test"), function(part) {
    z <- do.call(rbind, unname(lapply(ix, "[[", part)))
    colnames(z) <- as.character(fit$times)
    stopifnot(!anyDuplicated(rownames(z)), all(is.finite(t(scale(t(z))))))
    z
  })
  names(matrices) <- c("train", "test")
  stopifnot(identical(dimnames(matrices$train), dimnames(matrices$test)))
  saveRDS(matrices, file.path(out, paste0(study, ".rds")))
  write_tab(s, paste0(study, "_split.tsv"))
  do.call(rbind, lapply(ix, "[[", "summary"))
}

data("fission", package = "fission")
x <- SummarizedExperiment::assay(fission)
meta <- as.data.frame(SummarizedExperiment::colData(fission))
s <- split_samples(x, data.frame(sample = rownames(meta), group = as.character(meta$strain),
                                 time = as.numeric(as.character(meta$minute))),
                   c(0, 15, 30, 60, 120, 180))
tr <- s[!s$held, ]
fit <- analyze_counts(x[, tr$sample], tr, k = 5, seed = 42, resamples = 10,
                      min_mean = cfg$filter$min_mean_counts, fdr = cfg$differential$fdr,
                      min_range = cfg$differential$min_range)
selected <- subset(fit$statistics, dynamic)
selected_ids <- split(selected$feature_id, selected$group)
# One sample per validation cell permits a blind transform but no within-arm LRT.
v <- x[, s$sample[s$held]]
v <- v[rowMeans(v) >= cfg$filter$min_mean_counts & rowSums(v) > 0, ]
dds <- DESeq2::DESeqDataSetFromMatrix(v, data.frame(row.names = colnames(v)), ~ 1)
val <- SummarizedExperiment::assay(DESeq2::varianceStabilizingTransformation(dds, blind = TRUE))
yeast <- evaluate("fission", s, fit, val, selected_ids)

# GSE266991 is normalized TPM. Rank variable genes independently per arm
# in training and fit both arms for the union, retaining quiet counterparts.
raw <- read.csv(args[1], row.names = 1, check.names = FALSE)
x <- log2(1 + as.matrix(raw))
ids <- colnames(x)
stopifnot(all(grepl("^(MOCK|COR)[0-9]+-[0-9]+$", ids)))
s <- split_samples(x, data.frame(sample = ids, group = sub("[0-9].*", "", ids),
                                 time = as.numeric(sub("-.*", "", sub("^[A-Z]+", "", ids)))),
                   c(0, 1, 3, 12, 24))
tr <- s[!s$held, ]
selected_ids <- lapply(split(tr, tr$group), function(ss) {
  means <- sapply(split(ss$sample, ss$time), function(cols) rowMeans(x[, cols]))
  ranges <- apply(means, 1, function(z) diff(range(z)))
  names(ranges)[order(-ranges, names(ranges), method = "radix")[1:1000]]
})
features <- unique(unlist(selected_ids))
fit <- cluster_trajectories(x[features, tr$sample], tr, k = 5, seed = 42, resamples = 10)
plants <- evaluate("jazD", s, fit, x[, s$sample[s$held]], selected_ids)
marker <- grep("^AT5G39610[.]", rownames(x), value = TRUE)
stopifnot(length(marker) == 1)
s$value <- x[marker, s$sample]
ore <- aggregate(value ~ group + time + held, s, mean)
ore$gene <- "ORE1"
a <- subset(fit$assignments, feature_id == marker)
ore$training_label <- a$label[match(ore$group, a$group)]
write_tab(ore, "ore1.tsv")
write_tab(rbind(yeast, plants), "public.tsv")
print(rbind(yeast, plants))
