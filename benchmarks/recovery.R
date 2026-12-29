# Evaluate the pooled fit only after clustering. Also inspect the stability
# criterion independently of the known number of shapes.
library(timecoursePatterns)

.script_dir <- function() {
  raw <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", raw, value = TRUE)
  if (length(hit)) dirname(normalizePath(sub("^--file=", "", hit[1L]), mustWork = FALSE)) else getwd()
}
source(file.path(.script_dir(), "lib", "integrity.R"))

out <- "results_package/simulation"
validated <- validate_run(out)
test <- validated$test
fit <- validated$fit

truth <- read.delim(file.path(out, "input", "truth.tsv"),
                    colClasses = "character", quote = "", na.strings = character())
selected <- merge(fit$statistics, truth, by = c("feature_id", "group"))
stopifnot(nrow(selected) == nrow(truth), nrow(selected) == nrow(fit$statistics))
print(with(selected, table(group, dynamic, signal = label != "Flat")))
recovered <- merge(fit$assignments, truth, by = c("feature_id", "group"),
                   suffixes = c("_fit", "_truth"))
recovered <- recovered[recovered$label_truth != "Flat", ]
tab <- with(recovered, table(label_truth, label_fit))
print(tab)
write.table(as.data.frame(tab), file.path(out, "recovery.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE)
accuracy <- mean(tolower(recovered$label_fit) == tolower(recovered$label_truth))
recall <- nrow(recovered) / sum(truth$label != "Flat")
cat("Label accuracy among selected signals", accuracy, "\nSignal recall", recall, "\n")
stopifnot(accuracy > 0.95, recall > 0.95)
sweep <- cluster_dynamic(test, k = 3:8, resamples = 20, nstart = 10)
print(sweep$diagnostics)
write.table(sweep$diagnostics, file.path(out, "sweep.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE)
