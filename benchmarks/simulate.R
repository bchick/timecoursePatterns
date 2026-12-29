# Generate exactly the same fixture as the workflow's tier 3 test.
source("tests/helpers/simulate.R")
out <- "results_package/simulation/input"
sim <- simulate(out)
truth <- expand.grid(feature_id = names(sim$truth), group = c("A", "B"),
                     stringsAsFactors = FALSE)
truth$label <- sim$truth[truth$feature_id]
write.table(truth, file.path(out, "truth.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
