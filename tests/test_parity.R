# Compare independently fitted demo results, including DESeq2 and both gates.
library(timecoursePatterns)
source("workflow/scripts/lib/standalone.R")
source("workflow/scripts/lib/common.R")

override <- tempfile(fileext = ".yaml")
yaml::write_yaml(list(output = list(dir = tempfile())), override)
demo <- "config/demo.yaml"
fast <- "config/presets/fast.yaml"
job <- cd_standalone("parity", configfile = demo)
job@config <- .cd_merge(.cd_merge(job@config, yaml::read_yaml(fast)), yaml::read_yaml(override))
cd_init(job)
arm <- "WT"
seed <- 2298L
k <- cfg_req("cluster.kmeans.k")
target <- cd_path("clusters", arm = arm)
status <- system2("snakemake", c("--configfile", demo, fast, shQuote(override),
                                 "-j", "2", shQuote(target)))
stopifnot(status == 0L)
prov <- jsonlite::read_json(cd_path("prov_fragment", rule = "cluster", arm_suffix = paste0("_", arm)))
stopifnot(identical(prov$seeds$kmeans, seed), identical(prov$notes$k_selected, k),
          identical(prov$notes$cluster_method, "kmeans"), is.null(cfg("cluster.kmeans.k_range")))

dat <- read_timecourse(cfg_req("input.counts"), cfg_req("input.samplesheet"))
fit <- analyze_counts(dat$counts, dat$samples, k = k, seed = seed)
d <- fit$diagnostics
km <- prov$notes$kmeans
stopifnot(isTRUE(km$converged), isTRUE(d$converged),
          identical(km$algorithm, d$algorithm), identical(km$iter, d$iterations),
          identical(km$initial_ifault, d$initial_ifault), identical(km$fallback, d$fallback))

align <- function(key, table) {
  stopifnot(!anyNA(key), !anyDuplicated(key), !anyDuplicated(table$feature_id),
            setequal(key, table$feature_id))
  table[match(key, table$feature_id), , drop = FALSE]
}
stats <- fit$statistics
ref <- align(stats$feature_id, read_tsv_strict(cd_path("differential", arm = arm)))
stopifnot(all(stats$group == arm), identical(stats$dynamic, ref$dynamic))
for (field in c("baseMean", "stat", "pvalue", "padj", "range")) {
  # Allow decimal roundoff in the workflow TSV, including tiny p-values.
  x <- stats[[field]]
  y <- ref[[field]]
  stopifnot(identical(is.na(x), is.na(y)))
  if (any(abs(x - y) > sqrt(.Machine$double.eps) * pmax(abs(x), abs(y)), na.rm = TRUE)) {
    stop("Workflow and package disagree on ", field)
  }
}
a <- fit$assignments
clusters <- align(a$feature_id, read_tsv_strict(target))
stopifnot(setequal(a$feature_id, stats$feature_id[stats$dynamic]),
          !anyNA(a$cluster), identical(a$cluster, clusters$cluster))
cat(sprintf("Parity passed at seed %d, k = %d with %d tested and %d assigned IDs.\n",
            seed, k, nrow(stats), nrow(a)))
