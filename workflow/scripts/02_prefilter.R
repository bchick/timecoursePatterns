# ---------------------------------------------------------------------------
# 02_prefilter.R: store the input assay and apply the mean filter.
#
# The design here is deliberately ~ 1. Each arm gets its own model, fitted in
# 05_differential.R against the shared baseline; this object exists to hold
# the counts, the colData and the prefilter decision in one place.
# ---------------------------------------------------------------------------

if (!exists("snakemake")) {
  source("workflow/scripts/lib/standalone.R")
  snakemake <- cd_standalone(
    rule       = "prefilter",
    configfile = "config/demo.yaml",
    input      = list(samplesheet = "demo/samplesheet.tsv", counts = "demo/counts.tsv"),
    output     = list(dds = "obj_dds"))
}
source(file.path(snakemake@scriptdir, "lib", "common.R"))
source(file.path(snakemake@scriptdir, "lib", "namespace_fix.R"))
cd_init(snakemake)

suppressPackageStartupMessages(library(DESeq2))

ss <- read_samplesheet(snakemake@input$samplesheet)
cts <- read_counts(snakemake@input$counts)

# Column order is the samplesheet's order, fixed once, here. Everything
# downstream indexes off this object rather than re-deriving an order.
cd_assert(setequal(ss$sample, colnames(cts)),
          "samplesheet and counts disagree on samples; 01_validate should have caught this.")
cts <- cts[, ss$sample, drop = FALSE]

# Guardrail 9.1 once more, at the point the factor is actually built. The
# validator checked the samplesheet; this checks the object the model sees.
coldata <- data.frame(
  sample = ss$sample,
  group = factor(ss$group),
  time = factor(ss$time, levels = sort(unique(ss$time))),
  replicate = factor(ss$replicate),
  row.names = ss$sample,
  stringsAsFactors = FALSE
)
for (extra in setdiff(colnames(ss), c("sample", "group", "time", "replicate"))) {
  coldata[[extra]] <- ss[[extra]]         # carried through for custom designs
}
assert_time_levels(coldata$time, "colData time")
assert_aligned(coldata, cts, "colData against counts")

cd_assert(is.numeric(cts) && all(is.finite(cts)), "Supply finite numeric measurements.")
supplied <- cfg_req("transform.method") == "none"
if (supplied) {
  cd_assert(cfg_req("differential.method") == "none" && is.null(cfg("input.size_factors")),
            "For transformed input set differential.method to none and omit input.size_factors.")
  dds <- SummarizedExperiment::SummarizedExperiment(assays = list(values = cts), colData = coldata)
} else {
  dds <- DESeqDataSetFromMatrix(cts, colData = coldata, design = ~ 1)
}
# BED3 uses the original row order, before filtering or clustering.
if (!is.null(cfg("input.features"))) S4Vectors::metadata(dds)$feature_ids <- rownames(cts)

# --- optional external size factors -----------------------------------------
# Set before the prefilter so they are fixed by the libraries, not by which
# features survive. vst() and every per-arm DESeq() then use them instead of
# estimating median-of-ratios factors.
sf_path <- cfg("input.size_factors", NULL)
if (!is.null(sf_path)) {
  sf <- utils::read.delim(sf_path, colClasses = c(sample = "character"))
  cd_assert(all(c("sample", "size_factor") %in% colnames(sf)),
            "input.size_factors (%s) needs columns 'sample' and 'size_factor'.", sf_path)
  cd_assert(!anyDuplicated(sf$sample), "input.size_factors has duplicated samples.")
  missing <- setdiff(colnames(dds), sf$sample)
  cd_assert(length(missing) == 0,
            "input.size_factors is missing sample(s): %s", paste(missing, collapse = ", "))
  v <- as.numeric(sf$size_factor[match(colnames(dds), sf$sample)])
  cd_assert(all(is.finite(v) & v > 0), "input.size_factors must be finite and positive.")
  sizeFactors(dds) <- v
  message(sprintf("[prefilter] external size factors from %s (range %.3g to %.3g)",
                  sf_path, min(v), max(v)))
  cd_note("size_factors", "external")
} else {
  cd_note("size_factors", if (supplied) "none" else "median_of_ratios")
}

min_mean <- cfg_req("filter.min_mean_counts")
keep <- rowMeans(cts) >= min_mean
n_in <- nrow(dds)
dds <- dds[keep, ]

message(sprintf("[prefilter] rowMeans >= %s keeps %d of %d features (dropped %d)",
                format(min_mean), sum(keep), n_in, n_in - sum(keep)))
cd_assert(nrow(dds) > 0,
          "filter.min_mean_counts = %s removed every feature.", format(min_mean))

cd_note("n_features_in", n_in)
cd_note("n_features_kept", as.integer(sum(keep)))
cd_note("n_features_dropped", as.integer(n_in - sum(keep)))
cd_note("min_mean_counts", min_mean)

save_obj(dds, snakemake@output$dds)
cd_finish()
