# Exercise the rule scripts with isolated outputs, including the prefilter
# and the arm statistics that consume the same stored assay.
source("workflow/scripts/lib/standalone.R")

meta <- data.frame(sample = paste0("s", 1:15),
                   group = rep(c("shared", "A", "A", "B", "B"), each = 3),
                   time = rep(c(0, 1, 2, 1, 2), each = 3), replicate = 1:3,
                   batch = c(rep(c("x", "x", "y"), 3), rep(c("x", "y", "y"), 2)))
signal <- rbind(up = rep(c(15, 20, 30, 60, 80), each = 3),
                down = rep(c(80, 70, 50, 40, 20), each = 3))
colnames(signal) <- meta$sample

fixture <- function(x, sheet = meta, correction = "none", method = "none",
                    transform_method = "none", factors = NULL) {
  dir <- tempfile()
  dir.create(dir)
  inputs <- list(samplesheet = tempfile(tmpdir = dir), counts = tempfile(tmpdir = dir, fileext = ".rds"))
  write.table(sheet, inputs$samplesheet, sep = "\t", quote = FALSE, row.names = FALSE)
  saveRDS(x[, rev(sheet$sample), drop = FALSE], inputs$counts)
  config <- tempfile(tmpdir = dir)
  yaml::write_yaml(list(output = list(dir = dir), input = list(size_factors = factors),
                        transform = list(method = transform_method),
                        differential = list(method = method), batch_correct = list(method = correction),
                        cluster = list(degpatterns = list(minc = "auto"))), config)
  run <- function(script, rule, input, output, ...) {
    snakemake <- cd_standalone(rule, configfile = config, input = input, output = output, ...)
    source(file.path(snakemake@scriptdir, script), local = TRUE)
  }
  tryCatch(run("01_validate.R", "validate", inputs, list(report = "validation", libsizes = "libsizes")),
           error = function(e) {
             if (!grepl("validation failed", conditionMessage(e))) stop(e)
             checks <- read.delim(cd_path("validation"))
             stop(paste(checks$message[checks$status == "FAIL"], collapse = " "))
           })
  run("02_prefilter.R", "prefilter", inputs, list(dds = "obj_dds"))
  run("03_transform.R", "transform", list(dds = "obj_dds"), list(transformed = "obj_transformed"))
  run("05_differential.R", "differential", list(dds = "obj_dds", transformed = "obj_transformed"),
      list(obj = "obj_differential"), wildcards = list(arm = "A"),
      params = list(samples = sheet$sample[sheet$group != "B"]))
  list(values = readRDS(cd_path("obj_transformed")),
       arm = readRDS(cd_path("obj_differential", arm = "A")))
}

# The edge row survives only when the prefilter uses the supplied precision.
limit <- yaml::read_yaml("config/config.yaml")$filter$min_mean_counts
fractional <- rbind(signal + 0.25, edge = limit + rep(c(-0.25, 0.25, 0.25), 5))
plain <- fixture(fractional)
# Known zero-sum batch coefficients with unequal batch proportions across arms.
adjusted <- fixture(sweep(signal, 2, ifelse(meta$batch == "x", -3, 3), "+"), correction = "limma")
checks <- c(fractions = identical(plain$values, fractional),
            arm_means = isTRUE(all.equal(plain$arm$res$baseMean,
                                         unname(rowMeans(fractional[, meta$group != "B"])))),
            protected_cells = isTRUE(all.equal(adjusted$values, signal)))
print(checks)
stopifnot(all(checks))

signed <- fractional[1, , drop = FALSE]
signed[1, 1] <- -0.125
single <- fixture(signed)
stopifnot(identical(single$values, signed), identical(dim(single$arm$timepoint_means), c(1L, 3L)))

# A batch determined by arm can vary within each timepoint.
reject <- function(expr, pattern) {
  msg <- tryCatch({force(expr); ""}, error = conditionMessage)
  if (!grepl(pattern, msg, fixed = TRUE)) stop("Expected '", pattern, "', got '", msg, "'.")
}
confounded <- transform(meta, batch = ifelse(group == "B", "y", "x"))
reject(fixture(signal, confounded, "limma"), "confounded with group and time")
reject(fixture(fractional, method = "lrt"), "requires differential.method: none")
reject(fixture(fractional, method = "wald_union"), "requires differential.method: none")
reject(fixture(fractional, transform_method = "vst"), "DESeq2 needs integer counts")
reject(fixture(fractional, factors = "unused.tsv"), "Remove input.size_factors")
reject(fixture(replace(signal, 1, Inf)), "finite numeric measurements")
cat("Workflow assay precision and batch correction checks passed.\n")
