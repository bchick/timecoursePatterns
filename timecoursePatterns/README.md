# timecoursePatterns

Find features that change over time, group them by shape and compare
treatment arms using one set of cluster IDs. The package accepts raw counts
through DESeq2 or a matrix of transformed measurements. It runs independently
of Snakemake and DEGreport. This is a development build.

## Try the demo

From the repository root, use the locked environment for the bundled data.

```bash
pixi run --locked -e fast demo-package
pixi run --locked -e fast check-package
```

Open `results_package/demo/trajectories.pdf`. Each panel shows the mean
of the standardized profiles and the middle 50% of their values at each
timepoint. The band describes variation among profiles. Cluster IDs link
panels to `assignments.tsv` and `clusters.tsv`. Several clusters can have
the same descriptive label.

The demo uses k = 10, seed 2298 and 20 replicate resamples. This seed
matches the effective k-means seed of the existing fast workflow. The
package names shapes directly from centroids and retains small clusters.
The workflow applies its own naming and minimum-size rules.

## Use from R

Install from the repository root with `R CMD INSTALL timecoursePatterns`.
R 4.1 or newer and its standard packages suffice for transformed data.
For counts, install the Bioconductor dependencies in your R environment.

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("DESeq2", "SummarizedExperiment", "limma"))
```

Pixi users can instead run `pixi run --locked -e fast install-package`
and start `pixi run --locked -e fast R`. Run
`.libPaths(c(".pixi/r-library", .libPaths()))` in that R session.

```r
library(timecoursePatterns)
dat <- read_timecourse("demo/counts.tsv", "demo/samplesheet.tsv")
test <- test_timecourse(dat$counts, dat$samples)
fit <- cluster_dynamic(test, k = 3:8, resamples = 20, seed = 42)
fit$diagnostics
head(fit$assignments)
plot(fit)

# Reuse the DESeq2 results with a different threshold and fixed k.
detail <- cluster_dynamic(test, k = 10, fdr = 0.01, min_range = 0.5, seed = 2298)
detail$clusters
```

`analyze_counts(dat$counts, dat$samples, k = 10)` combines both steps.
The command-line demo also saves `test.rds` and `patterns.rds` for
`readRDS()`. For transformed measurements, call
`cluster_trajectories(values, samples, k = 3:8)`. This route accepts
signed and fractional values and fits all supplied features.

## Inputs

- Provide a numeric matrix with unique feature row names and unique sample
  column names. In TSV files, put `feature_id` first and use one column
  per sample. `read_timecourse()` preserves leading zeros in identifiers.
- Provide a sample table with one unique `sample` ID per matrix column
  and numeric `time`. Optional `group` identifies treatment arms. Columns
  are aligned by sample ID. Use the same three or more timepoints in
  every arm. Use group `shared` for a common baseline only when all
  samples at the first timepoint are shared.
- For counts use raw nonnegative integers. DESeq2 needs residual degrees
  of freedom in each arm. For a known batch effect, pass a column name
  such as `batch = "batch"` to `test_timecourse()`. Batch enters the tests
  and limma adjusts transformed measurements while protecting group-time
  combinations. Confounded designs are rejected.
- Optionally supply `size_factors` as a named positive vector keyed by
  sample ID. Otherwise DESeq2 estimates factors globally for the blind
  variance-stabilizing transformation and separately per arm for the tests.

## Interpret the results

1. **Selection.** Keep nonzero rows with a global mean raw count of at
   least 10. Within each arm, DESeq2 tests the contribution of categorical
   time by likelihood ratio. The default gates are adjusted p-value below
   0.01 and transformed timepoint mean range at least 0.5. See
   `fit$statistics` for every tested feature and `test$filtered_ids` for
   exclusions. Changing `fdr` reuses DESeq2's default independent filtering.
2. **Profiles.** Average replicates at each timepoint, then standardize
   each feature-arm row to mean zero and sample standard deviation one.
   Each timepoint has equal weight in clustering. Selected rows across all
   arms share one k-means fit. Constant profiles remain unassigned.
   Larger arms contribute more rows if they have more selected features.
3. **Choosing k.** A single k fixes the count. For a vector of candidates,
   maximize mean silhouette using one minus Pearson correlation. The
   calculation uses distances to centroids and within-cluster sums of
   squares, avoiding an all-pairs matrix. `selection = "stability"` with
   at least two resamples uses mean peer stability instead. Examine both
   measures and the fitted curves. Stable broad groups can hide subgroups.
4. **Membership.** Negative silhouette identifies rows closer on average
   to another cluster. The margin compares squared distances to the
   assigned and nearest competing centroids. A small margin flags a close
   call. Stability measures how much a row's set of cluster peers overlaps
   across resamples, using the Jaccard index. Empty peer unions score zero.
   These measures describe clustering uncertainty.
5. **Resampling.** Resample whole sample columns within each group and
   timepoint. Shared baseline draws are reused across arms. The selected
   features, normalization and transformations stay fixed. Each cell needs
   at least two independent replicates. Paired longitudinal resampling is
   currently unsupported. The demo's 20 draws are illustrative. A profile
   that becomes constant scores zero for that draw. If a draw cannot fit
   the largest k, the analysis stops and identifies the draw. The package
   orders arms and within-cell sample IDs consistently across metadata shuffles.
6. **Labels.** Internal peaks and dips must clear both endpoints by
   `turn_fraction` of the centroid range. For a rising profile without a
   qualifying turn, the package compares its time-weighted area to the
   straight line joining the endpoints. A smaller area indicates a late
   rise. Labels are descriptive heuristics. Inspect the curves before
   interpreting them.

## Compare arms or reuse a fit

```r
# After running the simulate-package task from the repository root
sim <- readRDS("results_package/simulation/patterns.rds")
cmp <- compare_arms(sim, "A", "B")
table(cmp$status_a, cmp$status_b)
head(cmp[order(cmp$profile_rms, decreasing = TRUE), ])
```

The comparison retains the union of selected features. A feature selected
in only one arm has missing shape distance and cluster agreement. A
difference in significance across arms does not establish a time-by-arm
interaction. For new measurements on the same time grid, use
`predict(fit, newdata = values, samples = samples)` on transformed values.
Inspect distances and margins because prediction assigns every varying
profile, including those far from all reference centers.

## Convergence

Inspect `fit$diagnostics` for each k. The final `algorithm`, `iterations`
and `converged` describe the fit used for scoring. A nonzero
`initial_ifault` on the winning full-data Hartigan-Wong start triggers
a Lloyd retry (`fallback`). Pilot fits always refine with Lloyd and
have a missing initial code. `resample_fallbacks` counts retries during
resampling. Failed final fits stop the analysis. Warnings may also come
from starts that did not win.

## Large datasets

The default uses 25 random starts on all varying profiles. For a large
matrix, try `pilot_size = 5000`. This option draws a uniform pilot, chooses
k-means++ seeds, compares starts on that pilot and refines the best centers
on the full matrix using Lloyd iterations. Every varying profile participates
in the final fit. Small pilots may miss rare patterns. Compare multiple
seeds and larger pilots whenever rare shapes matter.

For details use `?test_timecourse`, `?cluster_trajectories` and `?compare_arms`.
See the repository's `benchmarks/README.md` for timings and limitations.
