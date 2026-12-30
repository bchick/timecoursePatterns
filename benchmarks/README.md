# Benchmark timecoursePatterns

These scripts use local files. Use a fresh output directory for each
dataset and analysis configuration. The demo, simulation and benchmarks
write to `results_package/`, which git ignores.

See the [independent validation report](validation/README.md) for the zebrafish
replicate split, T-cell comparisons and reproducible commands.
The [four follow-up investigations](investigations/README.md) cover count
calibration, held-out yeast and Arabidopsis libraries, rare classes and
matched comparisons with Mfuzz, TCseq and Ward.

## Bring a dataset

Supply two unquoted, tab-separated files. The count matrix has one row
per feature and one column per sample. The metadata has one row per
sample. Keep identifiers unique and identical across files. A schematic
header and row for `counts.tsv` look like this.

```text
feature_id	s01	s02	s03	s04	s05	s06
0001	57	65	92	101	180	190
```

Use `samplesheet.tsv` to give each sample a numeric time and optional arm.

```text
sample	group	time
s01	A	0
s02	A	0
s03	A	3
s04	A	3
s05	A	8
s06	A	8
```

Supply the full raw count matrix for DESeq2, including stable features.
Use at least three timepoints on a common grid. Resampling requires two
or more independent samples per cell. Use `shared` for a common first
timepoint. For custom size factors or batch adjustment, run the two-stage
[R interface](../timecoursePatterns/README.md) and write the objects with a
completion manifest using `save_validated_run()` from
`benchmarks/lib/integrity.R` (or pass `--allow-legacy` to `compare.R` if
only `test.rds` and `patterns.rds` were saved).

An optional `truth.tsv` contains `feature_id`, `group` and `label`,
one row per known feature-arm pair. Use the treatment group on each row
even when the baseline is shared. Include flat features where known.
Partial truth is allowed. Leave unknown rows out.

```bash
# Input directory, output directory, candidate k values, resamples, seed
pixi run --locked -e fast demo-package data/study results_package/study 3,4,5,6 20 42

# Existing output directory, repetitions, competitors and optional truth
pixi run --locked -e fast benchmark-package results_package/study 3 ward data/study/truth.tsv

# Optional flags: --scope=both|pooled|per_arm, --pilot-size=N|full, --allow-legacy
pixi run --locked -e fast benchmark-package results_package/study 3 tcp --pilot-size=5000
```

Omit the truth path for unlabeled data. For a matched comparison against
DEGreport use the default environment and `ward,degreport`. Each benchmark
replaces the previous `benchmark/` tables under that output directory.
Only load saved R objects from trusted sources.

## Run integrity and older saved runs

`demo/run_package.R` marks `manifest.json` as `in_progress`, writes all
objects, tables and plots into a staging directory inside the output folder,
computes SHA-256 checksums for inputs, objects and artifacts, moves the
staged files into place and commits `manifest.json` with status `complete`
last. If a rerun fails or is interrupted after `test_timecourse()`,
`manifest.json` stays `in_progress` and `benchmarks/compare.R` refuses to
benchmark the directory.

Before benchmarking, `benchmarks/compare.R` verifies:

- `manifest.json` status (`complete`), `run_id`, SHA-256 checksums for
  `test.rds`, `patterns.rds` and declared artifacts, and no leftover
  `.staging_*` directories.
- Embedded `run_id` and `test_sha256` tags when present, plus full
  structural consistency between `test.rds` and `patterns.rds`: unique
  `(feature_id, group)` keys, matching samples, time grids, settings,
  `filtered_ids`, `size_factors`, count test statistics, dynamic selection gates,
  selected IDs, constant-row flags and recomputed cell means.

**Older saved runs.** Directories created before completion manifests were
added lack `manifest.json` and fail by default. Pass `--allow-legacy` to
benchmark an older saved run; all structural cross-checks between `test.rds`
and `patterns.rds` still run, and `--allow-legacy` never bypasses an
`in_progress` or corrupted `manifest.json`. To verify the integrity checks
and failure modes directly, run `pixi run --locked -e fast test-benchmark`.

## Reproduce the local checks

```bash
pixi run --locked -e fast demo-package
pixi run --locked benchmark-package results_package/demo 3 ward,degreport
pixi run --locked -e fast simulate-package
pixi run --locked -e fast benchmark-package results_package/simulation 3 ward results_package/simulation/input/truth.tsv
```

The runner reuses the stored count selection and transformed replicate values.
It preserves the package clustering method for both refits. Runs predating
the engine and method fields use DESeq2 and k-means. For a custom run,
call `test_timecourse(..., engine = "edgeR")`, then
`cluster_dynamic(test, method = "fuzzy")` and save both objects with
`save_validated_run()` from `benchmarks/lib/integrity.R`.
By default (`--scope=both`), it reports both **pooled** performance (all
selected feature-arm rows together via `cluster_dynamic()`, matching the
stored partition) and **per-arm** refits (fitting each arm separately with
the pooled fit's `method`, `k`, `nstart`, `iter_max` and active `pilot_size`).
We benchmark DEGreport per arm to match the unit of clustering.
[`degPatterns()`](https://lpantano.github.io/DEGreport/reference/degPatterns.html)
can include multiple groups with `col`, but assigns each feature one
cluster across the combined conditions. The pooled timecoursePatterns fit
assigns each selected feature-arm pair separately using common centers.
Each call times aggregation and clustering only, excluding package
installation, count testing, k search, resampling and rendering.
Algorithms see the same sample columns and feature order. Neutral internal
keys prevent ID rewriting in competing packages while original IDs are
preserved verbatim in every output table. Ward uses Euclidean distance
between standardized means and `ward.D2`. DEGreport uses `degPatterns` with
fixed `nClusters`, `minc = 0`, standardized profiles and plotting disabled.
Pairwise competitors are disabled above 5,000 varying profiles (in an arm,
or in pooled-only mode). Use `tcp` alone with k-means for larger runs. Medoids also require quadratic memory. The benchmark
sets OpenBLAS and OpenMP thread counts to one. Repetitions use consecutive
seeds.

- `benchmark/runs.tsv` records `scope` (`pooled` or `per_arm`), `group`,
  `method`, `count_engine`, `tcp_method`, `run`, `seed`, `pilot_mode`, `pilot_size`, `nstart`,
  `iter_max`, selected (`n`), constant (`n_constant`), varying (`n_varying`),
  `assigned`, `n_unassigned`, `coverage`, `varying_coverage`, requested and
  observed cluster counts, `elapsed_s`, `ari_tcp`, `ari_stored` (agreement
  with the stored `patterns.rds` fit), `truth_known_n`, `truth_missing_n`,
  `truth_n`, `ari_truth`, and any captured clustering warnings
  (`n_warnings`, `warnings`). Check coverage alongside ARI. Label IDs may
  differ across algorithms.
- `benchmark/summary.tsv` records input features, prefiltered exclusions,
  tested rows, gate exclusions, selected rows, constant rows, varying rows,
  stored coverage, and known vs missing truth counts per scope and arm.
- `benchmark/assignments.tsv` retains all selected rows (including constant
  rows as `NA`) with original `feature_id`, `scope`, `group`, `status`,
  `stored_cluster`, `truth` and per-run assignments.
- `benchmark/session.txt` records `run_id`, legacy mode, object and truth
  checksums, pooled vs per-arm notes, pilot settings, software versions and
  `sessionInfo()`.
- `manifest.json` and `run.txt` in the parent directory contain input and
  object checksums, settings, versions and timings for count testing and clustering
  including resampling.
- The demo has no independent ground truth. Its agreement scores alone
  cannot establish which algorithm is more accurate.

## Local development results

The demo contains 5,000 features and nine samples. The filters retained
4,500 for testing and selected 3,251 for clustering. The fixed-k package
run reproduced the fast workflow's DESeq2 statistics and cluster IDs
at seed 2298. Labels are computed separately. Two clusters containing
554 profiles showed a dip followed by recovery.

The 2 to 8 sweep at seed 42 chose four groups by average silhouette
(0.722). Both fits called 554 rows Dip and recovery, but only 515 of
those calls overlapped. Check feature IDs when comparing partitions.

The local runs used Linux x86-64, R 4.4.3, DESeq2 1.46.0,
timecoursePatterns 0.1.0.9000, DEGreport 1.42.0 and mclust 6.1.3.
See the [individual benchmark tables](results/) for the recorded runs.

| Method at k = 10 | Median seconds | Range in seconds | Median ARI vs package |
| --- | ---: | ---: | ---: |
| timecoursePatterns | 0.132 | 0.131 to 0.140 | 1.000 |
| Ward | 0.455 | 0.453 to 1.699 | 0.617 |
| DEGreport | 77.808 | 76.045 to 88.800 | 0.358 |

All three methods assigned all 3,251 selected features at each of the
three seeds. These are clustering times on one dataset, with other work
running on the machine. The difference between packages also reflects
their different computations and return objects. Separately, the demo's
DESeq2 step including transformation took 9.45 seconds and the k = 10 fit
including 20 replicate resamples took 2.60 seconds. Some resampled starts
reached the quick-transfer limit described below.

### Known shapes

The existing workflow simulation has two arms sharing one baseline, five
timepoints, three replicates per cell, 1,500 planted signals and 4,000 flat
features per arm. The DESeq2 gates selected 1,545 rows in arm A and 1,532
in arm B, including 78 flat rows combined. The pooled k = 5 fit assigned
the expected label to all 2,999 selected planted signals. This fixture
informed the label definitions. It is a regression test and independent
validation is still needed.

The 3 to 8 sweep chose k = 5 by average correlation silhouette (0.881).
Stability alone preferred k = 3 (0.992 at three vs 0.989 at five). The
separate arm benchmarks include selected flat rows in the truth scores.
We repeated the [matched comparison](results/simulation_methods.tsv)
on these same data with DEGreport 1.42.0. All three methods assigned every
selected row. Adjusted Rand index (ARI) compares the partition to the
planted classes without matching cluster numbers. An ARI of 1 indicates
identical partitions. Scores were unchanged across seeds 42, 43 and 44.

| Method at k = 5 | Arm A ARI | Arm B ARI |
| --- | ---: | ---: |
| timecoursePatterns | 0.963 | 0.973 |
| Ward | 0.963 | 0.973 |
| DEGreport | 0.610 | 0.602 |

For example, in arm A at seed 42, DEGreport grouped all 300 late rises
with all 300 sustained rises, and combined both transient classes.
timecoursePatterns separated these classes. This comparison uses the
known k on one familiar simulation. It cannot establish better biological
accuracy or better automatic selection of k. DEGreport emitted a ggplot2
deprecation warning for `aes_string()` on its first call.

To reproduce after generating the simulation, run the comparison in the
default environment. This replaces the benchmark tables in that run.

```bash
pixi run --locked benchmark-package results_package/simulation 3 ward,degreport results_package/simulation/input/truth.tsv --scope=per_arm
```

### How often are stable genes selected?

The [selection stress test](validation/selection.R) uses a separate
negative binomial simulation with 1,000 genes, a shared baseline, two
later timepoints and two balanced processing batches. Batch adjustment
is enabled. The mixed scenario has 200 genes changing in the same
direction in both arms, 100 in opposite directions and 100 changing
only in A. Each changing gene has an absolute endpoint log2 fold change
of 1.5. All other gene-arm pairs are stable. The global null has no
time effect. All runs use the configured prefilter, adjusted p-value
and transformed range gates. No k is needed to evaluate the gates.

Across [ten datasets per condition](results/selection.tsv), recall is
the fraction of planted changes selected. The false discovery proportion
(FDP) is the fraction of selected genes that were stable, defined as zero
when there were no calls. We average FDP over datasets within each arm.

| Independent replicates per cell | A recall | B recall | A mean FDP | B mean FDP |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 42.2% | 37.3% | 0.23% | 0.72% |
| 4 | 90.9% | 90.1% | 1.11% | 1.59% |

These estimates apply to this mixed simulation only. The two arms share
baseline libraries and are statistically dependent. The 1% adjusted
p-value cutoff is a selection rule. Do not interpret it as a measured
error rate for a dataset or a guarantee for the final cluster labels.

In the initial global null runs, no genes passed with two replicates.
With four replicates, one A run and two B runs each selected one gene.
We then ran [100 fresh global null datasets](results/selection_null.tsv)
with four replicates, seeds 6201 through 6300. **14 of 100 A fits and
7 of 100 B fits** selected at least one gene. There were 15 false calls
in A and 10 in B across 100,000 tested genes per arm. Under a global
null, any nonempty selection has FDP one. The percentage of fits making
any call and the fraction of genes selected answer different questions.

The observed frequency of nonempty selections warrants investigation.
As a diagnostic, we chose three datasets with false calls (6206, 6244
and 6263) and repeated both arms directly in DESeq2 1.46.0, using a
categorical time effect and a batch-only reduced model. All 6,000 adjusted
p-values agreed with the package. This locates the observed calls before
clustering. It does not identify their cause. The
[follow-up simulations](investigations/README.md) vary dispersion, replication,
the number of timepoints and batch structure. Real negative controls
would provide an additional check before making calibration claims.

Run from the repository root. Use new filenames for each invocation.

```bash
pixi run --locked -e fast install-package
export R_LIBS_USER="$PWD/.pixi/r-library" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 TZ=UTC
mkdir -p benchmarks/local
run=$(mktemp -d benchmarks/local/selection.XXXXXXXX)
pixi run --locked -e fast Rscript benchmarks/validation/selection.R "$run/selection.tsv"
pixi run --locked -e fast Rscript benchmarks/validation/selection.R "$run/null.tsv" null-followup
pixi run --locked -e fast Rscript benchmarks/validation/selection.R "$run/direct.tsv" direct-check
```

### Scaling and rare shapes

```bash
pixi run --locked -e fast install-package
R_LIBS_USER=.pixi/r-library OPENBLAS_NUM_THREADS=1 pixi run --locked -e fast Rscript benchmarks/scale.R
R_LIBS_USER=.pixi/r-library OPENBLAS_NUM_THREADS=1 pixi run --locked -e fast Rscript benchmarks/rare.R
```

One local run on synthetic profiles with six timepoints, three replicates,
ten shapes and 25 starts produced the following elapsed seconds. The pilot
initializes on at most 5,000 profiles and refines on all rows.

| Profiles | Full fit | Pilot fit |
| ---: | ---: | ---: |
| 1,000 | 0.049 | 0.099 |
| 10,000 | 0.327 | 0.543 |
| 50,000 | 2.488 | 1.299 |
| 100,000 | 6.204 | 2.008 |

At 100,000 profiles both fits reached the same within-cluster sum of
squares to four decimals. Several full-data starts hit R's quick-transfer
limit. The package refines a flagged winning fit with Lloyd iterations.
At 50,000 rows the pilot obtained a smaller objective. Outcomes depend on
the data, initialization, hardware and concurrent load.

In a separate stress test with four shapes, ten seeds and 10,000 rows,
the 500-row pilot sometimes missed a 25-row shape (mean best F1 of 0.61).
The 5,000-row pilot and full fits recovered that shape in all ten runs.
With only five rare rows, all three methods were unreliable. Examine
`results_package/rare.tsv` for individual seeds. The default uses all rows.
