# Package development plan

Build on the [four investigations](../benchmarks/investigations/README.md).
Maintain DESeq2 and k-means defaults, the workflow's seed 2298 behavior and
existing saved fits. All new methods are opt-in. Preserve previous run
directories and keep publication a separate decision.

## 1. Validate designs and test counts

- Expose sample alignment, replication and batch estimability with
  `check_design()`. Fail before model fitting when the design is invalid.
- Add an edgeR quasi-likelihood option using the same DESeq2 size factors,
  transformed values and range gate as the calibration study.
- Add `test_interaction()` for independent libraries. Use nested models
  for separate baselines. For a shared baseline, model it once and test
  equality of the post-baseline responses conditional on the common start.
- Verify matched test statistics against direct engine calls. Exercise
  shuffled sample IDs, confounded batches and simulated arm differences.

## 2. Compare clustering choices

- Add medoid and fuzzy fits with diagnostics, memberships, bootstrap
  support and projection. Preserve the default clustering code path.
- Develop an experimental rare-shape mode using farthest-first starts and
  outlier resistance. Evaluate on fresh draws, also reporting coverage
  and the effect on common groups. Keep limitations visible.

## 3. Support interpretation

- Allow explicit distance and margin limits in prediction. Show why a
  profile was rejected and preserve constant-profile handling.
- Add replicate-level `plot_feature()`, cross-fit `compare_patterns()`,
  set-based `enrich_patterns()` with an explicit background and multiplicity
  correction, and offline `report_patterns()` with diagnostics and provenance.

## 4. Verify and document

- Document exported interfaces with runnable examples and a worked guide.
  Exercise new and legacy behavior with package tests, installed-archive
  smoke tests, benchmark checks, static checks and fast workflow parity.
- Record results and remaining scientific limitations. Keep changes local.

## Execution record for 0.1.0.9001

All four stages are implemented locally. The
[multi-arm guide](../timecoursePatterns/vignettes/multi-arm-designs.Rmd)
walks through preflight checks, joint testing and interpretation. See the
[follow-up experiments](../benchmarks/investigations/README.md#follow-up-in-development-build-0109001)
for the paired comparisons, input sources and reproduction commands.

- The edgeR interface reproduced the direct yeast analysis across three
  withheld replicate choices in each of two arms. On simulated data the
  joint tests matched both engines for separate and shared baselines.
- Mean agreement across the ten overlapping public subsets per study
  favored k-means in yeast and fuzzy c-means in Arabidopsis. Increasing
  the fuzzy limit to 500 made all 20 comparisons converge. The k-means
  default remains 100 iterations.
- The experimental method improved recovery at five and 25 rare profiles
  per 10,000, with lower F1 at 100. Rejection sometimes discarded genuine
  rare profiles despite high overall coverage.
- The Linux source archive passed R CMD check with the manual build
  disabled. All three vignettes ran and were available after installation
  in a clean user library. Benchmark integrity, workflow parity at seed
  2298, input precision, batch protection, fast integration, static and
  end-to-end tests passed.

Keep this build available for evaluation. Before a stable release,
measure false discoveries and power of the joint tests under both
baseline designs. Include unequal arm sizes and batch imbalance. Validate
rare-profile recovery on external labeled observations with frozen
settings. The current tests assume independent libraries. They do not
establish validity for repeated measures.
