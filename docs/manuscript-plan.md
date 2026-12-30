# Using timecoursePatterns in a manuscript

**Decision for development build 0.1.0.9001.** Use the package now to
describe trajectories in replicated data on a common grid. Before using
a statistical claim in a paper, verify the experimental unit, choose the
corresponding test and complete the checks below for that claim. The
manuscript dataset and design have yet to be specified. This plan assumes
a biological application, with a separate track for software performance
claims. A stable software release is a separate decision.

## 1. Match each figure to a question

Start with one record per proposed panel. Fill in the biological question,
population, intervention, independent unit, sample IDs, time unit, primary
comparison, feature universe, effect measure, multiplicity family and
decision rule. Mark analyses already examined as exploratory. Date the
record and log subsequent changes with reasons.

| Proposed statement | Analysis and evidence | Limit on interpretation |
|---|---|---|
| A set of features shows a transient pattern | Show individual observations, timepoint means, standardized profiles and membership stability | Cluster names are descriptive. A peak between measured times is unresolved. |
| A feature changes over time in one arm | Use the categorical time test in `test_timecourse()` on counts. Report adjusted p-values and a prespecified effect estimate with uncertainty | An omnibus result does not identify the time or direction. The transformed range is a selection gate. |
| Responses differ by treatment | Use the appropriate joint model in `test_interaction()` on all eligible counts. Validate the design in section 4 | Separate within-arm calls or different cluster IDs cannot establish an interaction. |
| A particular time or contrast explains a difference | Fit the planned contrast in the underlying count model with matching design and offsets. Report effect, interval and correction across planned tests | The package's joint table alone supplies no contrast-specific effect size. |
| A pathway is overrepresented | Supply independent gene sets, a declared universe and a documented mapping to `enrich_patterns()` | Enrichment is exploratory and sensitive to selection and detectability. |
| The method is more accurate or faster | Follow the independent comparisons in section 6 | Reproducibility, runtime and biological accuracy are distinct outcomes. |

**Deliverable.** A dated analysis specification and a list of panels that
can proceed. Remove unsupported wording from the draft pending validation.

## 2. Audit the actual experiment before fitting

1. Freeze the full feature matrix, sample sheet and any externally derived
   size factors. Record source, assay, reference and annotation versions,
   upstream quantification, checksums and exclusions. Preserve the original
   sample and feature identifiers. Keep restricted data outside the repository.
2. Tabulate libraries by biological unit, arm, time, processing batch and
   cell population. Resolve technical replicates and repeated donors before
   counting independent observations. A library identifier alone cannot
   establish independence. If units recur across times, use a design and
   resampling procedure that preserve that dependency. The current package
   assumes independent libraries within cells and cannot fit subject effects.
3. Confirm at least three common numeric times. An actual shared baseline
   enters the matrix once under the reserved group name. Distinct controls
   stay in their arms. Do not invent missing cells or pool distinct baseline
   populations. Document unequal sampling intervals.
4. Check library QC, sample identity, replicate agreement, composition
   changes and batch overlap. Apply prespecified QC rules before viewing
   cluster labels. If time, treatment or cell composition is fully confounded
   with batch, limit the claim to the observed groups or obtain a better
   comparison. Batch adjustment cannot recover an unobserved contrast.
5. Run `check_design(samples, counts, batch = batch_name)` for count
   analyses. Repeat with `mode = "interaction"` for a joint model. Use
   `batch_name <- NULL` only when appropriate. For transformed values use
   `mode = "transformed"`. Save sample alignment, cell sizes, model rank
   checks, residual degrees of freedom and resampling eligibility.

**If using the CD8+ T-cell series**, review the [demo provenance](../demo/PROVENANCE.md).
The 5,000-peak example is a selected subset. Day 8 uses sorted terminal
effectors from experiment 2, whereas earlier samples are unsorted. The
48-hour libraries were excluded. Document which choices apply to the full
study. Inspect comparable populations separately where available. A curve
from this demo alone cannot separate time, population and experiment effects.
Use full study inputs for primary results and cite the original paper and
data accession. Keep the example as a software illustration.

**Deliverable.** A sample-flow table with exclusion reasons and a design
diagram. Stop formal testing if the target comparison is not estimable.

## 3. Freeze the primary analysis and sensitivity checks

- Select the count engine before inspecting outcomes. The current default
  is a DESeq2 likelihood ratio test. The optional edgeR quasi-likelihood
  test uses DESeq2 size factors. Record the normalization scope, any
  external offsets, prefilter, adjustment method and transformed range
  rule. DESeq2 uses its default independent filtering. edgeR applies BH
  per arm. If the paper claims a single error rate across arms, define
  and implement that family explicitly. Record missing adjusted p-values.
- Use raw integer counts for testing. For previously transformed values
  use `cluster_trajectories()` and describe upstream processing and
  selection. For counts, report the blind variance-stabilizing transform,
  batch adjustment if any, cell averaging and standardization within
  each feature and arm. Timepoints have equal weight in clustering.
- Specify pooled or separate fits, the primary method, fixed k or candidate
  grid and criterion, starts, maximum iterations, seed and resample count.
  Record the actual parameters from the fit. Version the study settings
  separately from the demo. Keep workflow thresholds in
  [config/config.yaml](../config/config.yaml) and workflow output templates
  in [workflow/paths.yaml](../workflow/paths.yaml).
- Use a joint fit for directly comparable cluster IDs. Count unique
  features and selected feature-arm rows separately. Report per-arm
  selection, constant profiles, unassigned profiles and the denominator
  for every comparison. Record failed fits, convergence and fallback flags.
- Predefine sensitivity analyses for nearby k values, seeds, selection
  gates, the alternative engine and influential independent units. Rerun
  the full pipeline for each leave-one-unit-out analysis where estimable.
  Compare selected IDs first, then partitions on matched rows with
  `compare_patterns()`. Keep exclusions and losses visible. If removing
  a unit makes a design unidentifiable, record that failure.

**Deliverable.** A versioned primary run and a sensitivity table. Flag
conclusions that depend on an individual unit or one analysis choice.
Bootstrap stability conditions on the selected features and transformation.
It cannot measure uncertainty in the entire discovery process.

## 4. Validate any between-arm inference

Do this before making a treatment-specific claim. Omit the interaction
analysis for a single arm.

1. For separate baselines, compare categorical arm by time against additive
   arm and time. For a common start, compare observed cell means against
   shared time means, entering each baseline library once. Include an
   estimable batch term in both models when applicable.
2. Verify the full and reduced model matrices, rank, nesting, offsets,
   retained IDs and degrees of freedom against an independent fit. The
   [current regression tests](../timecoursePatterns/tests/models.R)
   cover engine agreement on simulated designs. Extend them to the actual
   sample allocation. Test shuffled metadata and deliberate confounding.
3. Create a study-matched simulation plan before running it. Preserve the
   observed sampling times, library-size distribution, replication and
   batch imbalance. Under the null include shared time responses and, for
   separate baselines, persistent arm differences. Under alternatives vary
   effect size, onset, transient versus sustained change and signal prevalence.
   Include plausible higher dispersion and missing-library scenarios.
4. Run both engines on identical draws with fresh recorded seeds. Choose
   the number of draws for a stated Monte Carlo precision. For example,
   the standard error of a null event rate p over B independent datasets
   is approximately sqrt(p(1-p)/B). Report binomial intervals for the
   fraction of global-null datasets with any calls. In mixtures report
   mean false discovery proportion, power by effect and failure rates.
   Count zero discoveries as zero false discovery proportion. Report
   failed fits separately. Repeat with any downstream gates actually used.
5. Set acceptable error and precision bounds in the study specification
   before viewing results. If the primary procedure misses those bounds,
   investigate the design or model, preserve the initial analysis and
   evaluate changes on fresh draws. Keep the claim descriptive until
   resolved. Do not switch engines because one gives more discoveries.

**Deliverable.** A supplementary calibration table with denominators,
uncertainty, failed runs and the decision for each intended contrast.

## 5. Prepare manuscript figures and source data

| Output | Show | Include in source data |
|---|---|---|
| Design and QC | Sample allocation, exclusions, replicate agreement, batch and population | Sample-level metadata safe to share and QC definitions |
| Trajectory overview | Measured times, cluster sizes, centers and interquartile bands | Means, standardized profiles, assignments, stability and diagnostics |
| Representative features | `plot_feature()` on the test object for replicate points and means | Feature ID, selection rule for examples, values by sample, estimate and uncertainty |
| Arm comparison | Matched features, arm-only selections and an explicit denominator | Both arms' statistics, joint results and prespecified contrasts |
| Robustness supplement | Sensitivity across seeds, k, engines and withheld units | All settings, overlaps, agreement, coverage, failures and exclusions |

Specify how representative features were chosen before selecting panels.
Show the original measurement scale or transformed values alongside shape
plots. Bands across standardized features describe heterogeneity and should
not be labeled confidence intervals. For peaks mapped to genes, preserve
the mapping table, genome build, ambiguity rules and deduplication. Explain
whether the background consists of all tested features or only assigned
features. Report the set collection version and adjustment scope.

**Methods drafting template.** Replace every bracket from the frozen
analysis and omit unused steps.

> We analyzed [assay and feature universe] from [independent units per
> arm and time] with timecoursePatterns [version and commit]. We excluded
> [criteria and counts] and modeled [design, baseline and batch] using
> [engine, normalization and test]. We controlled multiplicity using
> [procedure and family] and applied [selection rules]. We averaged
> [transformation] within each arm and time and standardized each trajectory
> across measured times. We grouped [number of feature-arm rows] using
> [method, k and selection rule, starts and seed]. We assessed membership
> stability with [number] within-cell replicate resamples, holding selection
> and transformation fixed. We evaluated sensitivity to [analyses] and
> report [coverage and uncertainty].

## 6. Separate manuscript validation from software benchmarking

The [benchmark review](../benchmarks/investigations/README.md) documents
selection tradeoffs and overlapping public subsets used during development.
The [held-out study](../benchmarks/validation/README.md) measures agreement
on independently measured libraries. Neither supplies biological truth
for a new manuscript. The original simulation informed shape naming.

- For a biological application, prioritize an independent biological cohort,
  orthogonal measurement or prespecified positive and negative controls.
  Freeze reference centers, grid, preprocessing and rejection rules before
  inspecting validation outcomes. Report eligible, projectable, accepted
  and agreeing rows. Separate projection from independent refitting.
- For a software comparison, use an untouched study and independently
  generated labeled simulations. Match preprocessing, IDs, k, tuning budget,
  hardware and threads. Compare DEGreport per arm. Measure selection,
  clustering and end-to-end runtime separately. Include peak memory and
  failures. Use paired summaries and respect overlapping samples.
- Keep rare-shape clustering experimental. Report precision, recall, F1,
  common-class performance and coverage by prevalence and noise. Selecting
  the best cluster with known labels is an optimistic benchmark. Evaluate
  a frozen identification rule on new data before claiming rare-class
  discovery. Fuzzy weights are similarities, not calibrated probabilities.

## 7. Freeze and verify the submission

1. Record the exact Git commit used to generate figures, package version,
   source archive checksum, lockfile, operating system, R session,
   dependencies, seeds, thread counts and commands. Use a clean checkout
   at the recorded commit. Run the checks in [CONTRIBUTING.md](../CONTRIBUTING.md)
   plus `check-package`, `test-benchmark` and `test-parity` in the locked
   fast environment. Keep existing run directories untouched.
2. Save count test and clustering objects with `save_validated_run()` from
   [integrity.R](../benchmarks/lib/integrity.R). Save joint tests, contrasts,
   enrichment inputs and outputs separately with checksums. The clustering
   manifest does not cover every downstream table. Record inputs and scripts
   separately for transformed-only analyses. Generate each figure and table
   from the saved records and reconcile every reported count.
3. Have a second analyst reproduce the key numbers from an empty output
   directory. Compare IDs, statistics with documented numerical tolerance,
   selection, partition agreement and panel source data. Resolve differences
   before freezing. Check data permissions and remove private identifiers,
   raw inputs, credentials and machine-specific paths from shareable material.
4. Cite the exact software revision and underlying methods and datasets.
   The current repository citation describes the original workflow.
   Before a citable release, reconcile package and repository metadata,
   verify archive integration, obtain release approval and record the
   resulting persistent identifier if issued. A version tag triggers
   container publication. No tag is needed to pin a manuscript analysis.

**Submission criterion.** Every quantitative statement maps to a saved
table, a versioned command and a defined denominator. Every inferential
claim has an estimable design and matching validation. Document unresolved
limitations in the paper.
