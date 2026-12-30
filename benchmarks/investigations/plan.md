# Pre-analysis plan for the development build

Keep defaults unchanged during evaluation. Report failures and full denominators.
The first null study, demo and existing shape simulation informed this plan.
These exploratory benchmarks cannot establish universal superiority.

1. **Selection.** Simulate single arms with 1,000 genes, two or four
   replicates, three or five evenly spaced times, low or high dispersion,
   with or without two balanced batches. Use 12 null and five mixed
   datasets per combination. For 300 mixed signals use balanced directions
   and endpoint log2 change of magnitude 1.5. Compare the package LRT,
   unfiltered BH on its raw p-values, and edgeR quasi-likelihood with the
   same design, relative library offsets, retained rows and range gate.
   Report any false calls per null dataset, mean FDP and recall in mixtures,
   including prefilter losses. Compare the LRT with a known-parameter
   likelihood ratio to probe small-sample calibration. Pool across scenarios
   for precision and show each factor. Treat these as diagnostics.
2. **Independent arms.** Use Bioconductor fission and GEO GSE266991.
   Each arm has its own baseline. For each time and arm hold out the last
   library by ID. Verify the grid and identities before fitting. Use raw
   counts and DESeq2 for yeast and log2(TPM + 1) for Arabidopsis. In plants
   use the top 1,000 by range per arm in training. Use five common clusters,
   seed 42, ten resamples. Report coverage, stability, agreement across arms
   relative to independent assignment with the same marginals, and frozen
   projection agreement on unseen libraries. One validation library per cell
   cannot support new count tests. Use separate blind transformation for
   the held-out yeast libraries. Check whether many yeast responses are
   shared and whether ORE1 (AT5G39610) peaks at 24 hours under COR.
   These are descriptive checks with no independent class labels.
3. **Rare classes.** Vary class counts (5, 25, 100 in 10,000), noise
   (0.2 or 0.6) and ten new independent draws per cell, four known shapes.
   Compare the default with a 500-row pilot, full-size k-means++ pilot
   and a prespecified exploratory farthest-first initialization. Use best
   rare-cluster F1, overall adjusted Rand index (ARI) and individual trials.
   Challenge gains with scattered outliers before recommending any change.
4. **Matched methods.** At fixed k use identical standardized matrices for
   timecoursePatterns, Ward, Mfuzz and TCseq, and include a medoid baseline.
   Compare the two public studies on a deterministic uniform subsample of up
   to 1,000 training profiles with matched validation rows. Also use new
   synthetic time courses with unequal class frequencies and measurement
   noise. Compare adjusted Rand index against planted truth or between
   independent fits, coverage, timing and three seeds. Report hard partitions
   for fuzzy methods. Do not treat agreement between methods as accuracy.

A broad feature expansion needs credible selection calibration, robust rare
class recovery and reproducible behavior in both public studies. If these
conflict, prioritize the limitations over new interfaces. Keep existing
package defaults, workflow, and all previous run directories intact.
