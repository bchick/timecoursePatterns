# Independent validation protocol

Frozen 2026-12-29 before fitting. No tuning on the results.

- Primary external test uses [White et al.](https://elifesciences.org/articles/30860)
  zebrafish embryogenesis [GRCz11 release 1](https://doi.org/10.6084/m9.figshare.25858966.v1).
  Use raw STAR gene counts and stage order 1 through 18 as the numeric grid.
  Use replicate suffixes 1 through 3 for discovery and 4 and 5 for validation
  at every stage. Fit each split independently from counts, including filtering,
  normalization and selection. Use all five for a separate descriptive fit.
  Report selection overlap, adjusted Rand index (ARI) on jointly selected
  genes, and agreement of frozen discovery centroids on the validation profiles
  with the original assignments for all discovery hits available after validation
  prefiltering. Also report discovery cluster sizes and per-cluster retention.
- The full WT ATAC matrix (standard chromosomes, demo samples) tests scale.
  Compare to published mm39 OCR classes by exact one-to-one BED overlaps
  (one intersecting region on each side, excluding conflicts). Report coverage,
  selection fractions, ARI and best single-cluster F1 for each reference class,
  including late activation. These are same-study annotations, not ground truth.
- Use day 3, 5 and 8 KO ATAC with experiment 2 terminal effectors at day 8,
  and WT RNA with day 8 terminal effectors, as separate generalization checks.
  No fabricated KO baseline. No pairing or estimable experiment term assumed.
  The change in sorting at day 8 limits biological interpretation.
- Use package defaults for DESeq2 median-of-ratios normalization, global
  blind VST, categorical time LRT and the mean, adjusted p and range gates
  in config/config.yaml (10, 0.01, 0.5). No pilot. Use k = 5, 25 starts,
  100 iterations, seed 42 and 10 replicate resamples. Benchmark full
  partitions with seeds 42, 43, 44. Report assignment coverage, pairwise
  seed ARI, silhouette, mean peer stability and elapsed time. Record peak RSS
  for the individual fixed-k analysis process, including input and output.
- For a matched comparison within the pairwise memory guard, sample up to
  2,000 varying rows uniformly without replacement at seed 42 per dataset.
  Refit package k-means and Ward.D2 at k = 5 on exactly these same standardized
  trajectories and compare by ARI. Separately choose k by mean silhouette on
  all varying rows across k = 3 to 8 at seed 42 without additional resampling.
- No independent labels are available. No selection recall, true false discovery
  rate, class accuracy or rare-class recovery can be inferred from agreement.
