# How well do clusters reproduce in new samples?

At a fixed five clusters, **15,887 of 16,645 genes (95.4%)** kept their
discovery cluster when measured in held-out zebrafish embryo pools. Fitting
both sample sets independently gave an adjusted Rand index (ARI) of **0.888**
on the 16,620 genes selected in both. These outcomes measure reproducibility.
No independent biological class labels were available to estimate accuracy,
selection recall, realized false discovery rate or rare-class recovery.

## Independent RNA timecourse

We used [White et al., eLife 2017](https://elifesciences.org/articles/30860)
and the [GRCz11, Ensembl 111 count release](https://doi.org/10.6084/m9.figshare.25858966.v1).
Each of 18 stages had five biological replicates, each a pool of 12 embryos.
The [analysis plan](../validation-plan.md) fixed the split, gates, cluster
counts and metrics before running the fits. Stage rank is the time axis.
Spacing between stages represents order and does not measure hours.

Replicates 1 to 3 at each stage formed the discovery set. Replicates 4 and 5
formed the validation set. Each set started from all 32,520 genes and used its
own mean filter, DESeq2 normalization, blind VST, likelihood ratio test and
selection. No library occurred on both sides. There was no batch or subject
variable in the supplied sample table. This is one split within one study.

- **Selection.** The two sets selected 16,811 and 16,700 genes. Of 16,891
  genes selected in either, 16,620 were shared (98.4% Jaccard overlap).
  Almost all genes passing the mean filter also passed both dynamic gates.
  The overlap therefore says little about specificity on stable genes.
- **Independent clustering.** ARI compares partitions on shared selected
  genes without requiring cluster numbers to align. ARI is 1 for identical
  partitions and approximately 0 for chance agreement.
- **Projection.** We held discovery centers fixed and used validation
  trajectories for every discovery hit present after validation prefiltering,
  including 25 that missed validation selection. The other 166 discovery hits
  were unavailable after filtering. Of the 16,645 projectable genes, 758
  moved. [Retention by cluster](../results/holdout.tsv) ranged from 94.4%
  for dip and recovery to 96.8% for decreasing.
- **Choosing k.** All three zebrafish fits favored three clusters by mean
  silhouette over k = 3 to 8. This was the lower boundary of the search.
  The five-cluster result evaluates a prespecified resolution. It does not
  establish an optimal number of biological programs.

![Discovery and held-out mean profiles for the same genes in five discovery clusters](replication.png)

## Fixed-k benchmarks

All selected rows received an assignment. Stability is mean peer Jaccard
over ten replicate resamples with selection fixed. Seed ARI is the minimum
pairwise ARI across three full fits. Ward ARI compares two fresh fits on
the same 2,000 uniformly sampled varying profiles per dataset. The all-pools
fit reuses both zebrafish splits and only describes the full dataset.

| Dataset | Tested | Selected | Stability | Seed ARI | Ward ARI | Silhouette choice |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Zebrafish discovery | 16,812 | 16,811 | 0.915 | 0.9996 | 0.631 | 3 |
| Zebrafish validation | 16,725 | 16,700 | 0.871 | 0.9951 | 0.676 | 3 |
| Zebrafish all pools | 16,766 | 16,766 | 0.904 | 1.0000 | 0.530 | 3 |
| WT ATAC | 73,528 | 54,493 | 0.846 | 1.0000 | 0.824 | 3 |
| Arid1a KO ATAC | 67,231 | 27,450 | 0.826 | 0.9959 | 0.595 | 3 |
| WT RNA | 13,398 | 9,107 | 0.826 | 1.0000 | 0.735 | 5 |

The [full table](../results/validation.tsv) includes timing and memory.
Across the six runs, elapsed time was 20 to 86 seconds and peak resident
memory was 874 to 1,164 MiB per fixed-k R process including I/O, DESeq2,
resampling and plotting. Full WT ATAC took 66.6 seconds and 1,046 MiB,
with a median 2.94 seconds for clustering alone. GNU time measured wall
time and maximum RSS. Some jobs ran concurrently with one BLAS and OpenMP
thread each. Timings are illustrative. Some starts hit R's quick-transfer
limit. All winning fits converged without Lloyd retries.

## T-cell checks and limitations

The [McDonald, Chick et al. study](https://doi.org/10.1016/j.immuni.2023.05.005)
provided the original demo. Full WT ATAC includes all 5,000 demo peaks in
129,076 standard-chromosome peaks. We used the [same nine libraries](../../demo/PROVENANCE.md)
and independently checked their counts against the source. KO ATAC used two
replicates each on days 3, 5 and 8. There was no naive KO sample. Both
ATAC runs use experiment 2 terminal effectors at day 8. Companion
[WT RNA](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE227634)
uses two, three and two replicates at days 3, 5 and 8, respectively. We kept
the day 8 TE columns as deposited. The other days used unsorted samples.
Sorting and experiment effects at day 8 cannot be separated from time here.
These separate fits do not test a genotype-by-time interaction.

The [published OCR comparison](../results/ocr.tsv) uses original Figure 1A
classes lifted to mm39, including the full conserved set. We retained 29,024
of 42,717 reference entries with an unambiguous one-to-one overlap. Of
these, 22,830 passed selection. Agreement on this subset was modest
(ARI 0.340). The numbered columns in the table give assigned counts by
cluster. F1 is the best single-cluster match within the mapped, selected
subset, chosen after fitting. It describes correspondence to those historical
classes, which used different peak definitions and selection rules.

Of 2,599 selected naive-specific matches, 2,341 were decreasing. The smaller
late-activation class was harder to isolate. Of its 914 mapped entries, 869
passed selection, 469 clustered as late increasing and 367 as dip and
recovery. Best F1 was only 0.219. A stable partition can combine or split
a biologically defined group.

## Reproduce from the repository root

The public test needs no T-cell files. Use Linux with GNU time and the
locked fast environment. The preparation script verifies SHA-256 hashes
and reads the raw count block only. Use a fresh directory on each run.

```bash
pixi run --locked -e fast install-package
mkdir -p benchmarks/local
V=$(mktemp -d benchmarks/local/validation.XXXXXXXX)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 TZ=UTC R_LIBS_USER="$PWD/.pixi/r-library"
curl -L --fail https://ndownloader.figshare.com/files/46453492 -o "$V/fish_samples.csv"
curl -L --fail https://ndownloader.figshare.com/files/46453495 -o "$V/fish_counts.csv"
pixi run --locked -e fast python benchmarks/validation/prepare.py "$V" "$V"
for id in discovery validation all; do
  pixi run --locked -e fast /usr/bin/time -f '%e %M' -o "$V/$id.time" \
    Rscript demo/run_package.R "$V/${id}_input" "$V/$id" 5 10 42 || break
  pixi run --locked -e fast Rscript benchmarks/compare.R "$V/$id" 3 tcp --scope=pooled || break
done
pixi run --locked -e fast Rscript benchmarks/validation/evaluate.R 2000 3,4,5,6,7,8 \
  "$V/discovery" "$V/validation" "$V/all"
pixi run --locked -e fast Rscript benchmarks/validation/holdout.R \
  "$V/discovery" "$V/validation" "$V/replication.png"
```

For the same-study checks, prepare the [full WT inputs](../../examples/tcell_motifs/build_inputs.R)
first. Add `--tcells WT_DIR ATAC_FILE RNA_DIR` to the preparation command
with the WT directory, source featureCounts file and directory of the three
uncompressed GSE227634 tables. Repeat the timing and comparison commands
using WT_DIR for wt and the generated ko_input and rna_input directories
for ko and rna. Pass those run directories to evaluate.R. With the original
mm39 BED sets available, run `Rscript benchmarks/validation/ocr.R WT_RUN WT_BED OCR_DIR`
in the same environment. Local matrices, BED sets and fitted objects are
excluded from the repository.
