# Four investigations before release

The [plan](plan.md) was written before fitting. We tested development build
0.1.0.9000 using Linux, R 4.4.3, DESeq2 1.46.0, edgeR 4.4.0, Mfuzz 2.66.0
and TCseq 1.30.0. [Results](../results/investigations/) contain trial-level
measurements, split assignments and a marker summary. The downloaded R
packages, input matrices and fitted objects stay local.

## Findings

1. **Selection calibration.** At the configured 1% adjusted p-value cutoff
   and range gate, the package selected at least one gene in 15 of 192
   fully stable datasets. That includes 12 of 96 in the higher dispersion
   group. In 80 datasets with real changes it recovered 64.5% of signals,
   with mean false discovery proportion (FDP) 1.54%. Plain BH adjustment
   on the same LRT p-values gave the same aggregate results. The edgeR
   quasi-likelihood comparison gave 1 of 192, 61.9% recall and 0.49% mean
   FDP. The likelihood ratio test with known dispersions and offsets gave
   3 of 192. This last test uses edgeR and does not isolate one causal
   mechanism. See [calibration.tsv](../results/investigations/calibration.tsv).
2. **Public datasets.** With one library withheld at every time in each
   arm, 1,394 of 1,797 wild-type and 1,983 of 2,492 mutant yeast profiles
   retained their cluster. For Arabidopsis, 1,623 of 1,763 treated and
   1,362 of 1,755 mock profiles did so. These are projectable feature-arm
   pairs conditional on discovery. See [public.tsv](../results/investigations/public.tsv).
3. **Rare shapes.** With five rare profiles among 10,000 at high noise,
   mean best F1 was 0.002 for the default and 1.000 for a farthest-first
   start. Replacing 50 common trajectories with random outliers reduced
   the latter to 0.324. One 500-row pilot failed to converge at the
   default limit. The [trial table](../results/investigations/rare.tsv)
   flags its successful retry at 500 iterations. The retry was added after
   encountering the failure. No runs were dropped.
4. **Matched comparisons.** Mean adjusted Rand index (ARI) against planted
   classes was 0.995 and 0.752 at the two noise levels. TCseq k-means tied
   our scores. Mfuzz gave 0.970 and 0.706. TCseq medoids had the strongest
   initial agreement between separate fits to training and held-out
   public data. Ten additional matched subsets favored medoids in nine
   Arabidopsis and four yeast comparisons. They took about ten times as
   long. See [methods.tsv](../results/investigations/methods.tsv) and
   [subsets.tsv](../results/investigations/subsets.tsv).

DESeq2 remains the default. A follow-up rotating the withheld yeast replicate
found that QL selected fewer genes in all six arm comparisons. Across
these overlapping fits, 8,097 of 8,099 QL selections were also LRT
selections. See [sensitivity.tsv](../results/investigations/sensitivity.tsv).
There are no independent labels to determine which additional calls were
correct. The new edgeR interface reproduced every row of this table and
matched direct quasi-likelihood fits across the six arm comparisons.

## Follow-up in development build 0.1.0.9001

The [rare-shape follow-up](../results/investigations/rare_methods.tsv)
tests the package's experimental farthest-first Manhattan k-medians.
We generated 120 new draws with 10,000 profiles, two rare shapes (dip
and pulse), three prevalences and two noise levels. Each draw was also
evaluated after replacing 50 common profiles with noise. We fit four
centers, froze them and projected independent measurements of the same
shapes. The initial Euclidean assignment with coordinate medians could
fail to converge. We switched to a consistent Manhattan objective before
these draws. This was exploratory method development.

| Rare profiles | k-means F1 | Experimental F1 | k-means F1 with rejection | Experimental F1 with rejection |
|---:|---:|---:|---:|---:|
| 5 | 0.234 | 0.446 | 0.161 | 0.385 |
| 25 | 0.493 | 0.749 | 0.370 | 0.804 |
| 100 | 0.971 | 0.806 | 0.993 | 0.808 |

The table averages best-cluster F1 across shapes, noise and outlier
conditions. Rejected rare rows still count as misses. Using the upper
whisker of the training distances as a limit rejected 97.95% of noise
profiles for k-means and 97.65% for k-medians. Both kept about 99% of
the planted profiles overall. Even so, rejection lowered recovery of
the smallest group. The limit is illustrative. No cutoff is imposed
by default. Keep k-means as the general default.

On the [same public subsets](../results/investigations/package_methods.tsv)
used to compare medoids, the package reproduced the earlier k-means and
PAM agreement scores. Each row below averages ten overlapping subsets
of 1,000 profiles at k = 5 and seed 42. The metric is adjusted Rand
index between separate training and held-out partitions.

| Study | k-means | Medoids | Fuzzy | Experimental k-medians |
|---|---:|---:|---:|---:|
| Fission yeast | 0.539 | 0.526 | 0.508 | 0.502 |
| Arabidopsis | 0.611 | 0.634 | 0.643 | 0.592 |

At least one fuzzy fit failed at the original 100-iteration limit in
13 of 20 comparisons. We increased the fuzzy default to 500 based on
that result and reran all subsets. Every pair converged. These samples
informed development. Independent validation is still needed.

## How to interpret the comparisons

- The global null has zero expected time effects. FDP is one whenever
  any gene is selected and zero otherwise. In mixtures we average the
  fraction of calls that are false over datasets, counting an empty set
  as zero. Dispersions were 0.02 or 0.16 plus twice the reciprocal of
  baseline abundance. The known-dispersion test uses the generating
  values and still estimates batch coefficients where appropriate.
  The other methods use DESeq2 relative library sizes. Every test uses
  the same prefiltered rows and transformed range gate within a dataset.
- [Bioconductor fission](https://bioconductor.org/packages/fission/)
  supplies gene counts for wild type and an atf21 deletion strain over
  six times in [Leong et al.](https://pubmed.ncbi.nlm.nih.gov/24853205/).
  [GSE266991](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE266991)
  supplies normalized Arabidopsis TPM values. We used log2(TPM + 1)
  and both arms for the union of the 1,000 most variable genes in
  each training arm by timepoint range. The [published ORE1 response](https://pmc.ncbi.nlm.nih.gov/articles/PMC12393414/)
  peaked at 24 hours after coronatine in both splits. See
  [ore1.tsv](../results/investigations/ore1.tsv). The two studies use
  different selection rules. Neither is a test of an interaction.
- In yeast, one k-means start warned about the quick-transfer limit.
  Both final public fits converged with no winning-fit or resample
  retries. We held out libraries within studies. The split does not
  establish independence of cultures or subjects. The two treatment
  arms have separate baselines. Resampling assumes independent libraries.
- Each method received the same 1,000 profiles and k = 5. The public
  comparison refits both matrices independently and uses a training-based
  selection. It is distinct from projection onto the full frozen fit.
  For synthetic data we used five classes of sizes 400, 250, 200, 100
  and 50 with independent Gaussian observation noise. Scores use the
  hard assignments returned by fuzzy methods. Mfuzz estimates its
  fuzzifier, and TCseq uses the c-means default. Both k-means methods
  use 25 starts. Three seeds measure sensitivity to initialization.
  The later medoid comparisons use overlapping subsets of the same
  studies, with seed 42. Timings exclude most preprocessing and were
  measured under concurrent load. They are illustrative.
- For rare-class scoring, outliers contribute to false positives for F1
  but are excluded from overall ARI. The best F1 uses the known rare labels
  to identify the best cluster after fitting. Real users lack that information.
  The farthest-first experiment uses one Lloyd fit. The other methods
  optimize over multiple starts. The procedure was exploratory.

## Reproduce

Run from the repository root. To verify the curated results and render
the [report](report.Rmd) offline, use the default Pixi environment.

```bash
pixi run --locked Rscript tests/test_investigations.R
pixi run --locked Rscript -e 'rmarkdown::render("benchmarks/investigations/report.Rmd", output_dir = ".pixi", output_file = "benchmark-review.html")'
```

To repeat the experiments, use a new directory. The setup script needs
network access, a compiler and sha256sum. It verifies the source archives
against [pinned hashes](sources.sha256) before installing into an isolated
library. The competing packages are benchmark-only dependencies. The Tk display
warning from Mfuzz and the TCseq element import warning did not affect
these noninteractive runs.

```bash
pixi run --locked install-package
mkdir -p benchmarks/local
D=$(mktemp -d "$PWD/benchmarks/local/investigate.XXXXXXXX")
pixi run --locked bash benchmarks/investigations/setup.sh "$D"
export R_LIBS_USER="$D/lib:$PWD/.pixi/r-library" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 TZ=UTC
scripts=benchmarks/investigations
pixi run --locked Rscript "$scripts/calibration.R" "$D/calibration.tsv"
pixi run --locked Rscript "$scripts/rare.R" "$D/rare.tsv"
pixi run --locked Rscript "$scripts/public.R" "$D/GSE266991_TPM_Matrix.csv.gz" "$D/results"
pixi run --locked Rscript "$scripts/methods.R" "$D/results" "$D/results/methods.tsv"
pixi run --locked Rscript "$scripts/methods.R" "$D/results" "$D/results/subsets.tsv" subsets
pixi run --locked Rscript "$scripts/yeast_sensitivity.R" "$D/results/sensitivity.tsv"
pixi run --locked Rscript "$scripts/rare_methods.R" "$D/results/rare_methods.tsv"
pixi run --locked Rscript "$scripts/package_methods.R" "$D/results" "$D/results/package_methods.tsv"
cp "$D/calibration.tsv" "$D/rare.tsv" "$D/results/"
pixi run --locked Rscript tests/test_investigations.R "$D/results"
```

Set CALIBRATION_CORES and RARE_CORES for optional parallelism on Linux.
The original runs used five and four workers respectively. All random
draws use explicit seeds. Elapsed times vary.
