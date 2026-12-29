# Clustering without DEGreport

For an installable tool and shared cluster IDs across arms, see the
[timecoursePatterns package](../timecoursePatterns/README.md).
This page covers the per-arm Snakemake workflow.

Run the demo with `pixi run --locked -e fast demo-fast`. The fast environment
shares its package versions with the default environment and omits DEGreport.
DESeq2 still handles counts. Both workflows apply the same filters and naming
rules. The fast demo writes to `results_fast/` so the original demo can stay
in `results/`.

For your own counts, include these settings in your dataset config.

```yaml
cluster:
  method: kmeans
  kmeans:
    k: 10
    k_range: null
```

```bash
pixi run --locked -e fast postinstall
pixi run --locked -e fast snakemake --configfile my_config.yaml -j 4
```

The environment controls which packages are installed. Your config selects
the method. Use the default Pixi environment for a DEGreport run.

## Check package parity

Run `pixi run --locked -e fast test-parity`. It fits the bundled counts
independently with the package and the fast workflow in temporary storage.
At seed 2298 it checks the full set of tested feature IDs, DESeq2 results,
transformed ranges, dynamic flags and exact cluster IDs after matching by
feature ID. It also checks the winning fit's convergence and fallback
diagnostics against the workflow provenance. Shape labels are specific to
each implementation.

## Where the time goes

The model saves each arm's transformed timepoint means. The k-means rule
reads these directly, standardizes each feature over time and fits all
nonconstant selected features with R's `stats::kmeans`. It needs neither the
DESeq2 object nor an all-pairs distance matrix. The class naming step still
builds its small tree over the cluster centroids.

With a fixed k and `k_range: null`, the selection table contains one
`fixed_k` row. Its silhouette is missing by design. Set `k_range: [2, 15]`
to compare candidate values. The fit uses the same seed for each candidate,
so including extra k values leaves the chosen fixed-k partition unchanged.
For automatic selection, supply a range and set `k: null`.

## Interpreting the demo

With k = 10 and the demo seed, the fixed-k and full-sweep k-means cluster
tables matched byte for byte. Comparing k-means with DEGreport, 1,141 of
3,251 dynamic peaks changed final class. The adjusted Rand index was 0.436.

For 221 peaks, DEGreport led to a Decreasing label and k-means led to Late
Increasing. Their average z-scores at days 0, 3, 5 and 8 were 0.49, -1.25,
-0.17 and 0.93. The dip and recovery are worth inspecting before assigning
a biological interpretation to either label.

At the same k-means seed and k = 10, the standalone package labels 218
of these 221 profiles Dip and recovery and three Late increasing. The
partition matches the fast workflow. The change comes from describing
each centroid directly and checking both endpoints for a reversal.

To compare two local runs, run both demos from the repository root, then
run the following R code.

```r
classes <- function(dir) {
  read.delim(file.path(dir, "clusters/WT_clusters.tsv"),
             colClasses = c(feature_id = "character"))
}
a <- classes("results")
b <- classes("results_fast")
stopifnot(!anyDuplicated(a$feature_id), !anyDuplicated(b$feature_id),
          setequal(a$feature_id, b$feature_id))
b <- b[match(a$feature_id, b$feature_id), ]
table(degpatterns = a$supercluster_label, kmeans = b$supercluster_label)
mclust::adjustedRandIndex(a$supercluster_label, b$supercluster_label)
```

## Standalone R interface

For an already selected matrix of timepoint means, only base R and the
standard stats package are needed. Rows must be finite, nonconstant
trajectories with unique names. Keep columns in time order.

```r
source("workflow/scripts/lib/trajectories.R")
means <- rbind(a = c(1, 2, 4), b = c(12, 13, 16),
               c = c(8, 4, 1), d = c(8, 3, 1))
fit <- fit_trajectories(means, k = 2, seed = 42)
fit$cluster
fit$centers
```

This returns the raw k-means fit. The workflow separately renumbers groups
by size, enforces the minimum size and names trajectory classes. For a
matching partition, use the same input order, number of starts and the
effective `kmeans` seed from the arm's manifest entry.
