\name{test_timecourse}
\alias{test_timecourse}
\alias{cluster_dynamic}
\alias{analyze_counts}
\alias{print.timecourse_test}
\title{Test counts for change over time and cluster selected trajectories}
\description{
Fit a categorical time test per arm. Reuse the fitted test when
changing selection thresholds, seeds or clustering options.
}
\usage{
test_timecourse(counts, samples, min_mean = 10, size_factors = NULL,
  batch = NULL, baseline = "shared", engine = "DESeq2")

cluster_dynamic(test, k = 10L, fdr = 0.01, min_range = 0.5,
  resamples = 0L, seed = 42L, nstart = 25L,
  iter_max = if (method == "fuzzy") 500L else 100L,
  turn_fraction = 0.25, selection = "silhouette", pilot_size = NULL,
  method = "kmeans")

analyze_counts(counts, samples, ..., min_mean = 10, size_factors = NULL,
  batch = NULL, baseline = "shared", engine = "DESeq2")

\method{print}{timecourse_test}(x, ...)
}
\arguments{
\item{counts}{Matrix of raw nonnegative integer counts. Rows are uniquely
named features, columns are uniquely named samples.}
\item{samples, baseline}{Sample data frame and reserved baseline group
as in \code{\link{cluster_trajectories}}. Each arm needs residual degrees
of freedom for dispersion estimation.}
\item{min_mean}{Minimum global mean raw count. All-zero rows are excluded.}
\item{size_factors}{Optional positive finite numeric vector named by sample.
Otherwise DESeq2 estimates factors globally for transformation and separately
in each arm for testing.}
\item{batch}{Optional name of a categorical sample column. Include batch in
both test models and use limma to remove its effect from transformed values,
preserving group-time cell means.}
\item{engine}{Use \code{"DESeq2"} for the likelihood ratio test or
\code{"edgeR"} for the quasi-likelihood F test with edgeR 4.4 or later.}
\item{test, x}{A \code{timecourse_test} from \code{test_timecourse}.}
\item{k, resamples, seed, nstart, iter_max, turn_fraction, selection, pilot_size, method}{Clustering options
as in \code{\link{cluster_trajectories}}.}
\item{fdr}{Select adjusted p-values strictly below this threshold in (0, 1].}
\item{min_range}{Minimum range of transformed timepoint means within an arm.}
\item{...}{Clustering and selection arguments for \code{cluster_dynamic},
or additional arguments to print the sample table.}
}
\details{
Requires DESeq2 and SummarizedExperiment. Each engine compares
a categorical time model to one omitting time, with the same batch terms.
Adjusted p-values come from the default DESeq2 results for each arm. Changing
the threshold reuses those results, including the original independent filter.
The edgeR engine uses DESeq2 size factors as proportional effective
library sizes, fits \code{glmQLFit} and applies Benjamini-Hochberg
correction within each arm. Its statistic is an F statistic. Results
can differ between engines. Choose the test before examining discoveries.
For clustering, transform all samples together with a blind variance
stabilizing transformation. Use the full transform for small datasets.
A feature can pass selection in one or more arms. Bootstrap estimates
condition on the fitted transformation and selected features.
}
\value{
\code{test_timecourse} returns a \code{timecourse_test} list of
\code{statistics}, transformed \code{values}, sample \code{design},
\code{settings}, \code{filtered_ids} and \code{size_factors}. Print
returns this object invisibly. \code{cluster_dynamic} returns a
\code{timecourse_patterns} as in \code{\link{cluster_trajectories}},
with test statistics including a \code{dynamic} flag, filtered feature
IDs and normalization factors. It stops if selection leaves too few
varying trajectories. \code{analyze_counts} runs both steps.
}
