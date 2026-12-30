\name{check_design}
\alias{check_design}
\alias{test_interaction}
\title{Check a time course design and test for different responses across arms}
\description{
Validate library matching, replication and model rank before fitting.
Test whether temporal responses differ between arms using independent libraries.
}
\usage{
check_design(samples, values = NULL, batch = NULL, baseline = "shared",
  mode = "counts", resamples = 0L)

test_interaction(counts, samples, min_mean = 10, size_factors = NULL,
  batch = NULL, baseline = "shared", engine = "DESeq2")
}
\arguments{
\item{samples, baseline}{Sample metadata and reserved name for a common
baseline as in \code{\link{cluster_trajectories}}.}
\item{values}{Optional feature-by-library matrix. Supply raw counts unless
checking transformed data. Omit for a metadata-only check.}
\item{mode}{Check per-arm models (\code{"counts"}), one joint model
(\code{"interaction"}) or the grid alone (\code{"transformed"}).}
\item{resamples}{A positive number of planned bootstrap draws requires
at least two replicates in every cell.}
\item{batch}{Optional column naming a categorical batch in both count
models. Adjust transformed data before supplying it.}
\item{counts, min_mean, size_factors, engine}{Raw count matrix, global
mean filter, optional named normalization factors and engine as in
\code{\link{test_timecourse}}.}
}
\details{
Time is categorical. With separate baselines the test compares arm by
time interaction against additive arm and time effects. With a common
baseline each library enters once. The full model has a mean for each
observed cell, the reduced model one per time. This tests equality of
all arms at each later time assuming a common start. A joint discovery
does not identify which arm or time caused the difference.
Both models include any supplied batch. Pairing and repeated measures
are unsupported. The test fits all retained features jointly across
arms, independently of within-arm selection.
}
\value{
\code{check_design} returns the mode, library count, shared baseline
indicator, replicate matrix, residual degrees of freedom, resampling
eligibility and column indices in sample sheet order. Invalid designs stop
with an error. Model rank does not guarantee successful normalization.
\code{test_interaction} returns one statistics table with feature ID,
normalized mean, likelihood ratio or quasi-likelihood F statistic,
p-value and adjusted p-value, plus filtered IDs, normalization factors,
full and reduced formulas, shared baseline indicator, arms, times and engine.
}
\examples{
s <- expand.grid(time = 0:2, group = c("a", "b"), replicate = 1:3)
s$sample <- paste0("s", seq_len(nrow(s)))
check_design(s, mode = "interaction")
if (requireNamespace("DESeq2", quietly = TRUE) &&
    requireNamespace("edgeR", quietly = TRUE)) {
  set.seed(20)
  x <- matrix(rnbinom(200 * nrow(s), mu = 80, size = 10), 200,
              dimnames = list(paste0("g", 1:200), s$sample))
  result <- test_interaction(x, s, engine = "edgeR")
  head(result$statistics)
}
}
