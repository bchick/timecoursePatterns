\name{compare_patterns}
\alias{compare_patterns}
\alias{enrich_patterns}
\alias{plot_feature}
\alias{report_patterns}
\title{Compare partitions, inspect individual features and summarize a fit}
\description{
Match profiles by feature ID, test set overlap within arms, draw individual
time courses or generate a self-contained HTML summary.
}
\usage{
compare_patterns(x, y, group_x = NULL, group_y = group_x)

enrich_patterns(object, sets, universe, group = NULL)

plot_feature(object, feature_id, group = NULL, ...)

report_patterns(object, file, title = "Timecourse patterns", overwrite = FALSE)
}
\arguments{
\item{x, y, object}{Fitted \code{\link{cluster_trajectories}} or
\code{\link{cluster_dynamic}} result. For \code{plot_feature} supply
a \code{\link{test_timecourse}} result to include replicate measurements.}
\item{group_x, group_y}{Optional single arm in each fit. Omit to match
by feature and arm. Fits must have the same numeric time grid.}
\item{sets}{Uniquely named list of character feature ID vectors.}
\item{universe}{Explicit character vector of background IDs containing
all assignments in the requested arms. Duplicates are dropped.}
\item{group}{One arm for enrichment, or one or more arms to plot.
Omit for all available arms.}
\item{feature_id}{One character ID.}
\item{...}{Graphical arguments for the initial plot, such as \code{main}.}
\item{file, title, overwrite}{Output file in an existing directory,
plain text report title and whether to replace an existing file.}
}
\details{
Compare only assigned pairs for agreement metrics. Cluster numbers can
differ even for identical partitions. A missing assignment row is marked
absent. Profile differences are root mean squares on the standardized scale.

Enrichment uses upper-tail hypergeometric tests for each set intersected
with the universe and each observed arm and cluster combination. Choose
all tested features to include selection effects, or the assigned IDs
within an arm to condition on selection. Benjamini-Hochberg adjustment
covers all tests returned in one call. Interpret overlaps as exploratory,
especially when feature detectability varies across sets.

The plot shows transformed measurements with lines joining cell means.
Only means are available from a cluster fit. Shared baseline measurements
appear once per displayed arm. Reports require \pkg{knitr} and PNG support.
}
\value{
\code{compare_patterns} returns paired rows, comparable and total row
counts, a contingency table, Jaccard indices and the adjusted Rand index
(missing for fewer than two comparable rows).
\code{enrich_patterns} returns set and cluster sizes, observed and expected
overlap, fold enrichment, p-values and adjusted p-values by arm and cluster.
\code{plot_feature} invisibly returns the plotted group, time, value and mean.
\code{report_patterns} invisibly returns the normalized HTML file path.
}
\examples{
s <- data.frame(sample = letters[1:3], time = 0:2)
x <- rbind(g1 = 1:3, g2 = c(1, 1, 3), g3 = 3:1, g4 = c(3, 1, 1))
colnames(x) <- s$sample
a <- cluster_trajectories(x, s, k = 2)
b <- cluster_trajectories(x, s, k = 2, method = "fuzzy")
compare_patterns(a, b)$jaccard
enrich_patterns(a, list(rising = c("g1", "g2")), rownames(x))
plot_feature(a, "g1")
if (requireNamespace("knitr", quietly = TRUE) && capabilities("png")) {
  report_patterns(a, tempfile(fileext = ".html"))
}
}
