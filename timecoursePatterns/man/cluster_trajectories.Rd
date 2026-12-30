\name{cluster_trajectories}
\alias{cluster_trajectories}
\alias{fit_trajectories}
\alias{print.timecourse_patterns}
\alias{plot.timecourse_patterns}
\title{Cluster time courses on a common grid}
\usage{
cluster_trajectories(values, samples, k = 10L, resamples = 0L,
  seed = 42L, nstart = 25L,
  iter_max = if (method == "fuzzy") 500L else 100L,
  turn_fraction = 0.25, baseline = "shared",
  selection = "silhouette", pilot_size = NULL, method = "kmeans")

fit_trajectories(means, k, seed, nstart = 25L, iter_max = 100L,
  pilot_size = NULL)

\method{print}{timecourse_patterns}(x, ...)

\method{plot}{timecourse_patterns}(x, ...)
}
\description{
Group standardized trajectories using centers shared across arms.
The lower-level function fits k-means on precomputed timepoint means.
}
\arguments{
\item{values}{Finite numeric feature-by-sample matrix. Supply transformed
measurements with unique feature and sample names. Signed values are allowed.}
\item{samples}{Data frame with unique \code{sample} IDs matching the columns,
numeric \code{time} and optional \code{group}. Omit group for a single arm.
Each arm must cover the same three or more distinct timepoints.}
\item{k}{Integer cluster count of at least two, smaller than the number of
varying trajectories and at most their number of distinct profiles.
For \code{cluster_trajectories}, a vector compares candidates using the selection criterion.}
\item{resamples}{Number of bootstrap fits per candidate. Positive values require
at least two samples per group-time cell. Comparing candidates by stability requires at
least two resamples. Increase this for a more precise estimate.}
\item{selection}{For a vector of k, maximize mean \code{"silhouette"}
(default) or mean \code{"stability"}. Ties favor the smaller k.}
\item{seed}{Nonnegative integer seed.}
\item{pilot_size}{By default use all profiles for random initialization
and Hartigan-Wong fitting. An integer greater than the largest k enables
k-means++ seeding and multiple starts on a uniform sample of up to this
many profiles. Refine the best pilot centers by Lloyd iterations on all
varying profiles. A small pilot may miss rare shapes.}
\item{method}{One of \code{"kmeans"}, \code{"medoids"}, \code{"fuzzy"}
or experimental \code{"rare"}. Only k-means supports pilot initialization.}
\item{nstart, iter_max}{Number of starts for k-means and fuzzy c-means,
and maximum iterations for all methods except medoids.}
\item{turn_fraction}{Fraction of centroid range an interior maximum or minimum
must clear both endpoints by to indicate a reversal, strictly between 0 and 1.}
\item{baseline}{Reserved group name for samples shared between arms.
If present, it must cover all and only the earliest timepoint.}
\item{means}{Finite numeric matrix of nonconstant trajectories, one named
feature per row and at least three columns in time order.}
\item{x}{A fitted \code{timecourse_patterns} object.}
\item{...}{Additional arguments for printing the summary table or drawing the panels.}
}
\details{
Average each group-time cell, then center each trajectory and divide by
its sample standard deviation. Each timepoint has equal weight in the fit.
Arms and replicate IDs within each cell are ordered by byte value so that
reordering the sample table preserves seeded fits and bootstrap draws.
Labels describe centroids. An interior dip can indicate recovery and an
interior peak can indicate a transient response. A transient rise ending
above the centroid mean and more than the turn threshold above baseline is
called transient increasing. Without a qualifying turn, a rising trajectory
is late if its trapezoidal area falls below the line joining the endpoints.
The area calculation uses the actual sampling intervals.

Medoids use Euclidean PAM from \pkg{cluster} and require quadratic memory.
Fuzzy c-means uses exponent two and retains the converged start with the
smallest weighted squared error among fits with all hard groups occupied.
Weights describe similarity and have no probability interpretation.
Experimental farthest-first k-medians starts with one random profile, adds
distant profiles and iterates coordinate medians using Manhattan distance.
It can isolate very small groups but can also select outliers or miss more
abundant groups. Check sensitivity to seeds and k.

Stability, silhouette and within-cluster sums of squares use hard assignments
(largest membership for fuzzy fits) and arithmetic group means.
Silhouette widths use correlation dissimilarity (one minus Pearson
correlation). Squared Euclidean distances on these standardized rows are
proportional to this dissimilarity. Average distances to each cluster are
computed from its centroid, size and within-cluster sum of squares. Singleton
widths are zero. This avoids constructing all pairwise distances.

Each resample draws whole columns with replacement within cells, reusing
the same baseline draw across arms. Stability is the mean Jaccard overlap
between each row's original and resampled cluster peers, excluding itself.
An empty union or a constant resampled row scores zero. If a draw has too
few distinct varying profiles for the largest k, fitting stops with the draw
number so all candidates are evaluated on the same set of draws.
Selection by mean stability over
varying rows can favor coarse partitions. Resampling assumes independent
replicates within cells and does not preserve pairing across timepoints.
}
\value{
\code{cluster_trajectories} returns a \code{timecourse_patterns} list.
\code{assignments} identifies rows of \code{means} and standardized
\code{profiles} by feature and arm. Constant rows are unassigned. Stability
is missing when disabled. The margin is one minus the ratio of assigned to
nearest competing squared distances, floored at zero. \code{clusters} and
\code{centers} summarize the clusters in descending size order.
\code{diagnostics} reports mean silhouette, stability and within-cluster sum
of squares by k. It records the final \code{algorithm}, \code{iterations}
and \code{converged} flag. For full-data k-means initialization, \code{initial_ifault}
is the winning Hartigan-Wong status code. A nonzero code triggers Lloyd
refinement (\code{fallback}). For pilot initialization the code is missing
and planned Lloyd refinement has \code{fallback = FALSE}.
\code{resample_fallbacks} counts retries across bootstrap draws for each k.
Warnings from other starts can occur even when the winning start converges.
Empty clusters or a failed final fit stop the analysis.
PAM iteration counts are unavailable. For fuzzy fits \code{membership}
gives one row per assignment and one column per cluster, with missing
entries for constant rows. For other methods this component is null.
\code{times} and \code{settings} record the grid and parameters.
\code{fit_trajectories} returns the underlying \code{\link[stats]{kmeans}}
object with its original numbering, \code{algorithm}, \code{converged},
\code{initial_ifault} and \code{fallback}. Its final iteration count is
\code{iter}. Print and plot return their input
invisibly. The plot shows fitted centers and interquartile bands across profiles.
}
\examples{
m <- rbind(a = c(0, 1, 3), b = c(0, 2, 3), c = c(4, 2, 0), d = c(4, 1, 0))
fit_trajectories(m, k = 2, seed = 42)$cluster
samples <- data.frame(sample = letters[1:6], time = rep(c(0, 1, 3), each = 2))
x <- m[, c(1, 1, 2, 2, 3, 3)]
colnames(x) <- samples$sample
fit <- cluster_trajectories(x, samples, k = 2, resamples = 5)
fit$assignments
fit$diagnostics
plot(fit)
cluster_trajectories(x, samples, k = 2, method = "fuzzy")$membership
}
