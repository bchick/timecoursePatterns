\name{compare_arms}
\alias{compare_arms}
\alias{predict.timecourse_patterns}
\title{Compare arms or assign new profiles to fitted clusters}
\description{
Compare shapes across arms within one fit or use its fixed centroids to
classify new measurements.
}
\usage{
compare_arms(object, arm_a, arm_b)

\method{predict}{timecourse_patterns}(object, newdata, samples, baseline = "shared", ...)
}
\arguments{
\item{object}{A \code{timecourse_patterns} fit.}
\item{arm_a, arm_b}{Two different group names in the fit.}
\item{newdata}{Transformed numeric measurements as for
\code{\link{cluster_trajectories}}. The feature IDs may be new.}
\item{samples, baseline}{Sample data and shared group for the new measurements.
The numeric time grid must match the fitted grid.}
\item{...}{Reserved for future use.}
}
\value{
\code{compare_arms} returns a data frame for the union of selected features
in the two arms, including status, cluster and label per arm. Cluster equality
and root mean squared difference between standardized profiles are missing
unless both profiles were assigned. This is a descriptive comparison.
It does not test a group-by-time interaction.

\code{predict} returns a data frame of assignments to the nearest centroid
with Euclidean distance and separation margin. Exact ties take the lowest
cluster ID. Every varying profile is assigned, even if distant from the
training data. Prediction performs no count normalization or feature selection.
}
