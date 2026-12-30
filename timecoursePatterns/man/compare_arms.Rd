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

\method{predict}{timecourse_patterns}(object, newdata, samples, baseline = "shared", ...,
  max_distance = NULL, min_margin = NULL)
}
\arguments{
\item{object}{A \code{timecourse_patterns} fit.}
\item{arm_a, arm_b}{Two different group names in the fit.}
\item{newdata}{Transformed numeric measurements as for
\code{\link{cluster_trajectories}}. The feature IDs may be new.}
\item{samples, baseline}{Sample data and shared group for the new measurements.
The numeric time grid must match the fitted grid.}
\item{...}{Reserved for future use.}
\item{max_distance}{Optional nonnegative distance limit.}
\item{min_margin}{Optional minimum separation margin between zero and one.
Supply both limits by name. Calibrate them on appropriate reference data.}
}
\value{
\code{compare_arms} returns a data frame for the union of selected features
in the two arms, including status, cluster and label per arm. Cluster equality
and root mean squared difference between standardized profiles are missing
unless both profiles were assigned. This is a descriptive comparison.
Use \code{\link{test_interaction}} for inference on counts.

\code{predict} returns a data frame of assignments to the nearest centroid
with distance (Manhattan for rare, otherwise Euclidean) and separation
margin. Exact ties take the lowest cluster ID. By default every varying
profile is assigned. Profiles exceeding the distance limit or falling
below the margin limit have status \code{rejected}, a missing cluster ID
and a \code{reason}. Their distance, margin and any fuzzy weights are
retained. Fuzzy weights are in the \code{membership} attribute.
Prediction performs no count normalization or feature selection.
}
