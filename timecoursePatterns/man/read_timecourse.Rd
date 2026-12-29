\name{read_timecourse}
\alias{read_timecourse}
\title{Read a time course from two tab-separated files}
\description{
Import a feature matrix and sample table while preserving identifiers,
including leading zeros. Use plain or gzip-compressed TSV files without quotes.
}
\usage{
read_timecourse(counts, samples)
}
\arguments{
\item{counts}{File with a header, a first column named \code{feature_id}
and one numeric column per sample.}
\item{samples}{File with a header and at least \code{sample} and
\code{time} columns. Optionally include \code{group} and batch columns.}
}
\value{
A list with a numeric \code{counts} matrix and a \code{samples} data frame.
Pass to \code{\link{test_timecourse}} for raw counts or
\code{\link{cluster_trajectories}} for transformed values. These functions
validate the design and align sample IDs before analysis.
}
