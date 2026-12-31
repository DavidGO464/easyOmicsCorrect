\name{filter_features}
\alias{filter_features}
\title{Apply an explicit biological missingness screen}
\description{Retain rows meeting the chosen missingness rule and the minimum observation
count. Report the original feature count as well as coverage after filtering.}
\usage{
filter_features(design, max_missing = .20, rule = "overall",
    min_observed = 5L)
}
\arguments{
\item{design}{A validated design from \code{\link{assess_design}}.}
\item{max_missing}{Inclusive fraction of missing biological measurements
allowed per feature, between 0 and 1. The default is a working convention.}
\item{rule}{Feature screen using all samples, each group, or any group.
Group screens require complete biological group metadata.}
\item{min_observed}{Minimum observed biological measurements per retained feature, at least three.}
}
\value{A filtered design list. Its \code{filter_log} contains the per-feature
decision table for each filtering step. The function stops if no rows pass.}
\seealso{
\code{\link{assess_missingness}},
\code{\link{eoc_missingness}}
}
\examples{
s <- example_study(707, features = 12)
s$x[1, which(s$metadata$type == "sample")[1]] <- NA_real_
d <- assess_design(s$x, s$metadata, "linear", "simulation",
                   annotations = s$annotations)
f <- filter_features(d, max_missing = 0)
dim(f$x)
}
