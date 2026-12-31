\name{assess_missingness}
\alias{assess_missingness}
\title{Audit missing intensities by feature and injection}
\description{Report biological and quality control missingness separately. Distinguish the
requested retention screen from the stricter imputation criteria. Reserved
injections are excluded.}
\usage{
assess_missingness(design, max_missing = .20,
  rule = c("overall", "each_group", "any_group"), min_observed = 5L)
}
\arguments{
\item{design}{A validated design from \code{\link{assess_design}}.}
\item{max_missing}{Inclusive fraction of missing biological measurements
allowed per feature, between 0 and 1. The default is a working convention.}
\item{rule}{Feature screen using all samples, each group, or any group.
Group screens require complete biological group metadata.}
\item{min_observed}{Minimum total observed biological measurements to allow
imputation, at least three.}
}
\value{A list containing \code{features} with \code{screen}, \code{can_impute} and
\code{reason}, a \code{samples} table, \code{by_group} and \code{by_batch}
summaries and the settings. Stratum summaries can be \code{NULL} when labels
are incomplete.}
\seealso{
\code{\link{filter_features}},
\code{\link{impute_biological}},
\code{\link{eoc_missingness}}
}
\examples{
s <- example_study(707, features = 12)
s$x[1, which(s$metadata$type == "sample")[1]] <- NA_real_
d <- assess_design(s$x, s$metadata, "linear", "simulation",
                   annotations = s$annotations)
head(assess_missingness(d)$features)
}
