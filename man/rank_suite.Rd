\name{rank_suite}
\alias{rank_suite}
\title{Rank fitted methods by a secondary diagnostic}
\description{Compare group coefficients of variation, principal component distances or a
mixed model diagnostic on common features. These descriptive rankings leave
the QC choice unchanged.}
\usage{
rank_suite(result, metric = c("cv", "distance_pca", "r2_diff"),
    ids = names(result$fits))
}
\arguments{
\item{result}{An \code{eoc_suite} returned by \code{\link{run_suite}}.}
\item{metric}{Use cv or distance_pca for smaller-is-better diagnostics, or r2_diff for
larger-is-better. The latter requires lme4.}
\item{ids}{Fitted IDs to compare on shared support.}
}
\value{A data frame with one row per fitted \code{id}, the \code{metric}, its
\code{value} and \code{rank}, and counts of \code{common_features} and
\code{finite_units}.}
\seealso{
\code{\link{run_suite}},
\code{\link{lipid_diagnostics}},
\code{\link{eoc_workflow}}
}
\examples{
s <- example_study(707, features = 12)
d <- assess_design(s$x, s$metadata, "linear", "simulation",
                   annotations = s$annotations)
r <- run_suite(d, methods = "align", bootstrap = 0)
rank_suite(r, "cv")
}
