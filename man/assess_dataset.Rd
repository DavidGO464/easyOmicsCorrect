\name{assess_dataset}
\alias{assess_dataset}
\title{Summarize study design and missingness}
\description{Inspect technical constraints and method eligibility before fitting. Screening
here leaves all features in the design.}
\usage{
assess_dataset(design, max_missing = 0.2, rule = "overall",
    min_observed = 5L)
}
\arguments{
\item{design}{A validated design.}
\item{max_missing, rule, min_observed}{See \code{\link{assess_missingness}}.
Apply \code{\link{filter_features}} explicitly to remove features.}
}
\value{A list with \code{covariates} (types and levels),
\code{batch_model} (design status and, when available, rank, columns and
residual degrees of freedom for biological samples), \code{dim}, injection \code{roles}, \code{confounding}, batch QC
counts in \code{batches}, \code{shared_pool} and \code{order} flags, a
\code{missingness} audit and a \code{methods} table.}
\seealso{
\code{\link{available_methods}},
\code{\link{assess_missingness}},
\code{\link{eoc_workflow}}
}
\examples{
s <- example_study(707, features = 12)
d <- assess_design(s$x, s$metadata, "linear", "simulation",
                   annotations = s$annotations)
assess_dataset(d)$roles
}
