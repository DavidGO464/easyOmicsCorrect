\name{impute_biological}
\alias{impute_biological}
\title{Fill eligible missing biological measurements}
\description{Impute on log2 scale with biological donors only. Training, check and reserved
controls are left untouched. Inspect the audit for features that fail the
safeguards.}
\usage{
impute_biological(design, method, max_missing = .20, rule = "overall",
  min_observed = 5L, seed = 31L, k = 3L)
}
\arguments{
\item{design}{A validated design from \code{\link{assess_design}}.}
\item{method}{Choose knn_cr, knn_tn, missForest, EM, PMM or QRILC.}
\item{max_missing}{Inclusive fraction of missing biological measurements
allowed per feature, between 0 and 1. The default is a working convention.}
\item{rule}{Feature screen using all samples, each group, or any group.
Group screens require complete biological group metadata.}
\item{min_observed}{Minimum total observed biological measurements to allow
imputation, at least three.}
\item{seed}{Nonnegative integer. Local random state is restored after each fit.}
\item{k}{Positive number of donor features for neighbor methods.}
}
\value{A list with the new matrix \code{x} on the input scale, a logical
\code{imputed} mask of the same size, the missingness \code{audit},
\code{method} and \code{seed}. Ineligible missing cells remain missing.}
\seealso{
\code{\link{assess_missingness}},
\code{\link{benchmark_imputation}},
\code{\link{eoc_missingness}}
}
\examples{
s <- example_study(707, features = 12)
s$x[1, which(s$metadata$type == "sample")[1]] <- NA_real_
d <- assess_design(s$x, s$metadata, "linear", "simulation",
                   annotations = s$annotations)
z <- impute_biological(d, "knn_cr")
sum(z$imputed)
}
