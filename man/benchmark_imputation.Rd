\name{benchmark_imputation}
\alias{benchmark_imputation}
\title{Compare imputation methods on masked biological values}
\description{Apply the same artificial masks to each method using complete, nonconstant
features. Interpret the results as sensitivity to simulated missingness.}
\usage{
benchmark_imputation(design, methods = c("knn_cr", "knn_tn"),
  rates = c(.05, .1, .2, .3), mechanisms = c("MCAR", "MAR",
    "low_tail"),
  repeats = 1L, seed = 71L, k = 3L)
}
\arguments{
\item{design}{A validated design from \code{\link{assess_design}}.}
\item{methods}{Character vector of engines. Choose knn_cr, knn_tn, missForest, EM, PMM or
QRILC.}
\item{rates}{Target fractions artificially removed per eligible feature.
At least one value must be hidden and three must remain.}
\item{mechanisms}{MCAR samples uniformly, MAR samples in proportion to a
logistic function of the first measured predictor, and low_tail hides
the smallest values. These are scenarios, not inferred mechanisms.}
\item{repeats}{Number of masks per scenario.}
\item{seed}{Nonnegative integer. Local random state is restored after each fit.}
\item{k}{Positive number of donor features for neighbor methods.}
}
\value{A data frame with a row per method and mask, including mask seed, number
hidden, actual rate, log2 errors, normalized RMSE, bias, correlation RMSE and
a \code{failure} message if a fit fails.}
\seealso{
\code{\link{impute_biological}},
\code{\link{eoc_missingness}}
}
\examples{
s <- example_study(707, features = 12)
d <- assess_design(s$x, s$metadata, "linear", "simulation",
                   annotations = s$annotations)
benchmark_imputation(d, methods = "knn_cr", rates = .05, mechanisms = "MCAR")
}
