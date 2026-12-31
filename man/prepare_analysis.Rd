\name{prepare_analysis}
\alias{prepare_analysis}
\title{Prepare a biological matrix for downstream analysis}
\description{Extract supported biological measurements, optionally fill missing cells,
transform intensities and apply the chosen scaling. PCA and PLS-DA require
complete nonconstant features. The limma preset requires unscaled log2
intensities.}
\usage{
prepare_analysis(result, target = c("PCA", "limma", "PLS-DA",
    "custom"),
    transformation = "log2",
    imputation = "none", scaling = NULL, id = NULL,
    incomplete = "error", lambda = 1,
    max_missing = 0.2, seed = 31L, allow_adjusted = FALSE)
}
\arguments{
\item{result}{run_suite output. Preparation also accepts a design or native result.}
\item{target}{PCA and PLS-DA return samples by features. limma and custom return features by
samples.}
\item{transformation}{original, linear, log2, log10 or glog (asinh divided by log of two).}
\item{imputation}{Use none or a method from \code{\link{impute_biological}} for final biological
imputation.}
\item{scaling}{none, center, auto, pareto, range or power (centered square root on linear
data).}
\item{id}{Fitted ID. NULL uses the automatic choice. A design may be used directly.}
\item{incomplete}{error or drop for unusable rows.}
\item{lambda}{Positive scale parameter for glog.}
\item{max_missing}{See \code{\link{assess_missingness}}.
Apply \code{\link{filter_features}} explicitly to remove features.}
\item{seed}{Integer seed for biological imputation.}
\item{allow_adjusted}{Override the limma preset guard for prior model-based adjustment.}
}
\value{A list with analysis matrix \code{x}, sample \code{metadata}, aligned logical
\code{imputed} mask, \code{dropped} feature IDs, \code{center} and
\code{divisor} vectors and preparation settings. PCA and PLS-DA have samples
in rows. The other targets have features in rows.}
\seealso{
\code{\link{run_suite}},
\code{\link{impute_biological}},
\code{\link{eoc_workflow}}
}
\examples{
s <- example_study(707, features = 12)
d <- assess_design(s$x, s$metadata, "linear", "simulation",
                   annotations = s$annotations)
r <- run_suite(d, methods = "align", bootstrap = 0)
a <- prepare_analysis(r, target = "limma", id = "raw")
dim(a$x)
}
