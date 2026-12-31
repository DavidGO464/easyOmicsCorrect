\name{assess_missingness}
\alias{assess_missingness}
\alias{filter_features}
\alias{impute_biological}
\alias{benchmark_imputation}
\alias{export_waveica}
\title{Inspect missingness and compare biological imputation options}
\description{Estimate missingness separately in study samples and QC injections.
Apply conservative imputation policies to biological samples and report
retrospective WaveICA results separately from independent QC comparisons.}
\usage{
assess_missingness(design, max_missing = .20,
  rule = c("overall", "each_group", "any_group"), min_observed = 5L)
filter_features(design, max_missing = .20, rule = "overall", min_observed = 5L)
impute_biological(design, method, max_missing = .20, rule = "overall",
  min_observed = 5L, seed = 31L, k = 3L)
benchmark_imputation(design, methods = c("knn_cr", "knn_tn"),
  rates = c(.05, .1, .2, .3), mechanisms = c("MCAR", "MAR", "low_tail"),
  repeats = 1L, seed = 71L, k = 3L)
export_waveica(result, path, method, reason)
}
\arguments{
\item{design}{A validated design from \code{\link{assess_design}}.}
\item{max_missing}{Inclusive fraction of missing biological measurements
allowed per feature, between 0 and 1. The default is a working convention.}
\item{rule}{Feature screen using all samples, each group, or any group.
Group screens require complete biological group metadata.}
\item{min_observed}{Minimum total observed biological measurements to allow
imputation, at least three.}
\item{method,methods}{Imputation engines knn_cr, knn_tn, missForest, EM, PMM or QRILC.
The export also accepts complete, which restricts the fit to fully measured features.}
\item{seed}{Nonnegative integer. Local random state is restored after each fit.}
\item{k}{Positive number of donor features for neighbor methods.}
\item{rates}{Target fractions artificially removed per eligible feature.
At least one value must be hidden and three must remain.}
\item{mechanisms}{MCAR samples uniformly, MAR samples in proportion to a
logistic function of the first measured predictor, and low_tail hides
the smallest values. These are scenarios, not inferred mechanisms.}
\item{repeats}{Number of masks per scenario.}
\item{result}{Comparison including successful exploratory WaveICA fits.}
\item{path}{A new private export directory. The replay plan contains all inputs.}
\item{reason}{Text documenting the choice.}
}
\details{
The screen describes retention for review. Filling requires the overall and
every known group fraction to pass, minimum counts, and at least one detection
per known biological batch. With incomplete group or batch metadata the
corresponding guard cannot be evaluated. Check the strata reports. Never
use outcome-informed screens as independent validation. For prediction,
fit all preprocessing within training folds. Here imputation is retrospective.
QC injections and reserves are never donors or targets.

The two native variants use signed inverse-distance weighting of standardized
feature neighbors by absolute pairwise Pearson correlation on log2 intensities,
requiring three overlapping observations. The knn_tn variant estimates centers
and scales of incomplete features by bounded left-truncated Gaussian likelihood
using each feature's smallest measurement as the truncation point. It can fail
on unstable fits and does not force predictions below a detection limit.
These are independent variants, not exact reproductions of other software.
missForest uses the optional missForest package with ranger, 100 trees,
ten maximum iterations and one thread. QRILC uses imputeLCMD with features
as columns and tune.sigma of one. Confirm plausible left censoring before
choosing QRILC. No automatic mechanism classification or tuning is performed.

The biological-only WaveICA path sorts by global acquisition order, converts
back to linear intensities, fits jointly and restores original NAs.
If any observed cell of a feature would become nonpositive or nonfinite,
that feature reverts to the original input with a flag. The upstream function
can attach its own R dependencies. Its outputs have no held-out QC score.

Artificial masking only uses complete nonconstant features and holds out
entries from all but the first feature in ID order. Results include errors
on the log2 scale, normalized RMSE after scaling each feature by its original
SD, and off-diagonal correlation RMSE. Rates are independent stress conditions
and may exceed the operational screen. Untouched values may differ from
genuine nondetections. This exercise cannot identify the actual missing mechanism.
}
\value{
The audit includes features, samples, by_group and by_batch tables and settings.
filter_features returns a filtered design with its decision table in filter_log.
Use this explicit operation before planning only if deletion of failing rows
is intended. Re-evaluate coverage on the retained matrix and also report
the original denominator. impute_biological returns a new matrix x on input scale, the logical imputed
mask, audit, method and seed. Unsupported rows retain NAs. benchmark_imputation
returns a data frame with one row per method and mask, with failure messages.
export_waveica writes the selected biological matrix, status, temporary mask,
audit and replay files and returns the method invisibly.
}
\examples{
s <- example_study(3021, features=12)
s$x[1, which(s$metadata$type=="sample")[1]] <- NA_real_
d <- assess_design(s$x, s$metadata, "linear", "simulated")
head(assess_missingness(d)$features)
z <- impute_biological(d, "knn_cr")
sum(z$imputed)
benchmark_imputation(d, methods="knn_cr", rates=.05, mechanisms="MCAR")
}
