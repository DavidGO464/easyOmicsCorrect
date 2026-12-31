\name{eoc_missingness}
\alias{eoc_missingness}
\title{Inspect missingness and compare biological imputation options}
\description{Estimate missingness separately in study samples and QC injections.
Apply conservative imputation policies to biological samples and report
retrospective WaveICA results separately from independent QC comparisons.}
\details{
The screen describes retention for review. Filling requires the overall and
every known group fraction to pass, minimum counts, and at least one detection
per known biological batch. With incomplete group or batch metadata the
corresponding guard cannot be evaluated. Check the strata reports. Never
use outcome-informed screens as independent validation. For prediction,
fit all preprocessing within training folds. Here imputation is retrospective.
QC injections and reserves are never donors or targets.

The two native variants use signed inverse-distance weighting of standardized
feature neighbors by absolute pairwise Pearson correlation on log2
intensities,
requiring three overlapping observations. The knn_tn variant estimates centers
and scales of incomplete features by bounded left-truncated Gaussian
likelihood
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
genuine nondetections. This exercise cannot identify the actual missing
mechanism.
}
\seealso{
\code{\link{assess_missingness}},
\code{\link{filter_features}},
\code{\link{impute_biological}},
\code{\link{benchmark_imputation}},
\code{\link{export_waveica}}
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
