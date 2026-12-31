\name{from_lipidomics}
\alias{from_lipidomics}
\alias{to_lipidomics}
\alias{lipid_diagnostics}
\title{Exchange assays with easyLipidomics and assess sensitivity by lipid class}
\description{Import a summarized LipidomicsExperiment without parsing identifiers.
Return a new assay to the same experiment. Inspect descriptive changes without
using biological outcomes to rank pipelines.}
\usage{
from_lipidomics(object, measure = "Area", sample_type = NULL,
    qc_values = character(), study_values = NULL, reserve_values = character(),
    exclude_values = character(), batch = NULL, injection_order = NULL,
    global_order = NULL, group = NULL, pool = NULL, common_pool = FALSE,
    subject = NULL, covariates = NULL, negative_controls = character(),
    zeros = "error", dilution = FALSE, single_run = FALSE,
    all_biological = FALSE, prior = character())
to_lipidomics(result, object, assay_name = "Area_corrected", id = NULL,
    transformation = c("original", "log2", "linear"), imputation = "none",
    reason = NULL)
lipid_diagnostics(result, ids = names(result$fits), min_pairs = 6L,
    block = 200L)
}
\arguments{
\item{object}{An unchanged LipidomicsExperiment created with easyLipidomics.
Tested with version 1.9.0. Summarize transitions first.}
\item{measure}{Source assay, with verified logged and normalized flags.}
\item{sample_type, batch, injection_order, global_order, group, pool, subject,
covariates}{Names in colData. See \code{\link{import_omics}} for their roles.}
\item{qc_values, study_values, reserve_values, exclude_values}{Disjoint labels
for reference QC, biological injections, reserved controls and excluded samples.
Supply study_values for nonstandard biological labels.}
\item{common_pool, single_run}{Explicit declarations of a shared QC material
or one run if the respective column is unavailable.}
\item{negative_controls}{Feature IDs for independently known negative controls.}
\item{zeros}{Use "missing" only for linear non-detection zeros.}
\item{dilution}{Whether sample dilution is plausible.}
\item{all_biological}{Explicit declaration that every column is biological when
sample_type is omitted.}
\item{prior}{Additional prior processing stages as for import_omics.}
\item{result}{Result returned by \code{\link{run_suite}}.}
\item{assay_name}{A new name. Existing assays are never replaced.}
\item{id, reason}{A fitted choice and a rationale if overriding or when
automatic selection abstains.}
\item{transformation}{Original scale, log2 or linear. No centering or scaling.}
\item{imputation}{Optional final biological imputation as for
\code{\link{impute_biological}}. Excludes controls and standards.}
\item{ids}{Distinct fitted methods. All share the intersection of supported
features for structural, paired RSD and correlation comparisons.}
\item{min_pairs}{Minimum pairwise complete biological observations per correlation.}
\item{block}{Matrix block size for evaluating correlations.}
}
\details{
Measurement scale, normalization flags, stable IDs, annotations and processing
history are read from the original object. Known imputation with controls present
is rejected. Unknown upstream operations must be declared by the user.
The new assay contains NA for unsupported rows, excluded columns and columns
outside the scope of the fitted method. The original assay is unchanged.
Use the named supported and roles vectors in the easyOmicsCorrect entry of
experiment metadata before downstream analysis. Complete-case selection is
not imposed. Treatment-specific changes and correction factors are recorded.
The source snapshot is private and should not be shared without review.

Diagnostics require a class column in the design annotations. Optional fields
are carbon, double_bonds, status, conflict, overlap and standard. The adapter
prefers shorthand double-bond counts. Partial, overlapping and flagged
annotations are omitted from structural summaries. Class RSD is the median
percent relative standard deviation on the linear scale in held-out check QCs;
at least two observed checks are needed per feature. Columns with the all_qc
prefix pool observed QC labels including training QCs. Interpret these
descriptive summaries only for comparable reference materials. Missingness is reported as
a fraction. Correlations are within class and group on log2 values (pooled if
group labels are incomplete). Reported changes are absolute differences in
Pearson correlation. Structure rows summarize log2 shifts per sample within a
class and a carbon or double-bond bin, then across samples. Changes are relative
to the input, not ground truth or evidence of biological preservation.
}
\value{A design for from_lipidomics, a LipidomicsExperiment for to_lipidomics,
or a list of classes, structure, correlations and standards tables for
lipid_diagnostics. Empty tables indicate no applicable features.}
\examples{
s <- example_study(871, features = 20)
d <- assess_design(s$x, s$metadata, "linear", "simulation",
                   annotations = s$annotations)
r <- run_suite(d, methods = "align")
head(lipid_diagnostics(r)$classes)
}
