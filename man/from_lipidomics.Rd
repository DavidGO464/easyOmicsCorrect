\name{from_lipidomics}
\alias{from_lipidomics}
\title{Read a summarized lipidomics assay}
\description{Import measurements and annotations from a verified LipidomicsExperiment.
Declare prior operations that are absent from its history. This adapter does
not parse lipid names.}
\usage{
from_lipidomics(object, measure = "Area", sample_type = NULL,
    qc_values = character(), study_values = NULL,
    reserve_values = character(),
    exclude_values = character(), batch = NULL,
    injection_order = NULL,
    global_order = NULL, group = NULL, pool = NULL,
    common_pool = FALSE,
    subject = NULL, covariates = NULL,
    negative_controls = character(),
    zeros = "error", dilution = FALSE, single_run = FALSE,
    all_biological = FALSE, prior = character())
}
\arguments{
\item{object}{A summarized LipidomicsExperiment from easyLipidomics
(tested with 1.9.0) or lipidr (tested with 2.28.0). Use the unchanged source
object and load only its original provider in a fresh R session.}
\item{measure}{Source assay, with verified logged and normalized flags.}
\item{sample_type, batch, injection_order, global_order, group, pool, subject, covariates}{Names in colData. See \code{\link{import_omics}} for their roles.}
\item{qc_values, study_values, reserve_values, exclude_values}{Disjoint labels
for reference QC, biological injections, reserved controls and excluded
samples.
Supply study_values for nonstandard biological labels.}
\item{common_pool, single_run}{Explicit declarations of a shared QC material
or one run if the respective column is unavailable.}
\item{negative_controls}{Feature IDs for independently known negative controls.}
\item{zeros}{Use "missing" only for linear non-detection zeros.}
\item{dilution}{Whether sample dilution is plausible.}
\item{all_biological}{Explicit declaration that every column is biological when
sample_type is omitted.}
\item{prior}{Additional prior processing stages as for import_omics.}
}
\value{A validated design list containing measurements \code{x}, metadata \code{m},
annotations and a private \code{lipid_source} snapshot for subsequent
verification.}
\seealso{
\code{\link{to_lipidomics}},
\code{\link{import_omics}},
\code{\link{eoc_lipidomics}}
}
\examples{
\dontrun{
# experiment is a summarized LipidomicsExperiment with these colData fields.
d <- from_lipidomics(experiment, sample_type = "type", qc_values = "qc",
                     batch = "batch", injection_order = "order", pool = "pool")
assess_dataset(d)$roles
}
}
