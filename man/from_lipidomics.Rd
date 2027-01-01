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
    all_biological = FALSE, prior = character(),
    covariate_types = NULL, covariate_levels = NULL)
}
\arguments{
\item{object}{A summarized LipidomicsExperiment from easyLipidomics
(integration target 1.9.2) or lipidr (tested with 2.28.0). Use the unchanged source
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
\item{covariate_types}{Named character vector for selected covariates.
Use \code{"factor"} for nominal codes, \code{"numeric"} for a linear term,
or \code{"ordered"} for an ordered factor using R contrasts. Unspecified
R numeric columns and factors retain their types. Text columns, including
file inputs, default to factors. Declare continuous file columns explicitly.
Inspect \code{\link{assess_dataset}} before fitting ComBat or limma.}
\item{covariate_levels}{Named list of character vectors of allowed levels.
Provide low to high levels for ordered data unless already defined by a
factor. Declare the corresponding type explicitly.}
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
# Use one provider per R session.
if (!("easyLipidomics" \%in\% loadedNamespaces()) &&
    requireNamespace("lipidr", quietly = TRUE) &&
    requireNamespace("SummarizedExperiment", quietly = TRUE) &&
    requireNamespace("S4Vectors", quietly = TRUE)) {
  s <- example_study(40921, "dilution", 40)
  m <- s$metadata
  rownames(s$x) <- paste0(rep(c("PC", "PE"), each = 20), " ",
                          rep(30:39, 4), ":", rep(1:2, each = 10, times = 2))
  obj <- lipidr::as_lipidomics_experiment(s$x, logged = FALSE,
                                         normalized = FALSE)
  SummarizedExperiment::colData(obj) <- S4Vectors::DataFrame(m, row.names = m$id)
  d <- from_lipidomics(obj, sample_type = "type", qc_values = "qc",
                       reserve_values = "reserve", pool = "pool",
                       batch = "batch", injection_order = "order",
                       group = "group", dilution = TRUE)
  assess_dataset(d)$roles
}
}
