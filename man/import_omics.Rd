\name{import_omics}
\alias{import_omics}
\title{Match abundance and metadata tables by injection ID}
\description{Map sample roles and technical variables. Explicitly declare prior processing
and any shared reference material. Order is never inferred from column
position.}
\usage{
import_omics(abundance, metadata, sample_id, scale,
    orientation = "features_in_rows",
    sample_type = NULL, qc_values = character(),
    reserve_values = character(),
    exclude_values = character(), study_values = NULL, batch = NULL,
    injection_order = NULL,
    global_order = NULL, group = NULL, pool = NULL,
    common_pool = FALSE, subject = NULL,
    covariates = NULL, feature_metadata = NULL,
    standards = character(),
    negative_controls = character(),
    zeros = "error", dilution = FALSE,
    history = "Unspecified processing",
    prior = character(),
    single_run = FALSE,
    covariate_types = NULL, covariate_levels = NULL)
}
\arguments{
\item{abundance, metadata}{Numeric named feature matrix and metadata data frame,
or tables as data frames or local CSV, TSV or Excel paths. The first column
of a non-matrix abundance table contains row identifiers.}
\item{sample_id, sample_type, batch, injection_order, global_order, group, pool, subject}{Column names.
Each injection must have a distinct identifier. Subject is recorded only.}
\item{scale}{linear, log2 or log10. Log10 is converted to log2 on import.}
\item{orientation}{features_in_rows or samples_in_rows.}
\item{qc_values, reserve_values, exclude_values, study_values}{Disjoint role labels.
Omitting sample_type means all injections are biological.}
\item{common_pool, single_run}{Explicit assumption of a shared QC or one acquisition run.}
\item{covariates}{Additional columns for the ComBat and limma model.}
\item{feature_metadata}{Optional table with feature ID first. Use logical
standard and negative fields to mark reference compounds.}
\item{standards, negative_controls}{Character vectors of feature IDs.}
\item{zeros}{error or missing for zeros on the linear scale.}
\item{dilution}{Confirm the assumption for quotient, median or total normalization.}
\item{history}{Free text describing upstream processing.}
\item{covariate_types}{Named character vector for selected covariates.
Use \code{"factor"} for nominal codes, \code{"numeric"} for a linear term,
or \code{"ordered"} for an ordered factor using R contrasts. Unspecified
R numeric columns and factors retain their types. Text columns, including
file inputs, default to factors. Declare continuous file columns explicitly.
Inspect \code{\link{assess_dataset}} before fitting ComBat or limma.}
\item{covariate_levels}{Named list of character vectors of allowed levels.
Provide low to high levels for ordered data unless already defined by a
factor. Declare the corresponding type explicitly.}
\item{prior}{Character vector of completed steps from drift, batch, normalization and
imputation.}
}
\value{A validated design list with \code{x} (features by injections), aligned
metadata \code{m}, scale information, \code{mapping}, \code{prior},
annotations and design diagnostics. Excluded injections are removed.}
\seealso{
\code{\link{suggest_mapping}},
\code{\link{assess_dataset}},
\code{\link{eoc_workflow}}
}
\examples{
s <- example_study(707, features = 12)
d <- import_omics(s$x, s$metadata, "id", "linear", sample_type = "type",
    qc_values = "qc", reserve_values = "reserve", batch = "batch",
    injection_order = "order", pool = "pool", group = "group")
table(d$m$type)
}
