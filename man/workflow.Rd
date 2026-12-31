\name{run_suite}
\alias{suggest_mapping}
\alias{import_omics}
\alias{from_pmart}
\alias{assess_dataset}
\alias{available_methods}
\alias{generate_pipelines}
\alias{run_suite}
\alias{rank_suite}
\alias{tune_loess}
\alias{prepare_analysis}
\alias{export_suite}
\alias{launch_app}
\title{Import intensities, compare corrections and prepare analysis matrices}
\description{Create a design with named sample roles, inspect prerequisites and
compare observed QC error separately from exploratory corrections.}
\usage{
suggest_mapping(metadata)
import_omics(abundance, metadata, sample_id, scale, orientation = "features_in_rows",
    sample_type = NULL, qc_values = character(), reserve_values = character(),
    exclude_values = character(), study_values = NULL, batch = NULL,
    injection_order = NULL,
    global_order = NULL, group = NULL, pool = NULL, common_pool = FALSE, subject = NULL,
    covariates = NULL, feature_metadata = NULL, standards = character(),
    negative_controls = character(),
    zeros = "error", dilution = FALSE, history = "Unspecified processing",
    prior = character(),
    single_run = FALSE)
from_pmart(object, scale, ...)
assess_dataset(design, max_missing = 0.2, rule = "overall", min_observed = 5L)
available_methods(design, seed = 31L)
generate_pipelines(design, methods = NULL, normalizations = "none",
    limit = 50L, seed = 31L)
run_suite(design, methods = c("raw", "align", "linear", "loess", "loess_align"),
    normalizations = "none", imputation = "complete", max_missing = 0.2, rule = "overall",
    seed = 31L, span = 0.8, tune = FALSE, coverage = 0.9, ntree = 300L, components = 3L,
    lambda = 1, cutoff = 0.1, limit = 50L, bootstrap = 200L,
    selection = c("native", "qc_adaptive"),
    global_shift = c("unknown", "plausible", "unlikely"))
rank_suite(result, metric = c("cv", "distance_pca", "r2_diff"), ids = names(result$fits))
tune_loess(design, spans = c(0.65, 0.8, 1), seed = 31L)
prepare_analysis(result, target = c("PCA", "limma", "PLS-DA", "custom"),
    transformation = "log2",
    imputation = "none", scaling = NULL, id = NULL, incomplete = "error", lambda = 1,
    max_missing = 0.2, seed = 31L, allow_adjusted = FALSE)
export_suite(result, path, id = NULL, reason = NULL)
launch_app(...)
}
\arguments{
\item{abundance,metadata}{Numeric named feature matrix and metadata data frame,
or tables as data frames or local CSV, TSV or Excel paths. The first column
of a non-matrix abundance table contains row identifiers.}
\item{sample_id,sample_type,batch,injection_order,global_order,group,pool,subject}{Column names.
Each injection must have a distinct identifier. Subject is recorded only.}
\item{scale}{linear, log2 or log10. Log10 is converted to log2 on import.}
\item{orientation}{features_in_rows or samples_in_rows.}
\item{qc_values,reserve_values,exclude_values,study_values}{Disjoint role labels.
Omitting sample_type means all injections are biological.}
\item{common_pool,single_run}{Explicit assumption of a shared QC or one acquisition run.}
\item{covariates}{Additional columns for the ComBat and limma model.}
\item{feature_metadata}{Optional table with feature ID first. Use logical
standard and negative fields to mark reference compounds.}
\item{standards,negative_controls}{Character vectors of feature IDs.}
\item{zeros}{error or missing for zeros on the linear scale.}
\item{dilution}{Confirm the assumption for quotient, median or total normalization.}
\item{history,prior}{Free text and explicit prior operations, a subset of
drift, batch, normalization and imputation.}
\item{object}{pmartR-style object with e_data, f_data and cnames attributes.}
\item{...}{Arguments for import_omics or shiny::runApp.}
\item{design}{A validated design.}
\item{max_missing,rule,min_observed}{See \code{\link{assess_missingness}}.
Apply \code{\link{filter_features}} explicitly to remove features.}
\item{methods}{Method IDs from available_methods, loess_combat or loess_limma.
NULL enumerates all eligible corrections. Raw is always included.}
\item{normalizations}{Additional alternatives from none, pqn, median and tic.}
\item{limit}{Maximum number of pipelines including the reference.}
\item{imputation}{For run_suite use complete or an imputer listed in
\code{\link{impute_biological}}. For prepare_analysis use none or an imputer.
Imputing final data is a separate choice.}
\item{seed}{Integer seed. External TIGERr workers may vary between runs.}
\item{span,spans,tune}{LOESS span, search grid and flag for inner validation on training QCs.}
\item{coverage}{Required common coverage fraction.}
\item{ntree}{Trees per forest.}
\item{components}{Number of WaveICA components or RUV nuisance factors.}
\item{lambda}{Positive RUV ridge penalty or generalized log scale parameter.}
\item{cutoff}{WaveICA threshold.}
\item{global_shift}{Biological knowledge independent of the fitted results. In both selection modes a normalized QC choice is only automatically
selected when a global shift is declared unlikely. Otherwise inspect
qc_choice and status and document any manual decision.}
\item{selection}{Native rule by default. Experimental qc_adaptive expands the
shortlist to requested PQN, median and TIC variants of native methods. Requires
the dilution assumption, untreated normalization status, shared held-out QCs
and at least three non-control targets. Preference within one standard error
is no normalization, then PQN, median, TIC. Group results never enter the score.}
\item{bootstrap}{Resamples of batches for descriptive intervals. Zero disables this.}
\item{result}{run_suite output. Preparation also accepts a design or native result.}
\item{metric,ids}{Secondary diagnostic and subset of fitted IDs.}
\item{target}{PCA and PLS-DA return samples by features. limma and custom return features by samples.}
\item{transformation}{original, linear, log2, log10 or glog (asinh divided by log of two).}
\item{scaling}{none, center, auto, pareto, range or power (centered square root on linear data).}
\item{id,reason}{A fitted method and a reason for a manual export.}
\item{incomplete}{error or drop for unusable rows.}
\item{allow_adjusted}{Override the limma preset guard for prior model-based adjustment.}
\item{path}{New private directory.}
}
\details{
The native menu includes raw, align, linear and loess. Combinations include linear_align,
loess_align and loess_align+pqn. Eligibility and the one standard error rule
are restricted to native alternatives by default. The QC error on the shared panel of
technical methods is descriptive. RF variants fit training QCs only. TIGERr
receives predictors selected from training controls. Other exploratory branches
fit the biological matrix only. Unsupported rows are retained unchanged in
the master matrix and excluded from preparation. Check the support flags.

The cv diagnostic aggregates within-group CVs. distance_pca uses the first two
centered principal components. r2_diff compares the ratio of fixed to fixed
plus between-batch variance in random-intercept fits on high-abundance features.
These descriptive diagnostics are separate from the selector.
Use training-fold preprocessing in predictive applications. No inductive
prediction interface or automatic correction without sufficient QCs is provided.
}
\value{Import functions return a design. Mapping, assessment, eligibility,
tuning and ranking return diagnostic vectors, tables or lists. run_suite returns
an eoc_suite object with fits, scores, menu, support masks, status and selected
ID. Preparation returns the matrix, metadata, imputation mask and scaling
parameters. Export invisibly returns an ID. launch_app runs a local app.}
\examples{
s <- example_study(5655, features=12)
d <- import_omics(s$x, s$metadata, "id", "linear", sample_type="type",
    qc_values="qc", reserve_values="reserve", batch="batch", pool="pool",
    injection_order="order", group="group")
r <- run_suite(d, methods="align")
print(r)
a <- prepare_analysis(r, target="limma", id="raw")
}
