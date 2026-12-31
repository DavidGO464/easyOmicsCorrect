\name{easyOmicsCorrect}
\alias{easyOmicsCorrect}
\alias{assess_design}
\alias{plan_pipelines}
\alias{compare_pipelines}
\alias{select_pipeline}
\alias{correct_pipeline}
\alias{export_pipeline}
\alias{example_study}
\title{Explore correction workflows using held-out quality controls}
\description{Assess a peak table, choose eligible candidates, and estimate
technical reproducibility on a common set of measurements. This development
implementation cannot establish preservation of biological effects.}
\usage{
assess_design(x, metadata, scale, history, dilution = FALSE,
  annotations = NULL, objective = "technical reproducibility")
plan_pipelines(design, mode = c("automatic", "custom", "manual"),
  ids = NULL, drift = NULL, align = NULL, pqn = NULL,
  exclude = character(), limit = 20L, seed = 31L,
  span = 0.8, coverage = 0.90, max_gap = 0.40,
  max_missing = 0.20, missing_rule = "overall", min_observed = 5L,
  waveica = NULL, k = 3L, components = 3L, cutoff = 0.10)
compare_pipelines(plan)
select_pipeline(result, id = NULL, reason = NULL)
correct_pipeline(plan, id, refit = FALSE)
export_pipeline(result, path, id = NULL, reason = NULL)
example_study(seed = 1001L, scenario = "combined", features = 300L)
}
\arguments{
\item{x}{Numeric matrix with unique feature row names and sample column names.
Use positive linear abundance or finite log2 values and NA for missing.}
\item{metadata}{Data frame with unique matching id and type (sample, qc or
reserve). Add batch, numeric order within batch, pool for QC material and
optional biological group. Unknown fields may be NA.}
\item{scale}{Either "linear" or "log2".}
\item{history}{Nonempty description of prior processing. This is recorded without parsing.}
\item{dilution}{Confirm a stable majority and plausible dilution for PQN.}
\item{annotations}{Optional data frame indexed by feature ID. A class column enables coverage counts.}
\item{objective}{Recorded scientific objective. The scoring rule is fixed.}
\item{design}{Output of assess_design.}
\item{mode}{Automatic menu, custom filters or manual run of one requested ID plus P0.}
\item{ids}{Optional vector of allowed P0 through P5 IDs.}
\item{drift}{Optional character filter using none, linear or loess.}
\item{align,pqn}{Optional logical stage filters.}
\item{exclude}{IDs to exclude. P0 is retained.}
\item{limit}{Maximum eligible candidates including P0.}
\item{seed}{Nonnegative integer controlling deterministic split offsets or simulation.}
\item{span}{LOESS neighborhood fraction from 0.65 to 1.}
\item{coverage}{Minimum fraction of all features measurable in common.}
\item{max_gap}{Largest allowed training QC gap as a fraction of run duration.}
\item{max_missing,missing_rule,min_observed}{Settings for \code{\link{assess_missingness}}. The screen is reported separately. Native workflows still use observed values.}
\item{waveica}{NULL by default. An optional character vector of exploratory biological-only branches. Choices are complete, knn_cr, knn_tn, missForest, EM, PMM and QRILC. Requires the optional WaveICA2.0, JADE and corpcor packages and a globally unique numeric acquisition order in global_order or order. Excluded from QC selection.}
\item{k}{Number of feature neighbors for knn_cr and knn_tn.}
\item{components,cutoff}{WaveICA component count and threshold for variation explained by order.}
\item{plan}{Output of plan_pipelines.}
\item{result}{Output of compare_pipelines.}
\item{id}{One planned workflow ID. Leave NULL where allowed for automatic choice.}
\item{reason}{Required nonempty explanation for explicit selection or export.}
\item{refit}{Include check QCs for descriptive refitting. Reserved injections stay excluded.}
\item{path}{New or empty destination directory. Exports contain original measurements and metadata.}
\item{scenario}{One of clean, drift, offset, combined, dilution, global or null.}
\item{features}{Integer number of synthetic features, at least 10.}
}
\details{
P0 preserves the input. P1 aligns per-batch QC medians. P2 uses robust
degree-one LOESS within batches. P3 combines P2 then P1. P4 adds probabilistic
quotient normalization (PQN) to P3. P5 uses a linear fit then P1.
Drift and offsets are subtracted on log2 scale. PQN takes the median
of ratios using feature-wise training medians on the linear scale.
Standards are excluded from P4. A leading P4 requires manual review of
possible global biological shifts. Use run_suite for the global_shift option. Unsupported rows revert to the input. An NA PQN factor
marks an unchanged injection and prevents ranking P4 if outside the reserve.
A held-out check set is constructed once within each batch, retaining end anchors.
Order is never inferred. Scoring requires at least three observed training QCs
and one check per feature and batch. LOESS needs eight training anchors,
bracketing and gap checks. Automatic selection requires a shared QC material,
two or more batches and adequate coverage. A single run permits manual P2.
The error is the mean over batches of median feature errors, each a median
absolute check deviation from the global processed training median for that
feature. Choose the simplest pipeline within one batch-based standard error
of the minimum. Inspect the comparison before manual overrides. P0 and
abstention have different meanings. Validation values and biological outcomes
are excluded from technical scoring. Use plot on a comparison to see trade-offs.
}
\value{
assess_design returns a list with matrix, ordered metadata, QC counts and
confounding diagnostics. plan_pipelines returns an eoc_plan with menu, role, missingness and optional wave settings.
compare_pipelines returns an eoc_result with scores, per-batch errors, status,
common feature mask, fits, failures, selected ID and optional wave results. select_pipeline returns
an ID or NA on abstention. correct_pipeline returns a list containing x on
input scale, log on log2 scale, supported, reason and factors.
export_pipeline writes the evaluation fit, plan, CSV tables, plot, checksums
and replay script and invisibly returns the exported ID. example_study returns
x, metadata, annotations, clean_log2 and truth for testing.
}
\examples{
s <- example_study(features = 15)
d <- assess_design(s$x, s$metadata, "linear", "simulated",
                   annotations = s$annotations)
p <- plan_pipelines(d, "custom", drift = c("none","loess"), pqn = FALSE)
print(p)
r <- compare_pipelines(p)
print(r)
select_pipeline(r)
z <- correct_pipeline(p, "P1")
}
