\name{plan_pipelines}
\alias{plan_pipelines}
\title{Plan a comparison using fixed pipeline IDs}
\description{Wavelet analyses require a unique global order and at least 12 biological samples. Prior batch or drift correction and group-batch aliasing prevent fitting.
Assign control roles before fitting. P0 retains the input, P1 aligns batches,
P2 fits robust LOESS, P3 combines P2 and P1, P4 adds PQN to P3 and P5 combines
linear drift correction and alignment.}
\usage{
plan_pipelines(design, mode = c("automatic", "custom", "manual"),
  ids = NULL, drift = NULL, align = NULL, pqn = NULL,
  exclude = character(), limit = 20L, seed = 31L,
  span = 0.8, coverage = 0.90, max_gap = 0.40,
  max_missing = 0.20, missing_rule = "overall", min_observed = 5L,
  waveica = NULL, k = 3L, components = 3L, cutoff = 0.10)
}
\arguments{
\item{design}{Output of assess_design.}
\item{mode}{Automatic menu, custom filters or manual run of one requested ID plus P0.}
\item{ids}{Optional vector of allowed P0 through P5 IDs.}
\item{drift}{Optional character filter using none, linear or loess.}
\item{align, pqn}{Optional logical stage filters.}
\item{exclude}{IDs to exclude. P0 is retained.}
\item{limit}{Maximum eligible candidates including P0.}
\item{seed}{Nonnegative integer controlling deterministic split offsets or simulation.}
\item{span}{LOESS neighborhood fraction from 0.65 to 1.}
\item{coverage}{Minimum fraction of all features measurable in common.}
\item{max_gap}{Largest allowed training QC gap as a fraction of run duration.}
\item{max_missing, missing_rule, min_observed}{Settings for \code{\link{assess_missingness}}. The screen is reported
separately. Native workflows still use observed values.}
\item{waveica}{NULL by default. An optional character vector of exploratory biological-only
branches. Choices are complete, knn_cr, knn_tn, missForest, EM, PMM and QRILC.
Requires the optional WaveICA2.0, JADE and corpcor packages and a globally
unique numeric acquisition order in global_order or order. Excluded from QC
selection.}
\item{k}{Number of feature neighbors for knn_cr and knn_tn.}
\item{components, cutoff}{WaveICA component count and threshold for variation explained by order.}
}
\value{An \code{eoc_plan} list with the design, candidate \code{menu}, injection
\code{role}, training counts, missingness report, settings and optional
exploratory \code{wave} plan.}
\seealso{
\code{\link{compare_pipelines}},
\code{\link{generate_pipelines}},
\code{\link{easyOmicsCorrect}}
}
\examples{
s <- example_study(707, features = 12)
d <- assess_design(s$x, s$metadata, "linear", "simulation",
                   annotations = s$annotations)
p <- plan_pipelines(d, ids = c("P0", "P1"), mode = "custom")
table(p$role)
}
