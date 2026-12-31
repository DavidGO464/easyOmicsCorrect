\name{run_suite}
\alias{run_suite}
\title{Fit and evaluate a configurable set of workflows}
\description{Compare technical corrections on held-out controls. Exploratory methods and
biological diagnostics do not determine the automatic choice. Examine the
decision status before preparing a matrix.}
\usage{
run_suite(design, methods = c("raw", "align", "linear", "loess",
    "loess_align"),
    normalizations = "none", imputation = "complete",
    max_missing = 0.2, rule = "overall",
    seed = 31L, span = 0.8, tune = FALSE, coverage = 0.9,
    ntree = 300L, components = 3L,
    lambda = 1, cutoff = 0.1, limit = 50L, bootstrap = 200L,
    selection = c("native", "qc_adaptive"),
    global_shift = c("unknown", "plausible", "unlikely"))
}
\arguments{
\item{design}{A validated design.}
\item{methods}{Method IDs from available_methods, loess_combat or loess_limma.
NULL enumerates all eligible corrections. Raw is always included.}
\item{normalizations}{Additional alternatives from none, pqn, median and tic.}
\item{imputation}{Use \code{"complete"} for complete features or a method from
\code{\link{impute_biological}} for temporary filling where required. Original
missing cells are restored. Controls are never imputed.}
\item{max_missing, rule}{See \code{\link{assess_missingness}}.
Apply \code{\link{filter_features}} explicitly to remove features.}
\item{seed}{Integer seed. External TIGERr workers may vary between runs.}
\item{span}{LOESS neighborhood fraction between 0.65 and 1.}
\item{tune}{If TRUE, choose a span using training controls only.}
\item{coverage}{Required common coverage fraction.}
\item{ntree}{Trees per forest.}
\item{components}{Number of WaveICA components or RUV nuisance factors.}
\item{lambda}{Positive ridge penalty for RUV.}
\item{cutoff}{WaveICA threshold.}
\item{limit}{Maximum number of pipelines including the reference.}
\item{bootstrap}{Resamples of batches for descriptive intervals. Zero disables this.}
\item{selection}{Native rule by default. Experimental qc_adaptive expands the
shortlist to requested PQN, median and TIC variants of native methods.
Requires
the dilution assumption, untreated normalization status, shared held-out QCs
and at least three non-control targets. Preference within one standard error
is no normalization, then PQN, median, TIC. Group results never enter the
score.}
\item{global_shift}{Biological knowledge independent of the fitted results. In both selection
modes a normalized QC choice is only automatically
selected when a global shift is declared unlikely. Otherwise inspect
qc_choice and status and document any manual decision.}
}
\value{An \code{eoc_suite} list with \code{plan}, \code{menu} including failures,
\code{fits}, \code{notes}, \code{scores}, \code{tuning}, the native
\code{common} mask, shared \code{panel}, \code{by_batch} errors and
\code{args}. The QC preference is \code{qc_choice}. The final \code{selected}
ID can be \code{NA} when \code{status} calls for review or abstention.}
\seealso{
\code{\link{available_methods}},
\code{\link{rank_suite}},
\code{\link{prepare_analysis}},
\code{\link{export_suite}},
\code{\link{eoc_workflow}}
}
\examples{
s <- example_study(707, features = 12)
d <- assess_design(s$x, s$metadata, "linear", "simulation",
                   annotations = s$annotations)
r <- run_suite(d, methods = "align", bootstrap = 0)
r$menu
r$status
r$selected
}
