\name{easyOmicsCorrect}
\alias{easyOmicsCorrect}
\alias{easyOmicsCorrect-package}
\docType{package}
\title{Explore correction workflows using held-out quality controls}
\description{Assess a peak table, choose eligible candidates, and estimate
technical reproducibility on a common set of measurements. Technical
reproducibility alone cannot establish preservation of biological effects.}
\details{
Start with \code{\link{import_omics}} for two input tables and
\code{\link{run_suite}} for a configurable comparison. The compact interface
below uses fixed pipeline identifiers.

P0 preserves the input. P1 aligns per-batch QC medians. P2 uses robust
degree-one LOESS within batches. P3 combines P2 then P1. P4 adds probabilistic
quotient normalization (PQN) to P3. P5 uses a linear fit then P1.
Drift and offsets are subtracted on log2 scale. PQN takes the median
of ratios using feature-wise training medians on the linear scale.
Standards are excluded from P4. A leading P4 requires manual review of
possible global biological shifts. Use run_suite for the global_shift option.
Unsupported rows revert to the input. An NA PQN factor
marks an unchanged injection and prevents ranking P4 if outside the reserve.
A held-out check set is constructed once within each batch, retaining end
anchors.
Order is never inferred. Scoring requires at least three observed training QCs
and one check per feature and batch. LOESS needs eight training anchors,
bracketing and gap checks. Automatic selection requires a shared QC material,
two or more batches and adequate coverage. A single run permits manual P2.
The error is the mean over batches of median feature errors, each a median
absolute check deviation from the global processed training median for that
feature. Choose the simplest pipeline within one batch-based standard error
of the minimum. Inspect the comparison before manual overrides. P0 and
abstention have different meanings. Validation values and biological outcomes
are excluded from technical scoring. Use plot on a comparison to see
trade-offs.
}
\seealso{
\code{\link{assess_design}},
\code{\link{plan_pipelines}},
\code{\link{compare_pipelines}},
\code{\link{select_pipeline}},\cr
\code{\link{correct_pipeline}},
\code{\link{export_pipeline}},
\code{\link{example_study}},
\code{\link{eoc_workflow}},
\code{\link{eoc_missingness}},
\code{\link{eoc_lipidomics}}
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
