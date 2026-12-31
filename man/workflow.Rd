\name{eoc_workflow}
\alias{eoc_workflow}
\title{Import intensities, compare corrections and prepare analysis matrices}
\description{Create a design with named sample roles, inspect prerequisites and
compare observed QC error separately from exploratory corrections.}
\details{
The native menu includes raw, align, linear and loess. Combinations include
linear_align,
loess_align and loess_align+pqn. Eligibility and the one standard error rule
are restricted to native alternatives by default. The QC error on the shared
panel of
technical methods is descriptive. RF variants fit training QCs only. TIGERr
receives predictors selected from training controls. Other exploratory
branches
fit the biological matrix only. Unsupported rows are retained unchanged in
the master matrix and excluded from preparation. Check the support flags.

The cv diagnostic aggregates within-group CVs. distance_pca uses the first two
centered principal components. r2_diff compares the ratio of fixed to fixed
plus between-batch variance in random-intercept fits on high-abundance
features.
These descriptive diagnostics are separate from the selector.
Use training-fold preprocessing in predictive applications. No inductive
prediction interface or automatic correction without sufficient QCs is
provided.
}
\seealso{
\code{\link{suggest_mapping}},
\code{\link{import_omics}},
\code{\link{from_pmart}},
\code{\link{assess_dataset}},
\code{\link{available_methods}},
\code{\link{generate_pipelines}},
\code{\link{run_suite}},
\code{\link{rank_suite}},
\code{\link{tune_loess}},
\code{\link{prepare_analysis}},
\code{\link{export_suite}},
\code{\link{launch_app}}
}
\examples{
s <- example_study(5655, features=12)
d <- import_omics(s$x, s$metadata, "id", "linear", sample_type="type",
    qc_values="qc", reserve_values="reserve", batch="batch", pool="pool",
    injection_order="order", group="group")
r <- run_suite(d, methods="align")
print(r)
a <- prepare_analysis(r, target="limma", id="raw")
}
