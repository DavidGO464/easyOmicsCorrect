\name{export_suite}
\alias{export_suite}
\title{Save a suite decision and its replay inputs}
\description{Save the fitted object, biological matrix, support flags, temporary imputation
mask, audit tables and replay files in a new directory. Inputs contain private
study data.}
\usage{
export_suite(result, path, id = NULL, reason = NULL)
}
\arguments{
\item{result}{An \code{eoc_suite} returned by \code{\link{run_suite}}.}
\item{path}{New private directory.}
\item{id}{Fitted method ID. NULL uses the automatic choice.}
\item{reason}{Nonempty explanation required when id is supplied.}
}
\details{\file{biological.csv} contains all biological rows on the working
scale. \file{biological_supported.csv} and \file{biological_unsupported.csv}
partition it by the fitted support flag in \file{features.csv}. Unsupported
rows retain original measurements. A reference fit performs no correction.
Support does not guarantee improvement. See \file{correction_summary.csv}
for counts and coverage as a fraction, and \file{README_EXPORT.txt} for
interpretation. For mapped covariates, \file{covariates.csv} and
\file{batch_model.csv} describe the proposed model.}
\value{The chosen character ID, invisibly. Supply an explicit ID and reason when the
suite abstains.}
\seealso{
\code{\link{run_suite}},
\code{\link{export_pipeline}},
\code{\link{eoc_workflow}}
}
\examples{
s <- example_study(707, features = 12)
d <- assess_design(s$x, s$metadata, "linear", "simulation",
                   annotations = s$annotations)
r <- run_suite(d, methods = "align", bootstrap = 0)
out <- tempfile()
export_suite(r, out, "raw", "Reference analysis")
list.files(out)
unlink(out, recursive = TRUE)
}
