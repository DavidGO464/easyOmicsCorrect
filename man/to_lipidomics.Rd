\name{to_lipidomics}
\alias{to_lipidomics}
\title{Add a corrected assay to a lipidomics experiment}
\description{Check the original experiment against the imported snapshot and add an assay.
Unsupported rows and columns outside the fitted scope receive missing values.}
\usage{
to_lipidomics(result, object, assay_name = "Area_corrected",
    id = NULL,
    transformation = c("original", "log2", "linear"),
    imputation = "none",
    reason = NULL)
}
\arguments{
\item{result}{Result returned by \code{\link{run_suite}}.}
\item{object}{An unchanged LipidomicsExperiment created with easyLipidomics.
Tested with version 1.9.0. Summarize transitions first.}
\item{assay_name}{A new name. Existing assays are never replaced.}
\item{id, reason}{A fitted choice and a rationale if overriding or when
automatic selection abstains.}
\item{transformation}{Original scale, log2 or linear. No centering or scaling.}
\item{imputation}{Optional final biological imputation as for
\code{\link{impute_biological}}. Excludes controls and standards.}
}
\value{A validated LipidomicsExperiment with a new assay. The original assay remains
intact. The \code{easyOmicsCorrect} metadata entry records the selected
method, roles, support, masks, factors and settings.}
\seealso{
\code{\link{from_lipidomics}},
\code{\link{run_suite}},
\code{\link{eoc_lipidomics}}
}
\examples{
\dontrun{
# experiment is a summarized LipidomicsExperiment with these colData fields.
d <- from_lipidomics(experiment, sample_type = "type", qc_values = "qc",
                     batch = "batch", injection_order = "order", pool = "pool")
r <- run_suite(d, methods = "align")
if (!is.na(r$selected)) corrected <- to_lipidomics(r, experiment)
}
}
