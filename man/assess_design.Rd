\name{assess_design}
\alias{assess_design}
\title{Validate an abundance matrix and its injection metadata}
\description{Check identifiers and scales, match metadata to the matrix and examine whether
batches share a QC material.}
\usage{
assess_design(x, metadata, scale, history, dilution = FALSE,
  annotations = NULL, objective = "technical reproducibility")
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
\item{annotations}{Optional data frame indexed by feature ID. A class column enables coverage
counts.}
\item{objective}{Recorded scientific objective. The scoring rule is fixed.}
}
\value{A list with the input matrix \code{x}, aligned metadata \code{m},
\code{scale}, \code{history}, \code{annotations}, batch indices and QC
\code{counts}. Inspect \code{bridge}, \code{ordered} and \code{confounding}
before planning.}
\seealso{
\code{\link{import_omics}},
\code{\link{plan_pipelines}},
\code{\link{easyOmicsCorrect}}
}
\examples{
s <- example_study(707, features = 12)
d <- assess_design(s$x, s$metadata, "linear", "simulation",
                   annotations = s$annotations)
d$counts
}
