\name{correct_pipeline}
\alias{correct_pipeline}
\title{Apply one planned correction}
\description{Fit one eligible pipeline. Keep the evaluation fit for performance reporting.
A refit that reuses check controls is descriptive.}
\usage{
correct_pipeline(plan, id, refit = FALSE)
}
\arguments{
\item{plan}{Output of plan_pipelines.}
\item{id}{One planned workflow ID. Leave NULL where allowed for automatic choice.}
\item{refit}{Include check QCs for descriptive refitting. Reserved injections stay
excluded.}
}
\value{A list with the corrected matrix \code{x} on the input scale, \code{log} on
log2 scale, per-feature \code{supported} flags and \code{reason}, and
per-injection \code{factors}. Unsupported rows retain the input.}
\seealso{
\code{\link{plan_pipelines}},
\code{\link{compare_pipelines}},
\code{\link{easyOmicsCorrect}}
}
\examples{
s <- example_study(707, features = 12)
d <- assess_design(s$x, s$metadata, "linear", "simulation",
                   annotations = s$annotations)
p <- plan_pipelines(d, ids = c("P0", "P1"), mode = "custom")
z <- correct_pipeline(p, "P1")
table(z$supported)
}
