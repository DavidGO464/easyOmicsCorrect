\name{compare_pipelines}
\alias{compare_pipelines}
\title{Score planned workflows on common QC measurements}
\description{Fit candidates and apply the one standard error rule to eligible workflows.
Biological outcomes and reserved controls do not contribute to selection.}
\usage{
compare_pipelines(plan)
}
\arguments{
\item{plan}{Output of plan_pipelines.}
}
\value{An \code{eoc_result} list with \code{plan}, \code{scores}, \code{by_batch}
errors, \code{common} feature mask, \code{fits}, \code{failures} and optional
\code{wave} results. Read \code{status} when \code{selected} is \code{NA}.}
\seealso{
\code{\link{select_pipeline}},
\code{\link{correct_pipeline}},
\code{\link{easyOmicsCorrect}}
}
\examples{
s <- example_study(707, features = 12)
d <- assess_design(s$x, s$metadata, "linear", "simulation",
                   annotations = s$annotations)
p <- plan_pipelines(d, ids = c("P0", "P1"), mode = "custom")
r <- compare_pipelines(p)
r$scores
}
