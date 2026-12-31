\name{select_pipeline}
\alias{select_pipeline}
\title{Read a selection or validate a manual choice}
\description{Return the automatic decision or check an override against the fitted IDs.
Supply the reason again when exporting so it is recorded.}
\usage{
select_pipeline(result, id = NULL, reason = NULL)
}
\arguments{
\item{result}{Output of compare_pipelines.}
\item{id}{One planned workflow ID. Leave NULL where allowed for automatic choice.}
\item{reason}{Required nonempty explanation for explicit selection or export.}
}
\value{A single character ID, or \code{NA} on abstention. The original result is
unchanged.}
\seealso{
\code{\link{compare_pipelines}},
\code{\link{export_pipeline}},
\code{\link{easyOmicsCorrect}}
}
\examples{
s <- example_study(707, features = 12)
d <- assess_design(s$x, s$metadata, "linear", "simulation",
                   annotations = s$annotations)
p <- plan_pipelines(d, ids = c("P0", "P1"), mode = "custom")
r <- compare_pipelines(p)
select_pipeline(r)
select_pipeline(r, "P0", "Reference analysis")
}
