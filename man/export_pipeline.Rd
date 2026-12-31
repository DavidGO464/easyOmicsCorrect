\name{export_pipeline}
\alias{export_pipeline}
\title{Export a fixed pipeline with its evaluation fit}
\description{Write corrected intensities, design, score and support tables, plot, checksums
and replay script. The plan contains private study data.}
\usage{
export_pipeline(result, path, id = NULL, reason = NULL)
}
\arguments{
\item{result}{Output of compare_pipelines.}
\item{path}{New or empty destination directory. Exports contain original measurements and
metadata.}
\item{id}{One planned workflow ID. Leave NULL where allowed for automatic choice.}
\item{reason}{Required nonempty explanation for explicit selection or export.}
}
\value{The exported pipeline ID, invisibly. An explicit choice and reason are
required after abstention.}
\seealso{
\code{\link{select_pipeline}},
\code{\link{export_suite}},
\code{\link{easyOmicsCorrect}}
}
\examples{
s <- example_study(707, features = 12)
d <- assess_design(s$x, s$metadata, "linear", "simulation",
                   annotations = s$annotations)
p <- plan_pipelines(d, ids = c("P0", "P1"), mode = "custom")
r <- compare_pipelines(p)
out <- tempfile()
export_pipeline(r, out, "P0", "Reference analysis")
list.files(out)
unlink(out, recursive = TRUE)
}
