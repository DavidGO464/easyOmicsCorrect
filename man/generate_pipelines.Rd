\name{generate_pipelines}
\alias{generate_pipelines}
\title{Enumerate candidate correction and normalization combinations}
\description{Include raw measurements as a reference. Each normalization is considered
separately after correction. Inspect ineligible combinations before running
the suite.}
\usage{
generate_pipelines(design, methods = NULL, normalizations = "none",
    limit = 50L, seed = 31L)
}
\arguments{
\item{design}{A validated design.}
\item{methods}{Method IDs from available_methods, loess_combat or loess_limma.
NULL enumerates all eligible corrections. Raw is always included.}
\item{normalizations}{Additional alternatives from none, pqn, median and tic.}
\item{limit}{Maximum number of pipelines including the reference.}
\item{seed}{Integer controlling the training and check QC split.}
}
\value{A data frame with \code{method}, \code{normalization}, unique \code{id},
exclusion \code{reason} and logical \code{eligible} flag. No fits are
computed.}
\seealso{
\code{\link{available_methods}},
\code{\link{run_suite}},
\code{\link{eoc_workflow}}
}
\examples{
s <- example_study(707, features = 12)
d <- assess_design(s$x, s$metadata, "linear", "simulation",
                   annotations = s$annotations)
generate_pipelines(d, c("align", "loess"), "pqn")
}
