\name{available_methods}
\alias{available_methods}
\title{Check correction prerequisites}
\description{Inspect the metadata, training controls, processing history and installed
packages. Feature-level failures can still occur during fitting.}
\usage{
available_methods(design, seed = 31L)
}
\arguments{
\item{design}{A validated design.}
\item{seed}{Integer controlling the training and check QC split.}
}
\value{A data frame with one row per \code{method}, its \code{package}, logical
\code{eligible} flag, exclusion \code{reason} and technical or exploratory
\code{scope}.}
\seealso{
\code{\link{generate_pipelines}},
\code{\link{run_suite}},
\code{\link{eoc_workflow}}
}
\examples{
s <- example_study(707, features = 12)
d <- assess_design(s$x, s$metadata, "linear", "simulation",
                   annotations = s$annotations)
head(available_methods(d))
}
