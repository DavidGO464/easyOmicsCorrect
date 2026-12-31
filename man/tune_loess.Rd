\name{tune_loess}
\alias{tune_loess}
\title{Choose a LOESS span using internal training controls}
\description{Hold out interior training controls in turn. Each batch needs at least nine
ordered training controls. Outer check and reserved controls remain separate.}
\usage{
tune_loess(design, spans = c(0.65, 0.8, 1), seed = 31L)
}
\arguments{
\item{design}{A validated design.}
\item{spans}{Numeric vector of candidate neighborhood fractions between 0.65 and 1.}
\item{seed}{Integer controlling the training and check QC split.}
}
\value{A data frame with candidate \code{span}, median absolute log2 error
\code{mae}, common prediction count \code{n} and logical \code{selected}. The
first minimum wins a tie.}
\seealso{
\code{\link{run_suite}},
\code{\link{plan_pipelines}},
\code{\link{eoc_workflow}}
}
\examples{
s <- example_study(707, features = 12)
d <- assess_design(s$x, s$metadata, "linear", "simulation",
                   annotations = s$annotations)
tune_loess(d)
}
