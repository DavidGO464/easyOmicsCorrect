\name{example_study}
\alias{example_study}
\title{Simulate a three-batch mass spectrometry study}
\description{Generate 120 biological injections and 48 controls, including six reserved
controls. The function restores the random number state on exit.}
\usage{
example_study(seed = 1001L, scenario = "combined", features = 300L)
}
\arguments{
\item{seed}{Integer simulation seed.}
\item{scenario}{One of clean, drift, offset, combined, dilution, global or null.}
\item{features}{Integer number of synthetic features, at least 10.}
}
\value{A list containing a positive feature-by-injection matrix \code{x}, injection
\code{metadata}, feature \code{annotations}, the simulated group B minus A
log2 effects in \code{truth} and the signal before analytical noise and
artifacts in \code{clean_log2}.}
\seealso{
\code{\link{assess_design}},
\code{\link{easyOmicsCorrect}}
}
\examples{
s <- example_study(707, features = 12)
table(s$metadata$type, s$metadata$batch)
}
