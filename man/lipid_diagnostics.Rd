\name{lipid_diagnostics}
\alias{lipid_diagnostics}
\title{Describe sensitivity to correction by lipid class}
\description{Summarize missingness, QC variation, structural changes and within-class
correlations across fitted methods. A class annotation is required. These
comparisons do not enter selection.}
\usage{
lipid_diagnostics(result, ids = names(result$fits), min_pairs = 6L,
    block = 200L)
}
\arguments{
\item{result}{Result returned by \code{\link{run_suite}}.}
\item{ids}{Distinct fitted methods. All share the intersection of supported
features for structural, paired RSD and correlation comparisons.}
\item{min_pairs}{Minimum pairwise complete biological observations per correlation.}
\item{block}{Matrix block size for evaluating correlations.}
}
\value{A list of data frames named \code{classes}, \code{structure},
\code{correlations} and \code{standards}. Tables can be empty if the
corresponding features or annotations are absent.}
\seealso{
\code{\link{run_suite}},
\code{\link{from_lipidomics}},
\code{\link{eoc_lipidomics}}
}
\examples{
s <- example_study(707, features = 12)
d <- assess_design(s$x, s$metadata, "linear", "simulation",
                   annotations = s$annotations)
r <- run_suite(d, methods = "align", bootstrap = 0)
head(lipid_diagnostics(r)$classes)
}
