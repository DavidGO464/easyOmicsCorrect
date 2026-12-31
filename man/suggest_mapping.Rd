\name{suggest_mapping}
\alias{suggest_mapping}
\title{Suggest column names for injection metadata}
\description{Match normalized header names to common roles. Review matches and specify the
actual role labels explicitly when importing.}
\usage{
suggest_mapping(metadata)
}
\arguments{
\item{metadata}{A metadata data frame or a local CSV, TSV or Excel file.}
}
\value{A named character vector of candidate columns. A missing or ambiguous match
gives \code{NA}.}
\seealso{
\code{\link{import_omics}},
\code{\link{eoc_workflow}}
}
\examples{
s <- example_study(707, features = 12)
suggest_mapping(s$metadata)
}
