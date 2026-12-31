\name{from_pmart}
\alias{from_pmart}
\title{Import a study stored in pmartR format}
\description{Use the identifier columns declared in the object and pass its tables to the
standard importer.}
\usage{
from_pmart(object, scale, ...)
}
\arguments{
\item{object}{pmartR-style object with e_data, f_data and cnames attributes.}
\item{scale}{linear, log2 or log10. Log10 is converted to log2 on import.}
\item{...}{Additional arguments to \code{\link{import_omics}}, including metadata column
names and role labels.}
}
\value{A validated design list as returned by \code{\link{import_omics}}, with
measurements in \code{x}, metadata in \code{m} and optional feature
annotations.}
\seealso{
\code{\link{import_omics}},
\code{\link{eoc_workflow}}
}
\examples{
s <- example_study(707, features = 12)
obj <- list(e_data = data.frame(feature = rownames(s$x), s$x),
            f_data = s$metadata)
attr(obj, "cnames") <- list(edata_cname = "feature", fdata_cname = "id")
d <- from_pmart(obj, "linear", sample_type = "type", qc_values = "qc",
                reserve_values = "reserve")
dim(d$x)
}
