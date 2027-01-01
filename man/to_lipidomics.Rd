\name{to_lipidomics}
\alias{to_lipidomics}
\title{Add a corrected assay to a lipidomics experiment}
\description{Check the original experiment against the imported snapshot and add an assay.
Unsupported rows and columns outside the fitted scope receive missing values.}
\usage{
to_lipidomics(result, object, assay_name = "Area_corrected",
    id = NULL,
    transformation = c("original", "log2", "linear"),
    imputation = "none",
    reason = NULL)
}
\arguments{
\item{result}{Result returned by \code{\link{run_suite}}.}
\item{object}{A summarized LipidomicsExperiment from easyLipidomics
(integration target 1.9.2) or lipidr (tested with 2.28.0). Use the unchanged source
object and load only its original provider in a fresh R session.}
\item{assay_name}{A new name. Existing assays are never replaced.}
\item{id, reason}{A fitted choice and a rationale if overriding or when
automatic selection abstains.}
\item{transformation}{Original scale, log2 or linear. No centering or scaling.}
\item{imputation}{Optional final biological imputation as for
\code{\link{impute_biological}}. Excludes controls and standards.}
}
\value{A validated LipidomicsExperiment with a new assay. The original assay remains
intact. The \code{easyOmicsCorrect} metadata entry records the selected
method, roles, support, masks, factors and settings.}
\seealso{
\code{\link{from_lipidomics}},
\code{\link{run_suite}},
\code{\link{eoc_lipidomics}}
}
\examples{
# Use one provider per R session.
if (!("easyLipidomics" \%in\% loadedNamespaces()) &&
    requireNamespace("lipidr", quietly = TRUE) &&
    requireNamespace("SummarizedExperiment", quietly = TRUE) &&
    requireNamespace("S4Vectors", quietly = TRUE)) {
  s <- example_study(40921, "dilution", 40)
  m <- s$metadata
  rownames(s$x) <- paste0(rep(c("PC", "PE"), each = 20), " ",
                          rep(30:39, 4), ":", rep(1:2, each = 10, times = 2))
  obj <- lipidr::as_lipidomics_experiment(s$x, logged = FALSE,
                                         normalized = FALSE)
  SummarizedExperiment::colData(obj) <- S4Vectors::DataFrame(m, row.names = m$id)
  d <- from_lipidomics(obj, sample_type = "type", qc_values = "qc",
                       reserve_values = "reserve", pool = "pool",
                       batch = "batch", injection_order = "order",
                       group = "group", dilution = TRUE)
  fit <- run_suite(d, methods = "align", bootstrap = 0L)
  out <- to_lipidomics(fit, obj, id = "align",
                       reason = "Illustrate a prespecified batch alignment")
  stopifnot(identical(SummarizedExperiment::assay(obj, "Area"),
                      SummarizedExperiment::assay(out, "Area")),
            identical(SummarizedExperiment::colData(obj),
                      SummarizedExperiment::colData(out)),
            identical(SummarizedExperiment::assay(out, "Area_corrected"),
                      fit$fits$align$x))
}
}
