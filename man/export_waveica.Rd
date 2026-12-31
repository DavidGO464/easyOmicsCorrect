\name{export_waveica}
\alias{export_waveica}
\title{Export a biological WaveICA 2.0 analysis}
\description{Save a successful exploratory branch from a fixed pipeline comparison. The
export retains its temporary imputation mask and is separate from QC-based
selection.}
\usage{
export_waveica(result, path, method, reason)
}
\arguments{
\item{result}{Comparison including successful exploratory WaveICA fits.}
\item{path}{A new private export directory. The replay plan contains all inputs.}
\item{method}{Name of a successfully fitted branch, including complete for complete
features.}
\item{reason}{Text documenting the choice.}
}
\value{The chosen method string, invisibly. The directory contains the biological
matrix, feature status, temporary mask, audit and replay files.}
\seealso{
\code{\link{plan_pipelines}},
\code{\link{compare_pipelines}},
\code{\link{eoc_missingness}}
}
\examples{
s <- example_study(707, features = 12)
s$metadata$global_order <- seq_len(nrow(s$metadata))
d <- assess_design(s$x, s$metadata, "linear", "simulation")
p <- plan_pipelines(d, waveica = "complete")
if (interactive() && isTRUE(p$wave$menu$eligible)) {
    r <- compare_pipelines(p)
    if ("complete" \%in\% names(r$wave$fits)) {
        out <- tempfile()
        export_waveica(r, out, "complete",
                       "Complete feature sensitivity analysis")
        unlink(out, recursive = TRUE)
    }
}
}
