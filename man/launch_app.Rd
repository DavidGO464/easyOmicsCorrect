\name{launch_app}
\alias{launch_app}
\title{Launch the local Shiny interface}
\description{Choose covariate types, enter ordered levels one per line and inspect the model rank. Download the full matrix or separate rows by support.
Open the interactive interface to map study tables and explore candidate
workflows. Requires the optional shiny package. English is the default.
Use the language selector for Spanish. Method IDs and downloaded data
schemas remain stable. External diagnostics can retain their original text.}
\usage{
launch_app(...)
}
\arguments{
\item{...}{Arguments passed to \code{shiny::runApp}, such as \code{launch.browser}.}
}
\value{The return value of \code{shiny::runApp} when the app stops, usually
\code{NULL}. The call blocks the session while the app is running.}
\seealso{
\code{\link{import_omics}},
\code{\link{run_suite}},
\code{\link{eoc_workflow}}
}
\examples{
if (interactive() && requireNamespace("shiny", quietly = TRUE)) {
    launch_app()
}
}
