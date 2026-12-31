\name{eoc_lipidomics}
\alias{eoc_lipidomics}
\title{Exchange assays with easyLipidomics or lipidr and assess sensitivity by lipid class}
\description{Import a summarized LipidomicsExperiment without parsing identifiers.
Return a new assay to the same experiment. Inspect descriptive changes without
using biological outcomes to rank pipelines.}
\details{
The original \href{https://bioconductor.org/packages/lipidr/}{lipidr}
package and its independently maintained derivative
\href{https://github.com/DavidGO464/easyLipidomics}{easyLipidomics} each
define LipidomicsExperiment. Load the provider that created the object
in a fresh session. Both adapters use SummarizedExperiment and S4Vectors.
They do not require either provider for ordinary matrix input.

Measurement scale, normalization flags, stable IDs, annotations and processing
history are read from the original object. Known imputation with controls
present is rejected. Unknown upstream operations must be declared by the user.
The new assay contains NA for unsupported rows, excluded columns and columns
outside the scope of the fitted method. The original assay is unchanged.
Use the named supported and roles vectors in the easyOmicsCorrect entry of
experiment metadata before downstream analysis. Complete-case selection is
not imposed. Treatment-specific changes and correction factors are recorded.
The source snapshot is private and should not be shared without review.

Diagnostics require a class column in the design annotations. Optional fields
are carbon, double_bonds, status, conflict, overlap and standard. The adapter
prefers shorthand double-bond counts. Partial, overlapping and flagged
annotations are omitted from structural summaries. Class RSD is the median
percent relative standard deviation on the linear scale in held-out check QCs;
at least two observed checks are needed per feature. Columns with the all_qc
prefix pool observed QC labels including training QCs. Interpret these
descriptive summaries only for comparable reference materials. Missingness is
reported as
a fraction. Correlations are within class and group on log2 values (pooled if
group labels are incomplete). Reported changes are absolute differences in
Pearson correlation. Structure rows summarize log2 shifts per sample within a
class and a carbon or double-bond bin, then across samples. Changes are
relative
to the input, not ground truth or evidence of biological preservation.
}
\seealso{
\code{\link{from_lipidomics}},
\code{\link{to_lipidomics}},
\code{\link{lipid_diagnostics}}
}
\examples{
s <- example_study(871, features = 20)
d <- assess_design(s$x, s$metadata, "linear", "simulation",
                   annotations = s$annotations)
r <- run_suite(d, methods = "align")
head(lipid_diagnostics(r)$classes)
}
