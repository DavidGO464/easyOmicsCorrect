## First submission of easyOmicsCorrect 0.3.4

The package compares mass spectrometry preprocessing workflows using held-out
quality controls. It can abstain when a technical comparison lacks support.
The package does not require network access at runtime.

## Optional dependencies

WaveICA and WaveICA2.0 are listed in Suggests. Their respective upstream
sources are given in DESCRIPTION because they are distributed on GitHub
outside CRAN and Bioconductor.

* WaveICA is available at <https://github.com/dengkuistat/WaveICA>.
* WaveICA2.0 is available at <https://github.com/dengkuistat/WaveICA_2.0>.

Neither package is bundled or downloaded by easyOmicsCorrect. Both are
optional, user-selected sensitivity analyses. When a package is unavailable
the corresponding method is marked ineligible. The core comparison, examples
and vignettes run without either package. A check environment without these
packages may report a NOTE about unavailable suggested packages.

## Checks for 0.3.4

On Debian 13 with R 4.5.0, R CMD check --no-manual returned Status OK
with forced suggests disabled. The CRAN index was unreachable and lipidr
(Enhances) was unavailable. All seven scripts, examples and rebuilt
vignettes passed. The PDF manual was built separately with R CMD Rd2pdf.

The native results matched 0.3.3 in 14 scenarios and seed combinations
plus a no-QC case. Two import functions gained optional arguments.
WaveICA and WaveICA2.0 passed isolated method checks. The assay round
trip and cross-validation guard passed with easyLipidomics 1.9.2.

The fixed-seed simulation suite passed 25 studies. Both Shiny language
settings passed server tests. This release adds a seventh regression script
covering covariate types, wavelet eligibility and exported row subsets.

## Historical checks for 0.3.3

* Win-builder, Windows R-devel r91164, revision aae9cdf, reported 0 errors,
  0 warnings and 1 incoming feasibility NOTE. All six test scripts,
  examples, rebuilt vignettes and PDF and HTML manuals passed. WaveICA
  and WaveICA2.0 were unavailable on that builder. Separate integration
  jobs exercised both methods and both lipidomics help examples.

* Debian GNU/Linux 13, R 4.5.0, R CMD check --as-cran with all suggested
  packages installed, including PDF and HTML manuals and rebuilt vignettes.
  The result was 0 errors, 0 warnings and 0 notes. The local host could not
  fetch the CRAN package index. Remote incoming checks were disabled there.
* GitHub Actions on Linux, macOS and Windows with release R and on Linux
  with oldrel-1 passed without the PDF manual. Linux R-devel with
  --as-cran --no-manual and online incoming checks reported 0 errors,
  0 warnings and 1 NOTE.
* Separate integration jobs passed 34 checks, including both upstream
  wavelet implementations and assay round trips with easyLipidomics
  and lipidr in isolated R sessions.
* The simulated regression suite passed 25 studies and checked that
  a design without measured controls yields no automatic choice.
* Local comparisons with version 0.3.2 reproduced all 27 test matrices
  and all 27 exported function signatures. The workflow comparisons
  excluded wall-clock timing.

## Incoming feasibility NOTE

This is a new submission. The two optional GitHub dependencies reported
by Linux and Windows R-devel are explained above. Dieterle is an author
surname, "et al." appears in the references and "spectrometry" is a
technical term.
