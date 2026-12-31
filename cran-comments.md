## First submission of easyOmicsCorrect 0.3.2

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

## Checks

* Debian GNU/Linux 13, R 4.5.0, R CMD check --as-cran with all suggested
  packages installed, including PDF and HTML manuals and rebuilt vignettes.
  The result was 0 errors, 0 warnings and 0 notes. The local host could not
  fetch the CRAN package index. Remote incoming checks were disabled there.
* GitHub Actions checked release R on Linux, macOS and Windows, oldrel-1
  on Linux and R-devel on Linux without the PDF manual. The core jobs allow
  unavailable suggested packages. All five checks passed.
* Separate integration jobs passed 32 checks, including both upstream
  wavelet packages. The simulated regression suite passed 25 studies and
  checked that a design without measured controls yields no automatic choice.

This is a first submission. A new-submission NOTE is expected.
