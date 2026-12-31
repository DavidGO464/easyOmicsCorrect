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
* GitHub Actions on Linux, macOS and Windows with release R and on Linux
  with oldrel-1 passed without the PDF manual. Linux R-devel with
  --as-cran --no-manual and online incoming checks reported 0 errors,
  0 warnings and 1 NOTE.
* Win-builder on Windows Server 2022, R-devel r91164, reported 0 errors,
  0 warnings and 1 NOTE. Tests, examples, vignettes and both manuals passed.
  Only help-page line wrapping changed in the package after this check.
  The final archive was checked locally and its source was checked in CI.
* Separate integration jobs passed 32 checks, including both upstream
  wavelet packages. The simulated regression suite passed 25 studies and
  checked that a design without measured controls yields no automatic choice.

## Incoming feasibility NOTE

This is a new submission. The two optional GitHub dependencies reported
by both R-devel checks are explained above. The additional spelling flags
from win-builder refer to the cited author's surname Dieterle, the Latin
citation abbreviation "et al." and the analytical term "mass spectrometry".
