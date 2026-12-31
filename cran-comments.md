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

The Linux source check uses R 4.5.0 and R CMD check --as-cran, including the
PDF manual and rebuilt vignettes. Remote CRAN incoming checks are disabled
on the network-restricted local host. Cross-platform CI tests release R on
Linux, macOS and Windows, plus R-devel and oldrel-1 on Linux. CI installs
optional engines separately for integration tests.
