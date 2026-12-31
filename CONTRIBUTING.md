# Contributing to easyOmicsCorrect

Report an issue with a minimal example based on `example_study()`, the calls you ran, the expected result, the observed result and your R session information. Include the seed, input scale and QC design when relevant.

Please keep study data, identifiers, saved fits and private file paths out of public issues. Use simulated or synthetic data.

For code changes, include a regression test under `tests/` and update the relevant help pages. Build the source package with `R CMD build .` and check the resulting archive with `R CMD check --no-manual`. The cross-platform checks cover the core package and vignettes. List any optional methods tested separately.
