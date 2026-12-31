# Contributing to easyOmicsCorrect

Report an issue with a minimal example based on `example_study()`, the calls you ran, the expected result, the observed result and your R session information. Include the seed, input scale and QC design when relevant.

Please keep study data, identifiers, saved fits and private file paths out of public issues. Use simulated or synthetic data.

For code changes, include a regression test under `tests/` and update the relevant help pages. Build the source package with `R CMD build .` and check the resulting archive with `R CMD check --no-manual`. The cross-platform checks cover the core package and vignettes. List any optional methods tested separately.

## Automated checks

Open [Actions](https://github.com/DavidGO464/easyOmicsCorrect/actions), choose a workflow and select **Run workflow** on `main`. The badge above covers the core package. Each additional workflow reports a separate result.

| Workflow | When it runs | What to inspect |
|---|---|---|
| [R-CMD-check](https://github.com/DavidGO464/easyOmicsCorrect/actions/workflows/R-CMD-check.yaml) | Push or pull request to main, or manually | R release on Linux, macOS and Windows, plus R-devel with `--as-cran` and the previous R release on Linux. Optional dependencies may be absent. |
| [Integration-tests](https://github.com/DavidGO464/easyOmicsCorrect/actions/workflows/integration.yaml) | Mondays at 07:27 UTC, after changes to R code, metadata, the app or integration checks, or manually | Open the job summaries for individual methods. An unavailable fit fails the test. Tests cover both languages, a minimal S4 fixture and separate installations of easyLipidomics and lipidr. |
| [Scientific-validation](https://github.com/DavidGO464/easyOmicsCorrect/actions/workflows/scientific.yaml) | Changes to R code, package metadata or the validation checks on main, or manually before release | Download the CSV artifact for 25 synthetic studies. Compare reserved QC dispersion and errors in log2 intensities and group effects with the raw baseline. These tests detect regressions on fixed simulations. They do not establish performance on other cohorts. |
| [Win-builder](https://github.com/DavidGO464/easyOmicsCorrect/actions/workflows/win-builder.yaml) | Manual submission on main. Workflow edits only rehearse the build. | Choose a Windows R version. Leave **Send this package** unchecked for a build rehearsal. Check it to submit once. The service emails the maintainer in DESCRIPTION. A successful upload alone does not establish that the remote check passed. |

Run the integration and scientific checks before a release. Review the individual methods, sample sizes and thresholds in the [test scripts](.github/scripts). A lower QC error alone cannot demonstrate preservation of biology.
