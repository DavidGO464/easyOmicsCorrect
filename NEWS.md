# easyOmicsCorrect 0.3.3

* Separate workflow planning, fitting, support checks, scoring and selection.
  Document the role of technical controls and the one standard error rule.
* Switch between English and Spanish in the local app. Review method
  explanations, exclusion reasons, warnings and results in either language.
* Recognize lipidomics object provenance and verify assay round trips with
  easyLipidomics 1.9.0 and lipidr 2.28.0 in independent sessions.
* Add a cross-version comparison for native workflows and public signatures.

# easyOmicsCorrect 0.3.2

* Document arguments, return values and examples separately for each exported function.
* Cite methods and identify the upstream repositories for optional wavelet analyses.
* Preserve the caller's random number state with withr and test restoration on errors.
* Display the installed package version in Shiny and check R-devel with --as-cran on Linux.

# easyOmicsCorrect 0.3.1

* Compare drift correction, batch alignment and optional normalization on a shared feature panel.
* Inspect design constraints and reasons for skipping individual analyses.
* Keep training QCs, check QCs and reserved material separate. Preserve missing control values.
* Review normalization decisions when a broad biological shift is plausible.
* Export feature support, audit tables, fitted objects and a replay script.
