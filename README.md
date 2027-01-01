# easyOmicsCorrect <img src="man/figures/logo.svg" align="right" height="150" alt="easyOmicsCorrect logo">

**Which correction does your experiment actually support?**

Start with a mass spectrometry abundance matrix and an injection table from a metabolomics or lipidomics study. Compare ways to remove instrument drift, align batches and normalize samples. See what improved on quality controls (QCs) held out from fitting, which features could be corrected and when the evidence favors keeping the original data.

[![R-CMD-check](https://github.com/DavidGO464/easyOmicsCorrect/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/DavidGO464/easyOmicsCorrect/actions/workflows/R-CMD-check.yaml)

**R 4.1+** · **Version 0.3.4** · **GPL-3** · **Local R and Shiny workflows**

[Workflow](#reference-pipeline) · [Quick start](#quick-start) · [Two files](#bring-your-own-data) · [Methods](#methods-and-implementations) · [Missing values](#missing-values) · [Export](#prepare-and-export)

## Reference pipeline

For a study with repeated pooled QCs, start by comparing **uncorrected data, drift correction alone, alignment alone and drift followed by alignment**. Each candidate starts from the same input matrix.

![One 56-injection schedule repeated across three simulated batches. Each batch contains 40 biological samples, 11 training QCs, three check QCs and two reserved controls.](man/figures/pipeline.png)

*The [quick start](#quick-start) simulation repeats this schedule in three batches. QC positions stay fixed. The order of biological groups and the measured intensities vary by batch.*

1. **Import and audit.** Match the abundance matrix (features × samples, including QCs) to metadata by injection ID. Check the scale, missing values and potential confounding.
2. **Assign QC roles.** Use training QCs to fit corrections and check QCs to compare candidates. Set reserved controls aside for independent evaluation.
3. **Correct drift when supported.** Use linear regression or LOESS to model how each feature changes with injection order within a batch.
4. **Align batches when supported.** Use the same QC pool across batches to estimate shifts in feature medians. When combining both corrections, correct drift first.
5. **Test normalization if dilution or loading varies.** Compare with and without PQN, median or TIC normalization. A true biological shift can look similar to dilution.
6. **Compare pipelines.** Include the uncorrected baseline. The selector can choose a correction, retain the baseline or abstain when evidence is insufficient.
7. **Prepare and export.** Preserve the master matrix. Transform and scale a separate copy as needed for downstream analysis.

If a method requires complete input, temporarily impute eligible biological values only. Never impute QCs. A log2 transformation changes scale. It does not correct drift, batch effects or dilution by itself.

## Choose a path from your metadata

| What was recorded | Where to start |
|---|---|
| Shared pooled QCs, multiple batches and order | Compare the reference pipelines above. Check that QCs span each run. |
| Shared pooled QCs and batches, no order | Compare `raw` and `align`. Column position is unreliable as a proxy for acquisition order. |
| Different QC pools across batches | Inspect drift within each run. Pool composition could explain differences between batches. |
| One confirmed run with ordered QCs | Use `single_run = TRUE` when the batch column is absent. Review drift fits manually. A single run cannot estimate between-batch uncertainty. |
| Known batches, no pooled QCs | Check overlap of biological groups. Consider batch in the analysis model or explore ComBat and limma when estimable. |
| Global order, no QC or batch labels | Explore WaveICA 2.0 if its input checks pass. Evaluate it independently. |
| Neither QCs, batch nor order | Keep the original data as reference. Assess missingness and consider a justified dilution normalization. |

**If all cases were measured in one batch and all controls in another**, the group contrast and batch effect cannot be separated from these samples alone. Record the group labels so the design check can flag this problem. Automatic QC selection also needs comparable pools, multiple batches and sufficient common feature coverage.

### Three sequences to try

| Design and goal | Example sequence |
|---|---|
| Shared QCs, drift and offsets, PCA | Audit → split QCs → LOESS within batch → QC alignment → compare against simpler candidates → review reserves → prepare a complete log2 copy → center → PCA |
| Same design with suspected dilution | Audit → split QCs → LOESS → alignment → compare with and without PQN → check for a plausible global change → review reserves → export |
| Known batches without QCs, differential abundance | Audit group overlap → keep the baseline or justify normalization → prepare unscaled log2 values → include batch in the statistical model if estimable |

Use these as starting hypotheses. If a method requires complete input, insert temporary biological imputation **immediately before that method**. Restore missing positions in the master matrix. For PCA, decide separately whether to impute or drop incomplete features in the final copy. For limma, retain usable missing values where the model can estimate the contrast.

## Quick start

Install from GitHub. The core comparison uses R and the small dependency `withr` to preserve the random number state. The installation below includes `withr`.

```r
install.packages("remotes")  # once
remotes::install_github("DavidGO464/easyOmicsCorrect", dependencies = NA)
```

Alternatively, run this from the root of the downloaded source directory.

```r
install.packages(".", repos = NULL, type = "source")
```

Run a complete comparison on a simulated metabolomics study.

```r
library(easyOmicsCorrect)

s <- example_study(seed = 707, scenario = "combined", features = 50)
d <- assess_design(s$x, s$metadata, scale = "linear",
                   history = "Uncorrected simulation")
r <- run_suite(d, methods = c("raw", "align", "linear", "loess", "loess_align"),
               seed = 31)

table(r$plan$role)
r$scores[, c("id", "qc_coverage", "qc_error", "se", "shortlist")]
r$status
r$selected
```

This example contains 120 biological injections, 33 training QCs, nine check QCs and six reserved controls. The selected pipeline is `loess_align`. Change the scenario to `"clean"`, `"offset"` or `"drift"` to see how the decision changes.

## What changed in the simulation?

![Feature L0003 across three batches. The upper panels show uncorrected QC measurements and fitted LOESS curves. The lower panels show measurements after LOESS and alignment on the same log2 scale.](man/figures/drift.png)

The black curve shows the LOESS fit for L0003 using only training QCs. Thin lines connect measured QCs, including the check QCs held out of the fit. The within-batch range fell from **0.83–1.09 to 0.43–0.59** log2 units across the three batches. Some early drift remains visible.

### Compare the five pipelines

![The one-SE rule selects LOESS plus alignment with simulated drift and offsets. Without those effects, alignment has the lowest error but the uncorrected baseline is within one SE and is selected.](man/figures/scores.png)

Both panels use **50 shared features** and the same seed. The horizontal axes have different scales. Bars show ±1 standard error (SE) across three batches. The shaded band extends from the lowest mean error to that minimum plus its SE. Among candidates whose **point estimates** fall in the band, the selector prefers the simplest (blue diamond).

- **Drift and batch offsets** (`"combined"`). LOESS followed by alignment is the only candidate below the 0.0937 cutoff. Mean error falls from 0.217 to 0.091 log2 units.
- **No drift or batch offsets** (`"clean"`). Alignment has the lowest error (0.058), but the baseline (0.059) also falls within the band. The selector keeps the **uncorrected data**.

Check QCs guide selection. Use separately reserved material to estimate how well the chosen method transfers to new measurements.

## A real-data example

![KORA FF4 dispersion before and after alignment. Dispersion decreased for 92 of 103 metabolites in QC1, 88 in QC2 and 94 in QC3.](man/figures/kora.png)

The KORA FF4 example distributed with `TIGERr` includes 103 targeted metabolites on 29 plates. We compared the supplied measurements with QC alignment. On each plate, four common QCs estimated the offset and a fifth guided selection. Three other QC materials were reserved throughout, giving **87 injections held out from selection**.

Each point represents one metabolite. Most fall below the dashed line, indicating lower dispersion after alignment. Dispersion increased for **11 of 103 metabolites in QC1, 15 in QC2 and 9 in QC3**.

For each metabolite, we measured dispersion as the unscaled median absolute deviation (MAD) of log2 concentrations across plates. The median MAD across metabolites fell in all three reserved materials. The average of those three medians fell from **0.1050 to 0.0554**. The starting measurements may have undergone prior processing. This example evaluates technical reproducibility only.

Data from Han et al. (2022), [TIGER](https://doi.org/10.1093/bib/bbab535), `TIGERr` 1.0.0, `FF4_qc`. The [figure script](tools/readme-figures.R) uses the lower-level QC-only interface for this experiment.

## Bring your own data

The [abundance CSV](inst/extdata/abundance.csv) and [metadata CSV](inst/extdata/metadata.csv) reproduce the quick start. Use the paths from the installed package below, or replace them with your files. CSV, tab-delimited text and data frames work directly. Excel files require `readxl`.

```r
library(easyOmicsCorrect)
files <- system.file("extdata", package = "easyOmicsCorrect", mustWork = TRUE)
ab <- file.path(files, "abundance.csv")
md <- file.path(files, "metadata.csv")
suggest_mapping(md)

study <- import_omics(
  ab, md, sample_id = "id", scale = "linear",
  sample_type = "type", study_values = "sample",
  qc_values = "qc", reserve_values = "reserve",
  batch = "batch", injection_order = "order", pool = "pool",
  group = "group", history = "Simulated intensities before correction"
)
audit <- assess_dataset(study)
audit$confounding
available_methods(study, seed = 31)[, c("method", "eligible", "reason")]
```

| Field | What to provide |
|---|---|
| Abundance table | Unique feature IDs in column one and one column per injection. Use `orientation = "samples_in_rows"` for the opposite layout. |
| `id`, `type` | One unique ID per injection, even for technical repeats. Map every observed label. Use `exclude_values` for blanks or exclusions. Omit mappings for absent roles. |
| `batch`, `order` | A run or plate ID and numeric within-batch sequence. Supply `global_order` for a verified sequence spanning batches. |
| `pool` | Identity of the reference material. Use `common_pool = TRUE` without a pool column only when the same pool was used. |
| `group`, `subject`, `covariates` | Biological design and repeated-measure identifiers. Specifying a subject ID alone does not fit a repeated-measures model. |
| Scale and history | Specify `linear`, `log2` or `log10`. Set `zeros = "missing"` only for linear non-detections. Record previous operations in `prior` and describe them in `history`. |

### Protect biological covariates

A center coded `01`, `02`, `03` needs two contrasts with an intercept. A continuous age needs one slope. R numeric columns and factors keep their types. File columns arrive as text and default to categories. **When upgrading, declare continuous file columns explicitly.** A warning flags numeric-looking text when its type is unspecified.

```r
study <- example_study(707, features = 20)
md <- study$metadata
i <- seq_len(nrow(md))
md$center <- rep(c("01", "02", "03"), length.out = nrow(md))
md$age <- 30 + i %% 37
md$grade <- ifelse(i %% 5 == 0, "II", "I")
typed <- import_omics(study$x, md, "id", "linear", sample_type = "type",
  qc_values = "qc", reserve_values = "reserve", batch = "batch", group = "group",
  covariates = c("center", "age", "grade"),
  covariate_types = c(center = "factor", age = "numeric", grade = "ordered"),
  covariate_levels = list(grade = c("I", "II")))
audit <- assess_dataset(typed)
audit$covariates
audit$batch_model
```

Ordered factors use R contrasts. Review the levels and rank before fitting ComBat or limma. In Shiny, select a type for each covariate and enter ordinal levels from lowest to highest, one per line.

## How the package chooses

1. **Check eligibility.** Inspect `available_methods()` before fitting. Review `r$menu` and `r$notes` after fitting for unmet requirements, failures and warnings.
2. **Separate the controls.** A deterministic split uses the seed and the available QCs in each batch. Training QCs estimate corrections. Check QCs guide selection. Mark reserves in the input before you start.
3. **Compare the same features.** The default coverage threshold is 90%. For each candidate, compute absolute log2 deviations of check QCs from the feature's processed training QC median. Take medians across checks, then features within each batch. Average those batch errors with equal weight.
4. **Prefer a simpler fit when scores are close.** The shortlist includes candidates within one standard error of the minimum, estimated across batches. A fixed preference order breaks ties. With few batches this estimate is uncertain.

| Result | Interpretation |
|---|---|
| `r$selected` is a method ID | A supported candidate met the decision rule. Review feature support before use. |
| `r$selected == "raw"` | The baseline qualified under the simplicity rule. |
| `is.na(r$selected)` | The package abstained or requires review. Read `r$status` and `r$qc_choice`. |

The default preference order is `raw`, `align`, `linear`, `loess`, `linear_align`, `loess_align`, then `loess_align+pqn` when requested. Check `r$scores$selector` for participation. The broader `shared_error` diagnostic can cover additional QC methods on a different common panel. Batch bootstrap intervals describe changes against raw on that panel.

### Choose candidates yourself

```r
choices <- c("align", "linear_align", "loess_align", "combat", "limma")
generate_pipelines(study, methods = choices, seed = 31)
custom <- run_suite(study, methods = choices, seed = 31)
custom$menu[, c("id", "state", "reason")]
```

The raw baseline is always included. With a batch term in the downstream model, consider a drift-only fit alongside the aligned one. Use `tune_loess()` or `tune = TRUE` for internal span tuning with sufficient training QCs. Use `rank_suite()` for secondary diagnostics such as within-group CV, PCA distance or the variance-based `r2_diff`. These diagnostics do not change the QC decision. Avoid choosing a pipeline according to how many downstream associations reach significance.

## Methods and implementations

### QC-based corrections

| Pipeline ID | What happens | What it needs |
|---|---|---|
| `raw` | Keeps the input as the baseline | Verified IDs and scale |
| `linear`, `loess` | Fits a line or robust local regression with `stats::loess` to log2 QC values within each batch | Order and an identified pool per batch. At least 3 observed training QCs for linear fits or 8 for LOESS |
| `align` | Shifts each feature's batch median toward the median of training QC batch medians on the log2 scale | Shared pool and at least 3 training QCs per batch |
| `linear_align`, `loess_align` | Corrects within-run drift first, then aligns the corrected batch medians | Both sets of requirements |
| `qcrfsc`, `serrf` | Independent QC-RFSC-style and SERRF-style models using `randomForest`. The first uses order within each batch. The second also uses batch and other features | Shared pool, order, at least 6 training QCs per batch and complete QC predictors |
| `tiger` | Calls `TIGERr::select_variable` and `TIGERr::run_TIGER` | Shared pool, at least 6 training QCs per batch, at least 7 eligible features and `pbapply` |

The listed thresholds are implementation defaults. For native drift fits, observed training QCs must bracket the run and gaps cannot exceed 40% of its span. **The three forest methods are available for technical comparison but do not enter the automatic shortlist.** Set aside independent evaluation material before comparing extra methods. The forest step excludes reserves and leaves those columns unchanged.

### Exploratory corrections on biological samples

| Pipeline ID | Implementation | Key requirement |
|---|---|---|
| `combat`, `limma` | `sva::ComBat` or `limma::removeBatchEffect` | Replicated batches and an estimable design |
| `loess_combat`, `loess_limma` | QC-based LOESS followed by the indicated adjustment | Valid QC drift fit and estimable batch model |
| `waveica`, `waveica2` | `WaveICA::WaveICA` or `WaveICA2.0::WaveICA_2.0` | Unique global order and at least 12 samples. The first also needs replicated batches. The second checks for `JADE` and `corpcor` |
| `eigenms` | `ProteoMM::eig_norm1` and, when needed, `eig_norm2` | Replicated biological groups and sufficient features |
| `ruv_random` | Internal RUV-style factor estimation with ridge regression | Independent negative-control analytes sufficient for the component count |
| `nomis` | Internal NOMIS-style regression on multiple log-scale standards | At least two complete, linearly independent internal standards |

These branches do not provide comparable check-QC scores. Include them explicitly for a sensitivity analysis. Install optional packages only for the methods you need. The wavelet implementations are available from [WaveICA](https://github.com/dengkuistat/WaveICA) and [WaveICA 2.0](https://github.com/dengkuistat/WaveICA_2.0).

## Normalization is a separate choice

| Option | How the sample factor is estimated |
|---|---|
| `pqn` | Probabilistic quotient normalization. Take the median of feature ratios to a feature-wise median reference. |
| `median` | Compare each injection's median intensity with a reference median. |
| `tic` | Compare summed intensities over the same complete measured panel. This total depends on the features supplied. |

These operations use linear intensities and exclude flagged internal standards. Technical pipelines use training QCs as the reference when available. The biological-only route uses biological samples.

```r
dil <- example_study(707, scenario = "dilution", features = 50)
dd <- assess_design(dil$x, dil$metadata, "linear",
                    "Simulated sample dilution", dilution = TRUE)
n <- run_suite(dd, methods = c("raw", "loess_align"),
               normalizations = c("pqn", "median", "tic"),
               selection = "qc_adaptive", global_shift = "unknown")
n$qc_choice
n$selected
n$status
```

The experimental `qc_adaptive` mode lets requested normalization variants participate in selection. If a normalized candidate leads and a global biological shift remains plausible or unknown, the package requests review. Set `global_shift = "unlikely"` only with supporting study evidence.

### Read the decision

In this dilution simulation, the QC error is **0.2677** for raw input, **0.2470** after LOESS and alignment, and **0.1139** after adding PQN. The combination wins on the checks. The output separates two decisions.

- `n$qc_choice` is `"loess_align+pqn"`. This is the technical preference.
- `n$selected` is `NA`. A real shift affecting most metabolites could be attenuated by the same operation. Review sample preparation, standards and the study design before accepting it.

## Missing values

**Never impute a QC or a reserved control.** Missing anchors at the ends of a run can leave a feature unsupported even at high overall detection. If controls were imputed upstream, return to the observed measurements.

| When | How to handle missing values |
|---|---|
| Before fitting | Audit by sample, group and batch with `assess_missingness()`. The default 20% biological threshold is configurable. Only `filter_features()` explicitly applies the screen to the design. |
| During a native QC fit | Use measured anchors. Check the per-feature `supported` and `reason` fields before using a corrected row. |
| Just before a method requiring complete input | Use `imputation = "complete"` to restrict the fit to complete eligible features, or choose temporary biological imputation. The package restores original missing positions afterward and records `temporary_mask`. |
| After selection | If the downstream analysis needs complete input, impute eligible biological measurements in a separate analysis copy or explicitly drop unusable features. |

```r
audit_na <- assess_missingness(study, max_missing = 0.20, rule = "each_group")
head(audit_na$features[, c("feature", "missing", "qc_missing",
                           "screen", "can_impute", "reason")])
stress <- benchmark_imputation(study, methods = c("knn_cr", "knn_tn"),
                               rates = 0.10, repeats = 2, seed = 71)
stress[, c("mechanism", "method", "rmse", "bias", "failure")]
```

Choose `overall`, `each_group` or `any_group` for screening. A feature detected in only one group may be worth studying as presence or absence. A permissive screen alone cannot authorize imputation in a poorly observed group.

The two built-in neighbor methods use correlation weighting, with a truncated-normal adjustment in `knn_tn`. Optional choices include `missForest` (version 1.6.1 or later), `QRILC` via `imputeLCMD`, `EM` via `norm` and `PMM` via `mice`. Use `impute_biological()` for a standalone copy. The benchmark hides known values under random, predictor-dependent and low-intensity masks. It cannot establish why actual values went missing.

## Prepare and export

```r
if (!is.na(r$selected)) {
  pca <- prepare_analysis(r, target = "PCA", incomplete = "drop")
  model <- prepare_analysis(r, target = "limma")
  dim(pca$x)    # 120 samples by 50 features
  dim(model$x)  # 50 features by 120 samples

  out <- tempfile("eoc-")
  export_suite(r, out)
  list.files(out)
  # Copy this temporary directory to private storage before closing R.
}
```

**Keep the master matrix and analysis copies separate.** The master retains unsupported rows unchanged. Prepared matrices exclude unsupported rows. PCA and PLS-DA presets default to centered log2 data. The limma preset provides unscaled log2 data. For inference, prespecify the biological design and account for batch where estimable. Avoid adjusting twice. For prediction, learn preprocessing within each training fold.

| Output | What to inspect |
|---|---|
| `biological.csv`, `features.csv` | Biological matrix on the working scale, feature support and reasons. Imported log10 values use log2 internally. |
| `samples.csv`, `temporary-mask.csv` | Roles, normalization factors and temporary biological fills |
| `menu.csv`, `scores.csv`, `by-batch.csv` | Candidate status, coverage, uncertainty and batch-level scores |
| `inputs.rds`, `fit.rds`, `record.txt`, `checksums.csv`, `replay.R` | Inputs, fitted result, session details, file integrity and replay instructions |

To document a manual choice, supply a fitted `id` and a nonempty `reason` to `export_suite()`. Keep exported files private. Replay with `source(file.path(out, "replay.R"), chdir = TRUE)`. External TIGER workers can introduce variability, so retain the saved fit.

The master file `biological.csv` keeps unsupported rows unchanged. Use `biological_supported.csv` to restrict analysis to rows supported by the selected fit. Review `biological_unsupported.csv` and the reasons in `features.csv` before excluding features. Both subsets preserve biological sample order. Support indicates technical applicability. Even a supported row can contain missing values, and a raw reference remains uncorrected.

Check `correction_summary.csv` for counts and the coverage fraction. Read `README_EXPORT.txt` for scale and interpretation. With covariates, `covariates.csv` and `batch_model.csv` describe the proposed batch model even when a different method was chosen.

## Other ways to work

- **Local app.** Install `shiny`, then call `easyOmicsCorrect::launch_app()` in an interactive session. English is the default. Switch to **Español** at any point without uploading the files again. The design tab explains each method and shows why a method might be unavailable. Downloads keep the same column names and method IDs in both languages. Unrecognized third-party diagnostics retain their original text.
- **Existing R objects.** Import a pmartR object with `from_pmart()`. Use `from_lipidomics()` and `to_lipidomics()` with a verified, summarized `LipidomicsExperiment`. With class annotations, `lipid_diagnostics()` summarizes class shifts, standards, correlations and structural trends where available. Enrichment is independent of preprocessing.
- **Detailed control.** Use `plan_pipelines()`, `compare_pipelines()`, `select_pipeline()` and `export_pipeline()` for the lower-level workflow. Use `correct_pipeline()` for a specified fit and `export_waveica()` for an exploratory wavelet result.

### Working with lipidomics experiments

[Bioconductor lipidr](https://bioconductor.org/packages/lipidr/) introduced the `LipidomicsExperiment` class. [easyLipidomics](https://github.com/DavidGO464/easyLipidomics) is an independently maintained derivative that also defines it. **Load only the package that created your object in a fresh R session.** Neither provider is required for the two-table workflow. The adapter uses the Bioconductor `SummarizedExperiment` and `S4Vectors` interfaces.

Integration checks target easyLipidomics 1.9.2 and lipidr 2.28.0 in separate R sessions. Summarize transitions first. Check the assay's logged and normalized flags and declare any unrecorded processing with `prior`. The adapter reads existing annotations. Name parsing stays with the original provider.

```r
# experiment is a summarized object with the indicated colData fields.
d <- from_lipidomics(experiment, measure = "Area", sample_type = "type",
                     qc_values = "qc", batch = "batch", pool = "pool",
                     injection_order = "order")
comparison <- run_suite(d)
if (!is.na(comparison$selected)) {
    corrected <- to_lipidomics(comparison, experiment,
                               assay_name = "Area_corrected")
}
```

The original assay and annotations are preserved. The new assay marks unsupported features and excluded samples as missing. Inspect its support flags and masks in experiment metadata before analysis. The [integration test](.github/scripts/lipid-bridge.R) constructs an example with each provider and checks missing controls, imputation and re-import.

Read the guides on [two-table input](vignettes/two-tables.Rmd) and [QC and missingness](vignettes/qc-and-missingness.Rmd). To regenerate the figures, run `Rscript tools/readme-figures.R` from the source root after installation. The figure script uses `ggplot2` (3.4.0 or later). The KORA panel also requires `TIGERr`.

**Author and maintainer** · David Guardamino Ojeda · GPL-3 · Cite the software with `citation("easyOmicsCorrect")` and credit the original methods you use.

## Quality assurance

easyOmicsCorrect undergoes automated cross-platform testing, method-specific integration tests and reproducible scientific regression checks. Results are available in [GitHub Actions](https://github.com/DavidGO464/easyOmicsCorrect/actions). The [contributor guide](CONTRIBUTING.md) explains how to run the checks and interpret their results.
