# Fixed-seed regression checks. Reserve measurements never influence selection.
library(easyOmicsCorrect)
dir.create("validation", showWarnings = FALSE)
one <- function(scenario, seed) {
    s <- example_study(seed, scenario, features = 40L)
    m <- s$metadata
    study <- function(x) assess_design(x, m, "linear", "Synthetic regression study")
    r <- run_suite(study(s$x), seed = 31L, bootstrap = 0L)
    stopifnot(r$status == "ranked", !is.na(r$selected), all(r$common),
              all(r$menu$state == "fitted"), nrow(r$menu) == 5L)
    k <- m$type == "reserve"
    stopifnot(sum(k) == 6L, identical(k, r$plan$role == "reserve"))
    # Independent endpoints. The generator supplies clean intensities and group effects.
    metrics <- function(id) {
        z <- r$fits[[id]]$log
        beta <- rowMeans(z[, m$group %in% "B"]) - rowMeans(z[, m$group %in% "A"])
        c(reserve = median(apply(z[, k], 1L, mad, constant = 1)),
          effect_rmse = sqrt(mean((beta - s$truth)^2)),
          injection_rmse = sqrt(mean((z[, !k & m$type == "sample"] -
                                         s$clean_log2[, m$type == "sample"])^2)))
    }
    a <- metrics("raw")
    b <- metrics(r$selected)
    if (seed == 8121L) {
        perturbed <- s$x
        perturbed[, k] <- perturbed[, k] * 10
        check <- run_suite(study(perturbed), seed = 31L, bootstrap = 0L)
        stopifnot(identical(check$selected, r$selected),
                  isTRUE(all.equal(check$scores, r$scores)))
    }
    data.frame(scenario, seed, selected = r$selected, endpoint = names(a),
               raw = unname(a), processed = unname(b))
}
scenarios <- c("clean", "drift", "offset", "combined", "null")
seeds <- 8121:8125
out <- do.call(rbind, lapply(scenarios, function(h)
    do.call(rbind, lapply(seeds, function(s) one(h, s)))))
means <- aggregate(cbind(raw, processed) ~ scenario + endpoint, out, mean)
print(table(subset(out, endpoint == "reserve")[, c("scenario","selected")]))
print(means)
write.csv(out, "validation/replicates.csv", row.names = FALSE)
write.csv(means, "validation/means.csv", row.names = FALSE)
capture.output(sessionInfo(), file = "validation/session.txt")
summary_file <- Sys.getenv("GITHUB_STEP_SUMMARY")
if (nzchar(summary_file)) {
    cat("### Synthetic regression checks\n\nFive seeds per scenario. Lower is better.\n\n",
        "| Scenario | Endpoint | Raw | Selected |\n|---|---|---:|---:|\n",
        file = summary_file, append = TRUE, sep = "")
    cat(sprintf("| %s | %s | %.5f | %.5f |\n", means$scenario, means$endpoint,
                means$raw, means$processed), file = summary_file, append = TRUE, sep = "")
}
# Engineering tolerances for these fixtures only. These are not clinical cutoffs.
with(means, {
    stopifnot(nrow(means) == 15L, all(is.finite(raw)), all(is.finite(processed)))
    technical <- scenario != "clean" & endpoint %in% c("reserve", "injection_rmse")
    stopifnot(all(processed[technical] < raw[technical]))
    protected <- endpoint == "effect_rmse" | scenario == "clean"
    stopifnot(all(processed[protected] <= raw[protected] + 0.02))
})
# A design without measured QCs cannot justify automatic technical correction.
s <- example_study(8121, "combined", 40)
b <- s$metadata$type == "sample"
without <- assess_design(s$x[, b], s$metadata[b, ], "linear", "No QC")
stopifnot(is.na(run_suite(without, bootstrap = 0)$selected))
