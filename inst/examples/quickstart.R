library(easyOmicsCorrect)
study <- example_study(seed=1031, features=40)
design <- assess_design(study$x, study$metadata, "linear", "simulated",
                        annotations=study$annotations)
plan <- plan_pipelines(design)
print(plan)
result <- compare_pipelines(plan)
print(result)
if(interactive()) plot(result)
choice <- select_pipeline(result)
if (!is.na(choice)) {
    corrected <- result$fits[[choice]]$x
    output <- tempfile("eoc-")
    export_pipeline(result, output)
    message("Private export in ",output)
}
# Preview exactly P0, P1, P2 and P3.
print(plan_pipelines(design, "custom", drift=c("none","loess"), pqn=FALSE))
# Request one specific sensitivity analysis regardless of the automatic choice.
manual <- plan_pipelines(design,"manual",ids="P1")
alignment <- correct_pipeline(manual,"P1")
