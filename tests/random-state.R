library(easyOmicsCorrect)

# Check both a fresh session and a running analysis without assigning to global state.
state <- function() list(kind = RNGkind(), seed = get0(".Random.seed",
    envir = globalenv(), inherits = FALSE))
before <- state()
a <- example_study(41, features = 10)
stopifnot(identical(state(), before))
set.seed(219)
before <- state()
b <- example_study(41, features = 10)
stopifnot(identical(a, b), identical(state(), before))
d <- assess_design(a$x, a$metadata, "linear", "simulation")
r <- run_suite(d, methods = "align", bootstrap = 10L)
stopifnot(identical(state(), before))
# The internal guard must also clean up if a stochastic engine aborts.
guard <- getFromNamespace("with_seed", "easyOmicsCorrect")
err <- try(guard(32L, { runif(2L); stop("planned failure") }), silent = TRUE)
stopifnot(inherits(err, "try-error"), grepl("planned failure", err),
          identical(state(), before))
