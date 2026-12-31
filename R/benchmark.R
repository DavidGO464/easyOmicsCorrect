# Artificial masks are generated once per scenario and shared by all methods.

# This is a stress test, independent of QC-based selection and eligibility thresholds.
benchmark_imputation <- function(
  design,
  methods = c("knn_cr", "knn_tn"),
  rates = c(.05, .1, .2, .3),
  mechanisms = c("MCAR", "MAR", "low_tail"),
  repeats = 1L,
  seed = 71L,
  k = 3L
) {
  stopifnot(
    length(methods) > 0,
    all(methods %in% fill_methods),
    length(rates) > 0,
    is.numeric(rates),
    all(rates > 0 & rates < 1),
    length(mechanisms) > 0,
    all(mechanisms %in% c("MCAR", "MAR", "low_tail")),
    scalar_num(repeats, 1, 10000, TRUE),
    scalar_num(seed, 0, 2147483646, TRUE)
  )
  y <- design$x[, design$m$type == "sample", drop = FALSE]
  if (design$scale == "linear") {
    y <- log2(y)
  }
  y <- y[
    order(rownames(y), method = "radix"),
    order(colnames(y), method = "radix"),
    drop = FALSE
  ]
  if (ncol(y) < 6L) {
    stop("Need at least six biological samples")
  }
  ok <- rowSums(is.na(y)) == 0 & apply(y, 1, stats::sd) > 0
  y <- y[ok, , drop = FALSE]
  if (nrow(y) < max(3, k + 1L)) {
    stop("Too few complete nonconstant biological features for masking")
  }
  grid <- expand.grid(
    rate = unique(rates),
    mechanism = unique(mechanisms),
    draw = seq_len(repeats),
    stringsAsFactors = FALSE
  )
  if (
    any(
      floor(grid$rate * ncol(y)) < 1 | floor(grid$rate * ncol(y)) > ncol(y) - 3
    )
  ) {
    stop("Choose rates leaving >=3 observed and >=1 hidden per target")
  }
  out <- lapply(seq_len(nrow(grid)), function(g) {
    mechanism <- grid$mechanism[g]
    r <- grid$rate[g]
    s <- (as.double(seed) + g) %% 2147483646
    mask <- with_seed(s, {
      h <- matrix(FALSE, nrow(y), ncol(y))
      # Keep one measured predictor intact for a common MAR design.
      proxy <- as.numeric(scale(y[1, ]))
      for (i in 2:nrow(y)) {
        n <- floor(r * ncol(y))
        ix <- switch(
          mechanism,
          MCAR = sample.int(ncol(y), n),
          MAR = sample.int(ncol(y), n, prob = stats::plogis(proxy)),
          low_tail = order(y[i, ], stats::runif(ncol(y)))[seq_len(n)]
        )
        h[i, ix] <- TRUE
      }
      h
    })
    z <- y
    z[mask] <- NA_real_
    do.call(
      rbind,
      lapply(unique(methods), function(method) {
        row <- data.frame(
          mechanism = mechanism,
          rate = r,
          draw = grid$draw[g],
          mask_seed = s,
          method = method,
          features = nrow(y) - 1L,
          hidden = sum(mask),
          actual_rate = sum(mask) / ((nrow(y) - 1) * ncol(y)),
          rmse = NA_real_,
          mae = NA_real_,
          nrmse = NA_real_,
          bias = NA_real_,
          cor_rmse = NA_real_,
          failure = ""
        )
        tryCatch(
          {
            predictions <- fill_log(z, method, (s + 900003) %% 2147483646, k)
            error <- predictions - y
            row$rmse <- sqrt(mean(error[mask]^2))
            row$mae <- mean(abs(error[mask]))
            row$bias <- mean(error[mask])
            row$nrmse <- sqrt(mean((error / apply(y, 1, stats::sd))[mask]^2))
            # Off-diagonal errors capture distortion of feature dependence.
            correlation_error <- stats::cor(t(predictions)) - stats::cor(t(y))
            row$cor_rmse <- sqrt(mean(
              correlation_error[upper.tri(correlation_error)]^2
            ))
            row
          },
          error = function(e) {
            row$failure <- conditionMessage(e)
            row
          }
        )
      })
    )
  })
  do.call(rbind, out)
}
