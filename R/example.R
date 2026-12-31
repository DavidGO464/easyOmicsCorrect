example_study <- function(
  seed = 1001L,
  scenario = "combined",
  features = 300L
) {
  stopifnot(
    features >= 10,
    scenario %in%
      c("clean", "drift", "offset", "combined", "dilution", "global", "null")
  )
  withr::with_seed(seed, simulate_study(scenario, features))
}


simulate_study <- function(scenario, features) {
  m <- do.call(
    rbind,
    lapply(1:3, function(b) {
      t <- 1:56
      q <- round(seq(1, 56, length.out = 16))
      g <- rep(NA_character_, 56)
      g[-q] <- sample(rep(c("A", "B"), each = 20))
      data.frame(
        id = paste0("B", b, "_", t),
        batch = paste0("b", b),
        order = t,
        type = ifelse(
          t %in% q[c(5, 12)],
          "reserve",
          ifelse(t %in% q, "qc", "sample")
        ),
        pool = ifelse(t %in% q, "pool", NA_character_),
        group = g
      )
    })
  )
  n <- nrow(m)
  f <- as.integer(features)
  cl <- rep(1:10, length.out = f)
  mu <- stats::rnorm(f, 14, 1.2)
  beta <- rep(0, f)
  if (scenario != "null") {
    beta[seq_len(f %/% 5)] <- rep(c(-.6, .6), length.out = f %/% 5)
  }
  if (scenario == "global") {
    beta <- beta + .55
  }
  z <- matrix(stats::rnorm(10 * n), 10, n)[cl, ] *
    .32 +
    matrix(stats::rnorm(f * n), f, n) * .36
  z[, m$type != "sample"] <- 0
  clean <- z + mu + outer(beta, as.numeric(m$group %in% "B"))
  # Add measurement noise only after saving the signal used as truth.
  y <- clean + matrix(stats::rnorm(f * n, sd = .08), f, n)
  shift <- matrix(stats::rnorm(f * 3, sd = .32), f, 3)
  if (scenario %in% c("offset", "combined", "dilution", "global", "null")) {
    y <- y + shift[, as.integer(factor(m$batch))]
  }
  if (scenario %in% c("drift", "combined", "dilution", "global", "null")) {
    t <- (m$order - 1) / 55
    y <- y +
      outer(stats::rnorm(f, 0, .28), sin(t * pi * 2)) +
      outer(stats::rnorm(f, 0, .32), t - .5)
  }
  if (scenario == "dilution") {
    y <- sweep(y, 2, stats::rnorm(n, 0, .28), "+")
  }
  dimnames(y) <- dimnames(clean) <- list(sprintf("L%04d", seq_len(f)), m$id)
  list(
    x = 2^y,
    metadata = m,
    truth = beta,
    clean_log2 = clean,
    annotations = data.frame(
      class = paste0("class", cl),
      row.names = rownames(y)
    )
  )
}
