generate_paired_bart_data <- function(n, sigma_grid, seed) {
  set.seed(seed)
  x <- matrix(runif(n * 5L, -1, 1), nrow = n)
  colnames(x) <- paste0("x", seq_len(ncol(x)))

  f <- 1.25 * sin(pi * x[, 1L] * x[, 2L]) +
    0.75 * x[, 3L]^2 -
    0.70 * x[, 4L] +
    0.45 * x[, 4L] * x[, 5L]

  # One probit response is shared by all Gaussian sigma settings at this n.
  set.seed(seed + 1L)
  y_probit <- rbinom(n, 1L, pnorm(f))

  y_gaussian <- setNames(vector("list", length(sigma_grid)),
                         format(sigma_grid, trim = TRUE))
  for (j in seq_along(sigma_grid)) {
    set.seed(seed + 100L + j)
    y_gaussian[[j]] <- f + rnorm(n, sd = sigma_grid[j])
  }

  list(
    x = x,
    f = f,
    probability = pnorm(f),
    y_probit = y_probit,
    y_gaussian = y_gaussian,
    seed = seed
  )
}

make_common_projections <- function(f, number_random, seed) {
  set.seed(seed)
  n <- length(f)
  signal <- f - mean(f)
  candidates <- cbind(
    signal,
    rep(1, n),
    matrix(rnorm(n * number_random), nrow = n)
  )
  q <- qr.Q(qr(candidates))
  colnames(q) <- c(
    "f_signal",
    "f_mean",
    paste0("f_random_", seq_len(number_random))
  )
  q
}
