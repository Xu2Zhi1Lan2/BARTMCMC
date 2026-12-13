spectrum0_ar <- function(x) {
  if (length(x) < 10L || !is.finite(var(x)) || var(x) == 0) return(0)
  fit <- tryCatch(stats::ar(x, aic = TRUE, method = "yule-walker"),
                  error = function(e) NULL)
  if (is.null(fit) || fit$order == 0L) return(var(x))
  fit$var.pred / (1 - sum(fit$ar))^2
}

geweke_z <- function(x, first = 0.10, last = 0.50) {
  n <- length(x)
  nf <- max(2L, floor(first * n))
  nl <- max(2L, floor(last * n))
  a <- x[seq_len(nf)]
  b <- x[(n - nl + 1L):n]
  denominator <- sqrt(spectrum0_ar(a) / nf + spectrum0_ar(b) / nl)
  if (!is.finite(denominator) || denominator == 0) return(NA_real_)
  (mean(a) - mean(b)) / denominator
}

# For 2,000 retained draws, keep positive adjacent pairs through lag 32.
short_lag_iat <- function(x) {
  n <- length(x)
  max_lag <- min(n - 1L, max(10L, floor(10 * log10(n))))
  rho <- as.numeric(stats::acf(
    x, lag.max = max_lag, plot = FALSE, demean = TRUE
  )$acf)[-1L]
  if (length(rho) < 2L) return(1)
  paired <- rho[seq.int(1L, length(rho) - 1L, by = 2L)] +
    rho[seq.int(2L, length(rho), by = 2L)]
  positive <- paired[paired > 0]
  1 + 2 * sum(positive)
}

gelman_rhat <- function(draws) {
  draws <- as.matrix(draws)
  n <- nrow(draws)
  within <- mean(apply(draws, 2L, var))
  between <- n * var(colMeans(draws))
  if (!is.finite(within) || within == 0) return(NA_real_)
  sqrt(((n - 1) / n * within + between / n) / within)
}

first_sustained_rhat_crossing <- function(draws, threshold, grid_size = 40L) {
  draws <- as.matrix(draws)
  n <- nrow(draws)
  evaluation_grid <- unique(as.integer(round(seq(
    max(20L, floor(n / grid_size)), n, length.out = grid_size
  ))))
  values <- vapply(evaluation_grid, function(k) {
    gelman_rhat(draws[seq_len(k), , drop = FALSE])
  }, numeric(1))
  good <- is.finite(values) & values <= threshold
  sustained <- vapply(seq_along(good), function(j) all(good[j:length(good)]),
                      logical(1))
  if (!any(sustained)) return(NA_integer_)
  evaluation_grid[which(sustained)[1L]]
}

as_iteration_by_chain <- function(x, nchain, label) {
  if (is.null(x)) stop(label, " was not returned.")
  if (is.null(dim(x))) return(matrix(x, ncol = 1L))
  if (nrow(x) == nchain) return(t(x))
  if (ncol(x) == nchain) return(x)
  stop("Unexpected dimensions for ", label, ": ", paste(dim(x), collapse = " x "))
}

extract_yhat <- function(fit, nchain, total_iterations, n) {
  expected <- c(nchain, total_iterations, n)
  if (!identical(dim(fit$yhat.train), expected)) {
    stop("Unexpected yhat.train dimensions: ",
         paste(dim(fit$yhat.train), collapse = " x "),
         "; expected ", paste(expected, collapse = " x "))
  }
  fit$yhat.train
}

project_yhat <- function(yhat, projection_matrix) {
  nchain <- dim(yhat)[1L]
  iterations <- dim(yhat)[2L]
  result <- array(
    NA_real_,
    dim = c(iterations, nchain, ncol(projection_matrix)),
    dimnames = list(NULL, NULL, colnames(projection_matrix))
  )
  for (chain in seq_len(nchain)) {
    result[, chain, ] <-
      yhat[chain, , , drop = TRUE] %*% projection_matrix
  }
  result
}

diagnostic_row <- function(draws_full, burn, elapsed_seconds, model,
                           component, replicate_id, setting_id, n, sigma,
                           config) {
  post <- draws_full[(burn + 1L):nrow(draws_full), , drop = FALSE]
  iat <- apply(post, 2L, short_lag_iat)
  gz <- apply(post, 2L, geweke_z)

  data.frame(
    replicate_id = replicate_id,
    setting_id = setting_id,
    model = model,
    component = component,
    n = n,
    sigma = if (model == "Gaussian BART") sigma else NA_real_,
    elapsed_seconds = elapsed_seconds,
    burn = burn,
    retained_iterations = nrow(post),
    Rhat = gelman_rhat(post),
    Geweke_abs_max = max(abs(gz), na.rm = TRUE),
    IAT_mean = mean(iat),
    IAT_max = max(iat),
    Rhat_full_chain = gelman_rhat(draws_full),
    time_to_Rhat_1_05 = first_sustained_rhat_crossing(
      draws_full, 1.05, config$rhat_grid_size
    ),
    time_to_Rhat_1_01 = first_sustained_rhat_crossing(
      draws_full, 1.01, config$rhat_grid_size
    ),
    stringsAsFactors = FALSE
  )
}

compute_probit_deviance <- function(yhat, y) {
  iterations <- dim(yhat)[2L]
  nchain <- dim(yhat)[1L]
  result <- matrix(NA_real_, iterations, nchain)
  for (chain in seq_len(nchain)) {
    probability <- pmin(
      pmax(pnorm(yhat[chain, , , drop = TRUE]), 1e-12),
      1 - 1e-12
    )
    log_likelihood <-
      sweep(log(probability), 2L, y, "*") +
      sweep(log1p(-probability), 2L, 1 - y, "*")
    result[, chain] <- -2 * rowSums(log_likelihood)
  }
  result
}
