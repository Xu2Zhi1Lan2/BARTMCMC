# Numerical illustration for Assumption 2: fixed-tree BART backfitting drift
#
# Purpose
# -------
# This is a small, fully reproducible illustration of the Gaussian
# Gauss--Seidel mechanism behind Assumption 2.  It is NOT a numerical test or
# verification of the assumption for the full random-tree Metropolis kernel.
# The tree topology is held fixed, so the experiment isolates the conditional
# leaf-parameter update that is embedded in an ordinary BART sweep.
#
# Run from any directory with:
#   Rscript assumption2_numerical_illustration.R
# or, for a faster smoke test:
#   Rscript assumption2_numerical_illustration.R --quick
#
# No contributed R packages are required.  Outputs are written to
# assumption2_numerical_output/ next to this script.

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- if (length(script_arg) == 1L) {
  dirname(normalizePath(sub("^--file=", "", script_arg)))
} else {
  normalizePath(getwd())
}

quick_run <- "--quick" %in% commandArgs(trailingOnly = TRUE)
cfg <- list(
  n = 120L,
  n_rep = if (quick_run) 250L else 1000L,
  seed = 20260824L,
  sigma_true = 0.50,
  tau = 0.75,
  sigma2_grid = c(0.05, 0.25, 1.00, 4.00),
  cancellation_grid = c(0, 0.5, 1, 2, 4, 6, 8)
)

output_dir <- file.path(script_dir, "assumption2_numerical_output")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# 1. Known design, true tree, and true regression function
# ---------------------------------------------------------------------------
#
# The topology is the same three-leaf tree used in panel (a) of the toy figure:
#
#                     sex
#                 / F      M \
#              age          leaf 3
#         >= 37 /   \\ < 37
#          leaf 1     leaf 2
#
# BMI is generated as a candidate splitting variable but is not used by the
# true tree.  The terminal means below completely specify the known f.

generate_data <- function(n, sigma, seed) {
  set.seed(seed)
  sex <- sample(c("F", "M"), n, replace = TRUE)
  age <- sample(27:51, n, replace = TRUE)
  bmi <- sample(seq(19.1, 32.3, by = 0.1), n, replace = TRUE)

  leaf <- ifelse(sex == "M", 3L, ifelse(age >= 37L, 1L, 2L))
  true_leaf_mean <- c(1.50, -1.00, 0.50)
  f <- true_leaf_mean[leaf]
  y <- f + stats::rnorm(n, sd = sigma)

  data.frame(
    sex = factor(sex, levels = c("F", "M")),
    age = age,
    BMI = bmi,
    leaf = leaf,
    f = f,
    y = y
  )
}

dat <- generate_data(cfg$n, cfg$sigma_true, cfg$seed)
true_mu <- c(1.50, -1.00, 0.50)
leaf_n <- as.numeric(tabulate(dat$leaf, nbins = length(true_mu)))
leaf_ybar <- as.numeric(tapply(dat$y, dat$leaf, mean))

if (any(leaf_n == 0L)) stop("At least one true-tree leaf is empty.")

# ---------------------------------------------------------------------------
# 2. A ray of increasingly energetic but observationally equivalent states
# ---------------------------------------------------------------------------
#
# We use a two-tree additive BART model.  Both trees have the known topology.
# For h = (1,-1,1), initialize their terminal means as
#
#   mu_1(L) = mu_true + L h,       mu_2(L) = -L h.
#
# Hence g_1(x_i) + g_2(x_i) = f(x_i) for every observation and every L.  The
# likelihood is identical along the whole ray, while the component-wise energy
#
#   W_I = 1 + ||z_1||^2 + ||z_2||^2
#
# grows quadratically.  Large L therefore represents severe between-tree
# cancellation, a natural stress direction for backfitting drift.

cancellation_direction <- c(1, -1, 1)

make_initial_state <- function(L) {
  mu1 <- true_mu + L * cancellation_direction
  mu2 <- -L * cancellation_direction
  z1 <- mu1[dat$leaf]
  z2 <- mu2[dat$leaf]
  stopifnot(max(abs(z1 + z2 - dat$f)) < 1e-12)
  list(mu1 = mu1, mu2 = mu2, z1 = z1, z2 = z2)
}

W_identity <- function(mu1, mu2) {
  1 + sum(leaf_n * (mu1^2 + mu2^2))
}

# ---------------------------------------------------------------------------
# 3. One full fixed-tree Gaussian backfitting sweep
# ---------------------------------------------------------------------------
#
# Each terminal mean has the BART prior N(0, tau^2), and sigma^2 is conditioned
# upon.  Updating tree 1 and then tree 2 gives, in leaf ell,
#
#   mu_1' | mu_2,y ~ N{a_ell (ybar_ell-mu_2), v_ell},
#   mu_2' | mu_1',y ~ N{a_ell (ybar_ell-mu_1'), v_ell},
#
# where v_ell = sigma^2 tau^2/(sigma^2+n_ell tau^2) and
# a_ell = n_ell tau^2/(sigma^2+n_ell tau^2).  Thus E(W_I') is available in
# closed form.  We calculate it exactly and independently estimate it by Monte
# Carlo to make the conditional expectation tangible.

posterior_constants <- function(sigma2, tau2) {
  denominator <- sigma2 + leaf_n * tau2
  list(
    a = leaf_n * tau2 / denominator,
    v = sigma2 * tau2 / denominator
  )
}

exact_one_sweep_mean_W <- function(mu2, sigma2, tau2) {
  pv <- posterior_constants(sigma2, tau2)
  mean1 <- pv$a * (leaf_ybar - mu2)
  second1 <- pv$v + mean1^2

  # Integrate first over mu_2' | mu_1', then over mu_1'.
  second2 <- pv$v + pv$a^2 * ((leaf_ybar - mean1)^2 + pv$v)
  1 + sum(leaf_n * (second1 + second2))
}

draw_one_sweep_W <- function(mu2, sigma2, tau2, n_rep) {
  pv <- posterior_constants(sigma2, tau2)
  result <- numeric(n_rep)

  for (b in seq_len(n_rep)) {
    mu1_new <- stats::rnorm(
      length(mu2),
      mean = pv$a * (leaf_ybar - mu2),
      sd = sqrt(pv$v)
    )
    mu2_new <- stats::rnorm(
      length(mu2),
      mean = pv$a * (leaf_ybar - mu1_new),
      sd = sqrt(pv$v)
    )
    result[b] <- W_identity(mu1_new, mu2_new)
  }
  result
}

set.seed(cfg$seed + 1L)
raw_results <- vector(
  "list",
  length(cfg$sigma2_grid) * length(cfg$cancellation_grid)
)
summary_results <- raw_results
index <- 0L

for (sigma2 in cfg$sigma2_grid) {
  for (L in cfg$cancellation_grid) {
    index <- index + 1L
    initial <- make_initial_state(L)
    W_before <- W_identity(initial$mu1, initial$mu2)
    W_after_exact <- exact_one_sweep_mean_W(
      initial$mu2, sigma2, cfg$tau^2
    )
    W_after_draws <- draw_one_sweep_W(
      initial$mu2, sigma2, cfg$tau^2, cfg$n_rep
    )

    mc_mean <- mean(W_after_draws)
    mc_se <- stats::sd(W_after_draws) / sqrt(cfg$n_rep)
    raw_results[[index]] <- data.frame(
      sigma2 = sigma2,
      cancellation_L = L,
      repetition = seq_len(cfg$n_rep),
      W_before = W_before,
      W_after = W_after_draws
    )
    summary_results[[index]] <- data.frame(
      sigma2 = sigma2,
      cancellation_L = L,
      W_before = W_before,
      W_after_exact = W_after_exact,
      W_after_mc = mc_mean,
      mc_se = mc_se,
      mc_lower_95 = mc_mean - stats::qnorm(0.975) * mc_se,
      mc_upper_95 = mc_mean + stats::qnorm(0.975) * mc_se,
      exact_ratio = W_after_exact / W_before,
      mc_z = (mc_mean - W_after_exact) / mc_se
    )
  }
}

raw_results <- do.call(rbind, raw_results)
summary_results <- do.call(rbind, summary_results)
row.names(raw_results) <- NULL
row.names(summary_results) <- NULL

# Normalize only for plotting.  This is an affine rescaling of W_I-1 and does
# not alter the visual contraction comparison.
summary_results$Wbar_before <- (summary_results$W_before - 1) / (2 * cfg$n)
summary_results$Wbar_after_exact <-
  (summary_results$W_after_exact - 1) / (2 * cfg$n)
summary_results$Wbar_after_mc <-
  (summary_results$W_after_mc - 1) / (2 * cfg$n)

# A descriptive high-energy affine fit.  Its slope is an empirical summary,
# not an estimator or proof of the global gamma_bf(sigma^2).
fit_results <- do.call(rbind, lapply(cfg$sigma2_grid, function(sigma2) {
  target_sigma2 <- sigma2
  d <- summary_results[
    summary_results$sigma2 == target_sigma2 &
      summary_results$cancellation_L >= 2,
  ]
  fit <- stats::lm(W_after_exact ~ W_before, data = d)
  data.frame(
    sigma2 = sigma2,
    high_energy_intercept = unname(stats::coef(fit)[1L]),
    high_energy_slope = unname(stats::coef(fit)[2L]),
    max_exact_ratio_on_grid = max(d$exact_ratio),
    min_leaf_shrinkage = min(posterior_constants(sigma2, cfg$tau^2)$a),
    max_leaf_shrinkage = max(posterior_constants(sigma2, cfg$tau^2)$a)
  )
}))

# Guard against a coding error in either the analytic or simulation route.
max_abs_mc_z <- max(abs(summary_results$mc_z[is.finite(summary_results$mc_z)]))
if (max_abs_mc_z > 6) {
  stop("Monte Carlo and exact conditional means disagree: max |z| = ",
       signif(max_abs_mc_z, 4))
}

# ---------------------------------------------------------------------------
# 4. Save numerical results
# ---------------------------------------------------------------------------

utils::write.csv(
  dat,
  file.path(output_dir, "assumption2_known_data.csv"),
  row.names = FALSE
)
utils::write.csv(
  raw_results,
  file.path(output_dir, "assumption2_one_sweep_draws.csv"),
  row.names = FALSE
)
utils::write.csv(
  summary_results,
  file.path(output_dir, "assumption2_drift_summary.csv"),
  row.names = FALSE
)
utils::write.csv(
  fit_results,
  file.path(output_dir, "assumption2_high_energy_fits.csv"),
  row.names = FALSE
)

# ---------------------------------------------------------------------------
# 5. Two-panel figure
# ---------------------------------------------------------------------------

sigma_labels <- as.expression(lapply(
  cfg$sigma2_grid,
  function(s) bquote(sigma^2 == .(s))
))
line_types <- c(1, 2, 3, 4)
point_types <- c(16, 17, 15, 18)
line_colours <- c("#0072B2", "#D55E00", "#009E73", "#7A5195")

draw_drift_figure <- function() {
  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)
  graphics::par(
    mfrow = c(1, 2),
    mar = c(4.4, 4.7, 2.3, 0.8),
    oma = c(0.2, 0.2, 0.8, 0.2),
    mgp = c(2.7, 0.8, 0),
    las = 1,
    family = "serif",
    cex = 0.95
  )

  plot_limit <- range(
    c(summary_results$Wbar_before, summary_results$Wbar_after_exact),
    finite = TRUE
  )
  plot_limit <- c(0, plot_limit[2L] * 1.04)
  graphics::plot(
    NA_real_, NA_real_,
    xlim = plot_limit,
    ylim = plot_limit,
    xlab = expression(paste("Before sweep:  ", (W[I] - 1)/(2*n))),
    ylab = expression(paste("After sweep:  ", (E(W[I]^minute) - 1)/(2*n))),
    main = "(a) One-sweep conditional mean",
    xaxs = "i", yaxs = "i"
  )
  graphics::abline(a = 0, b = 1, col = "grey55", lty = 3, lwd = 1.3)

  for (j in seq_along(cfg$sigma2_grid)) {
    d <- summary_results[summary_results$sigma2 == cfg$sigma2_grid[j], ]
    graphics::lines(
      d$Wbar_before, d$Wbar_after_exact,
      col = line_colours[j], lty = line_types[j], lwd = 2
    )
    graphics::points(
      d$Wbar_before, d$Wbar_after_mc,
      col = line_colours[j], pch = point_types[j], cex = 0.75
    )
  }
  graphics::legend(
    "topleft",
    legend = c(sigma_labels, expression("No drift: " * y == x)),
    col = c(line_colours, "grey55"),
    lty = c(line_types, 3),
    pch = c(point_types, NA_integer_),
    lwd = c(rep(2, length(line_types)), 1.3),
    bty = "n", cex = 0.78
  )

  ratio_limit <- range(summary_results$exact_ratio, finite = TRUE)
  ratio_limit <- c(min(0.55, ratio_limit[1L] - 0.03),
                   max(1.03, ratio_limit[2L] + 0.03))
  graphics::plot(
    NA_real_, NA_real_,
    xlim = range(cfg$cancellation_grid),
    ylim = ratio_limit,
    xlab = expression("Cancellation amplitude  " * a[plain(init)]),
    ylab = expression(E(W[I]^minute) / W[I]),
    main = "(b) Energy ratio along the cancellation ray"
  )
  graphics::abline(h = 1, col = "grey55", lty = 3, lwd = 1.3)
  for (j in seq_along(cfg$sigma2_grid)) {
    d <- summary_results[summary_results$sigma2 == cfg$sigma2_grid[j], ]
    graphics::lines(
      d$cancellation_L, d$exact_ratio,
      col = line_colours[j], lty = line_types[j], lwd = 2
    )
    graphics::points(
      d$cancellation_L, d$exact_ratio,
      col = line_colours[j], pch = point_types[j], cex = 0.75
    )
  }
  graphics::legend(
    "right", legend = sigma_labels,
    col = line_colours, lty = line_types, pch = point_types,
    lwd = 2, bty = "n", cex = 0.78
  )

  graphics::mtext(
    "Fixed-tree BART backfitting: exact curves; points in (a) are Monte Carlo means",
    side = 3, outer = TRUE, line = -0.2, cex = 0.95
  )
}

grDevices::png(
  file.path(output_dir, "assumption2_backfitting_drift.png"),
  width = 2200, height = 1000, res = 180
)
draw_drift_figure()
grDevices::dev.off()

grDevices::pdf(
  file.path(output_dir, "assumption2_backfitting_drift.pdf"),
  width = 11.5, height = 5.3, useDingbats = FALSE
)
draw_drift_figure()
grDevices::dev.off()

# Console handoff: enough information to evaluate the run without opening all
# files.  In particular, high-energy slopes below one are the finite-grid
# signature of the contraction mechanism illustrated here.
cat("\nAssumption 2 numerical illustration completed.\n")
cat("Known-tree leaf counts:", paste(leaf_n, collapse = ", "), "\n")
cat("Monte Carlo repetitions per state:", cfg$n_rep, "\n")
cat("Maximum |MC-exact z-score|:", round(max_abs_mc_z, 3), "\n\n")
print(fit_results, row.names = FALSE, digits = 4)
cat("\nOutputs:", normalizePath(output_dir), "\n")
