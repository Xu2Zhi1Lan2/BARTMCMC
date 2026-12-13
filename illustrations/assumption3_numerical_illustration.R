# Numerical illustration for Assumption 3: polynomial relaxation with n
#
# Purpose
# -------
# Assumption 3 concerns the growth, along a sequence of datasets, of the
# geometric relaxation scale (1-varpi_{*,n})^{-1} and the initialization
# prefactor M_{*,n} L_n.  Those theorem constants are not directly identifiable
# from a finite MCMC run.  This script therefore computes transparent analogues
# in the same two-tree, fixed-topology Gaussian BART slice used for the
# Assumption 2 illustration:
#
#   1. the exact slow-mode relaxation scale (1-rho_n)^{-1};
#   2. the exact drift budget W_I(theta_{0,n}) of a polynomially growing
#      cancellation initialization;
#   3. a computable projected geometric-envelope prefactor; and
#   4. the exact persistent projected-TV mixing time of the slow leaf mean.
#
# This is a numerical illustration of polynomial scaling, not a verification
# of Assumption 3 for the full random-tree BART kernel.
#
# Run:
#   Rscript assumption3_numerical_illustration.R
#   Rscript assumption3_numerical_illustration.R --quick
#
# No contributed R packages are required.  Outputs are written to
# assumption3_numerical_output/ next to this script.

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- if (length(script_arg) == 1L) {
  dirname(normalizePath(sub("^--file=", "", script_arg)))
} else {
  normalizePath(getwd())
}

quick_run <- "--quick" %in% commandArgs(trailingOnly = TRUE)
cfg <- list(
  n_grid = c(60L, 120L, 240L, 480L, 960L, 1920L),
  seed = 20260825L,
  sigma2 = 1.00,
  tau = 0.75,
  epsilon_tv = 0.10,
  cancellation_exponent = 0.25,
  cancellation_at_n_min = 2.00,
  mc_length = if (quick_run) 20000L else 100000L
)

if (any(cfg$n_grid %% 3L != 0L)) {
  stop("Every n in n_grid must be divisible by three for the balanced design.")
}

output_dir <- file.path(script_dir, "assumption3_numerical_output")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# 1. Nested datasets from the known three-leaf tree
# ---------------------------------------------------------------------------
#
# The observations cycle through the three leaves, so every prefix n in the
# grid has n/3 observations per leaf.  This removes irrelevant random leaf-size
# fluctuations from the scaling calculation.  The true topology is
#
#                     sex
#                 / F      M \
#              age          leaf 3
#         >= 37 /   \\ < 37
#          leaf 1     leaf 2

generate_nested_data <- function(n_max, sigma, seed) {
  set.seed(seed)
  leaf <- rep(1:3, length.out = n_max)
  sex <- ifelse(leaf == 3L, "M", "F")
  age <- integer(n_max)
  age[leaf == 1L] <- sample(37:51, sum(leaf == 1L), replace = TRUE)
  age[leaf == 2L] <- sample(27:36, sum(leaf == 2L), replace = TRUE)
  age[leaf == 3L] <- sample(27:51, sum(leaf == 3L), replace = TRUE)
  bmi <- sample(seq(19.1, 32.3, by = 0.1), n_max, replace = TRUE)

  true_mu <- c(1.50, -1.00, 0.50)
  f <- true_mu[leaf]
  y <- f + stats::rnorm(n_max, sd = sigma)

  data.frame(
    sex = factor(sex, levels = c("F", "M")),
    age = age,
    BMI = bmi,
    leaf = leaf,
    f = f,
    y = y
  )
}

dat_max <- generate_nested_data(
  max(cfg$n_grid), sqrt(cfg$sigma2), cfg$seed
)
true_mu <- c(1.50, -1.00, 0.50)
cancellation_direction <- c(1, -1, 1)

# ---------------------------------------------------------------------------
# 2. Exact slow mode of a two-tree Gaussian backfitting sweep
# ---------------------------------------------------------------------------
#
# Both additive trees use the known topology.  Within one leaf with n_l data,
# define
#
#   a_n = n_l tau^2 / (sigma^2 + n_l tau^2),
#   v_n = sigma^2 tau^2 / (sigma^2 + n_l tau^2).
#
# After tree 1 and then tree 2 are updated, the second tree's leaf mean obeys
# the scalar Gaussian AR(1)
#
#   mu_{2,r+1} = c_n + rho_n mu_{2,r} + eta_r,
#   rho_n = a_n^2,
#   Var(eta_r) = v_n(1+a_n^2).
#
# Thus the exact relaxation scale is (1-rho_n)^{-1}.  Since n_l=n/3,
# 1-rho_n is asymptotically proportional to 1/n.

leaf_constants <- function(n_leaf, sigma2, tau2, ybar) {
  a <- n_leaf * tau2 / (sigma2 + n_leaf * tau2)
  v <- sigma2 * tau2 / (sigma2 + n_leaf * tau2)
  rho <- a^2
  innovation_variance <- v * (1 + a^2)
  stationary_mean <- a * ybar / (1 + a)
  stationary_variance <- v / (1 - a^2)
  list(
    a = a,
    v = v,
    rho = rho,
    innovation_variance = innovation_variance,
    stationary_mean = stationary_mean,
    stationary_variance = stationary_variance
  )
}

# Exact total-variation distance between two univariate normal distributions.
# The density-crossing points solve a quadratic; integrating the two normal
# probabilities between consecutive crossings yields 1/2 int |p-q|.
normal_tv <- function(mean1, sd1, mean2, sd2) {
  if (sd1 <= 0 || sd2 <= 0) {
    return(if (sd1 == sd2 && mean1 == mean2) 0 else 1)
  }

  scale_ref <- max(sd1, sd2)
  if (abs(sd1 - sd2) <= 1e-10 * scale_ref) {
    return(2 * stats::pnorm(abs(mean1 - mean2) / (2 * scale_ref)) - 1)
  }

  A <- 1 / (2 * sd2^2) - 1 / (2 * sd1^2)
  B <- mean1 / sd1^2 - mean2 / sd2^2
  C <- log(sd2 / sd1) - mean1^2 / (2 * sd1^2) +
    mean2^2 / (2 * sd2^2)
  discriminant <- B^2 - 4 * A * C

  if (discriminant < 0 && discriminant > -1e-10) discriminant <- 0
  if (discriminant < 0) stop("Normal density crossing calculation failed.")

  roots <- sort(c(
    (-B - sqrt(discriminant)) / (2 * A),
    (-B + sqrt(discriminant)) / (2 * A)
  ))
  bounds <- c(-Inf, unique(roots), Inf)
  interval_difference <- numeric(length(bounds) - 1L)

  for (j in seq_len(length(bounds) - 1L)) {
    p1 <- stats::pnorm(bounds[j + 1L], mean1, sd1) -
      stats::pnorm(bounds[j], mean1, sd1)
    p2 <- stats::pnorm(bounds[j + 1L], mean2, sd2) -
      stats::pnorm(bounds[j], mean2, sd2)
    interval_difference[j] <- abs(p1 - p2)
  }
  min(1, max(0, 0.5 * sum(interval_difference)))
}

# Two independent checks on the TV calculator, one equal-variance and one
# unequal-variance case.
tv_equal_check <- normal_tv(0, 1, 1, 1)
tv_equal_truth <- 2 * stats::pnorm(0.5) - 1
tv_unequal_check <- normal_tv(0.3, 0.7, -0.2, 1.4)
tv_unequal_truth <- 0.5 * stats::integrate(
  function(x) abs(stats::dnorm(x, 0.3, 0.7) - stats::dnorm(x, -0.2, 1.4)),
  lower = -Inf, upper = Inf, rel.tol = 1e-10
)$value
stopifnot(
  abs(tv_equal_check - tv_equal_truth) < 1e-10,
  abs(tv_unequal_check - tv_unequal_truth) < 1e-8
)

# ---------------------------------------------------------------------------
# 3. Scaling experiment over n
# ---------------------------------------------------------------------------

summary_list <- vector("list", length(cfg$n_grid))
trajectory_list <- vector("list", length(cfg$n_grid))
set.seed(cfg$seed + 1L)

for (j in seq_along(cfg$n_grid)) {
  n <- cfg$n_grid[j]
  dat <- dat_max[seq_len(n), ]
  n_leaf <- n / 3
  leaf_ybar <- as.numeric(tapply(dat$y, dat$leaf, mean))

  # All leaves have the same n_leaf and hence the same rho.  Leaf 1 is used for
  # the one-dimensional projected-TV calculation.
  lc <- leaf_constants(
    n_leaf, cfg$sigma2, cfg$tau^2, leaf_ybar[1L]
  )
  relaxation_exact <- 1 / (1 - lc$rho)

  # Independent Monte Carlo check of rho using a stationary draw from the exact
  # AR(1) slow mode.  This is simulation, not an input to any exact curve.
  ar_draw <- as.numeric(stats::arima.sim(
    model = list(ar = lc$rho),
    n = cfg$mc_length,
    sd = sqrt(lc$innovation_variance)
  )) + lc$stationary_mean
  rho_mc <- stats::cor(ar_draw[-length(ar_draw)], ar_draw[-1L])
  relaxation_mc <- 1 / (1 - rho_mc)

  # Polynomially growing initialization class.  The two trees cancel exactly,
  # so their total fitted value still equals f at every observed x.
  cancellation <- cfg$cancellation_at_n_min *
    (n / min(cfg$n_grid))^cfg$cancellation_exponent
  mu1_initial <- true_mu + cancellation * cancellation_direction
  mu2_initial <- -cancellation * cancellation_direction
  W_initial <- 1 + n_leaf * sum(mu1_initial^2 + mu2_initial^2)

  # Exact projected law after r sweeps, starting from deterministic mu_2,leaf1.
  initial_leaf_value <- mu2_initial[1L]
  initial_difference <- initial_leaf_value - lc$stationary_mean
  stationary_sd <- sqrt(lc$stationary_variance)

  # Twenty relaxation scales comfortably covers the 0.10-TV threshold here.
  r_max <- max(50L, ceiling(20 * relaxation_exact))
  r_grid <- 0:r_max
  rho_power <- lc$rho^r_grid
  mean_r <- lc$stationary_mean + rho_power * initial_difference
  sd_r <- stationary_sd * sqrt(pmax(0, 1 - lc$rho^(2 * r_grid)))
  tv_r <- vapply(
    seq_along(r_grid),
    function(k) normal_tv(
      mean_r[k], sd_r[k], lc$stationary_mean, stationary_sd
    ),
    numeric(1L)
  )

  # Persistent definition: all later recorded distances must be <= epsilon.
  tail_max <- rev(cummax(rev(tv_r)))
  eligible <- which(tail_max <= cfg$epsilon_tv)
  if (length(eligible) == 0L) {
    stop("Increase r_max: projected TV did not reach epsilon for n = ", n)
  }
  projected_tv_mix <- r_grid[min(eligible)]

  # Smallest geometric-envelope prefactor on the numerically stable part of
  # the exact trajectory: TV_r <= C_n rho_n^r.  It is a projected, observable
  # analogue of the abstract M_{*,n}L_n prefactor.
  stable <- r_grid >= 1L & rho_power >= 1e-6
  projected_prefactor <- max(tv_r[stable] / rho_power[stable])

  summary_list[[j]] <- data.frame(
    n = n,
    n_per_leaf = n_leaf,
    a_n = lc$a,
    rho_exact = lc$rho,
    rho_mc = rho_mc,
    relaxation_exact = relaxation_exact,
    relaxation_mc = relaxation_mc,
    cancellation_amplitude = cancellation,
    L_n_W_initial = W_initial,
    projected_envelope_C_n = projected_prefactor,
    projected_tv_epsilon = cfg$epsilon_tv,
    projected_tv_mix = projected_tv_mix,
    mix_over_n_log_n = projected_tv_mix / (n * log(n)),
    stationary_mean_leaf1 = lc$stationary_mean,
    stationary_sd_leaf1 = stationary_sd
  )
  trajectory_list[[j]] <- data.frame(
    n = n,
    sweep = r_grid,
    projected_tv = tv_r,
    geometric_reference = pmin(1, projected_prefactor * rho_power)
  )
}

summary_results <- do.call(rbind, summary_list)
trajectory_results <- do.call(rbind, trajectory_list)
row.names(summary_results) <- NULL
row.names(trajectory_results) <- NULL

log_log_slope <- function(y, x = summary_results$n) {
  unname(stats::coef(stats::lm(log(y) ~ log(x)))[2L])
}

scaling_fits <- data.frame(
  quantity = c(
    "exact relaxation scale",
    "initial drift budget L_n",
    "projected envelope C_n",
    "projected TV mixing time"
  ),
  log_log_slope = c(
    log_log_slope(summary_results$relaxation_exact),
    log_log_slope(summary_results$L_n_W_initial),
    log_log_slope(summary_results$projected_envelope_C_n),
    log_log_slope(summary_results$projected_tv_mix)
  ),
  interpretation = c(
    "proxy for kappa_r; asymptotic target 1",
    paste0("chosen class; asymptotic target ",
           1 + 2 * cfg$cancellation_exponent),
    "projected analogue of the geometric prefactor",
    "contains the additional log(n) factor"
  )
)

# Basic numerical checks: exact relaxation must increase, the empirical AR
# estimate should track it reasonably, and the selected projected envelope must
# dominate the saved exact trajectory up to numerical tolerance.
stopifnot(
  all(diff(summary_results$relaxation_exact) > 0),
  all(diff(summary_results$L_n_W_initial) > 0),
  max(abs(summary_results$rho_mc - summary_results$rho_exact)) < 0.02
)

for (n in cfg$n_grid) {
  d <- trajectory_results[trajectory_results$n == n, ]
  stopifnot(all(d$projected_tv <= d$geometric_reference + 1e-10))
}

# ---------------------------------------------------------------------------
# 4. Save numerical results
# ---------------------------------------------------------------------------

utils::write.csv(
  dat_max,
  file.path(output_dir, "assumption3_nested_known_data.csv"),
  row.names = FALSE
)
utils::write.csv(
  summary_results,
  file.path(output_dir, "assumption3_scaling_summary.csv"),
  row.names = FALSE
)
utils::write.csv(
  trajectory_results,
  file.path(output_dir, "assumption3_projected_tv_trajectories.csv"),
  row.names = FALSE
)
utils::write.csv(
  scaling_fits,
  file.path(output_dir, "assumption3_log_log_slopes.csv"),
  row.names = FALSE
)

# ---------------------------------------------------------------------------
# 5. Three-panel figure
# ---------------------------------------------------------------------------

colour_exact <- "#0072B2"
colour_mc <- "#D55E00"
colour_budget <- "#009E73"
colour_prefactor <- "#7A5195"
colour_mix <- "#B44A3F"

draw_scaling_figure <- function() {
  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)
  graphics::par(
    mfrow = c(1, 3),
    mar = c(4.5, 4.6, 2.4, 0.8),
    oma = c(0.2, 0.2, 1.0, 0.2),
    mgp = c(2.7, 0.8, 0),
    las = 1,
    family = "serif",
    cex = 0.92
  )

  # (a) Exact and Monte Carlo relaxation scales.
  y_relax <- range(c(
    summary_results$relaxation_exact,
    summary_results$relaxation_mc
  ))
  graphics::plot(
    summary_results$n, summary_results$relaxation_exact,
    log = "xy", type = "b", pch = 16, lwd = 2,
    col = colour_exact, ylim = y_relax,
    xlab = expression("Sample size  " * n),
    ylab = expression((1-rho[plain(AR)*","*n])^{-1}),
    main = "(a) Relaxation scale"
  )
  graphics::lines(
    summary_results$n, summary_results$relaxation_mc,
    type = "b", pch = 1, lty = 2, lwd = 1.5, col = colour_mc
  )
  graphics::legend(
    "topleft", legend = c("Exact", "Monte Carlo AR estimate"),
    col = c(colour_exact, colour_mc), pch = c(16, 1),
    lty = c(1, 2), lwd = c(2, 1.5), bty = "n", cex = 0.76
  )
  graphics::mtext(
    paste0("log-log slope = ",
           formatC(scaling_fits$log_log_slope[1L], digits = 3, format = "f")),
    side = 3, line = 0.15, cex = 0.75
  )

  # (b) Normalize at n_min so two polynomial quantities can share one axis.
  budget_relative <- summary_results$L_n_W_initial /
    summary_results$L_n_W_initial[1L]
  prefactor_relative <- summary_results$projected_envelope_C_n /
    summary_results$projected_envelope_C_n[1L]
  graphics::plot(
    summary_results$n, budget_relative,
    log = "xy", type = "b", pch = 15, lwd = 2,
    col = colour_budget,
    ylim = range(c(budget_relative, prefactor_relative)),
    xlab = expression("Sample size  " * n),
    ylab = "Relative size (value at n = 60 is 1)",
    main = "(b) Polynomial prefactors"
  )
  graphics::lines(
    summary_results$n, prefactor_relative,
    type = "b", pch = 18, lty = 2, lwd = 2,
    col = colour_prefactor
  )
  graphics::legend(
    "topleft",
    legend = c(expression("Initial forest energy  " * L[n]),
               expression("Finite-grid coefficient  " * C[n])),
    col = c(colour_budget, colour_prefactor),
    pch = c(15, 18), lty = c(1, 2), lwd = 2,
    bty = "n", cex = 0.76
  )
  graphics::mtext(
    paste0(
      "slopes: ",
      formatC(scaling_fits$log_log_slope[2L], digits = 2, format = "f"),
      " and ",
      formatC(scaling_fits$log_log_slope[3L], digits = 2, format = "f")
    ),
    side = 3, line = 0.15, cex = 0.75
  )

  # (c) Projected-TV mixing time and the n log n form from the theorem.
  reference_n_log_n <- summary_results$n * log(summary_results$n)
  reference_n_log_n <- reference_n_log_n *
    summary_results$projected_tv_mix[1L] / reference_n_log_n[1L]
  graphics::plot(
    summary_results$n, summary_results$projected_tv_mix,
    log = "xy", type = "b", pch = 17, lwd = 2,
    col = colour_mix,
    ylim = range(c(summary_results$projected_tv_mix, reference_n_log_n)),
    xlab = expression("Sample size  " * n),
    ylab = "Sweeps to projected TV <= 0.10",
    main = "(c) Projected mixing time"
  )
  graphics::lines(
    summary_results$n, reference_n_log_n,
    lty = 3, lwd = 1.7, col = "grey45"
  )
  graphics::legend(
    "topleft",
    legend = c("Exact projected TV", expression("Reference  " * n * log(n))),
    col = c(colour_mix, "grey45"), pch = c(17, NA_integer_),
    lty = c(1, 3), lwd = c(2, 1.7), bty = "n", cex = 0.76
  )

  graphics::mtext(
    "Fixed-tree BART sequence: computable analogues of Assumption 3",
    side = 3, outer = TRUE, line = -0.15, cex = 0.98
  )
}

grDevices::png(
  file.path(output_dir, "assumption3_polynomial_scaling.png"),
  width = 2700, height = 950, res = 180
)
draw_scaling_figure()
grDevices::dev.off()

grDevices::pdf(
  file.path(output_dir, "assumption3_polynomial_scaling.pdf"),
  width = 14.2, height = 5.0, useDingbats = FALSE
)
draw_scaling_figure()
grDevices::dev.off()

cat("\nAssumption 3 numerical illustration completed.\n")
cat("n grid:", paste(cfg$n_grid, collapse = ", "), "\n")
cat("Cancellation exponent:", cfg$cancellation_exponent, "\n")
cat("Projected-TV threshold:", cfg$epsilon_tv, "\n\n")
print(scaling_fits, row.names = FALSE, digits = 4)
cat("\nSelected summary columns:\n")
print(
  summary_results[, c(
    "n", "rho_exact", "relaxation_exact", "L_n_W_initial",
    "projected_envelope_C_n", "projected_tv_mix", "mix_over_n_log_n"
  )],
  row.names = FALSE, digits = 4
)
cat("\nOutputs:", normalizePath(output_dir), "\n")
