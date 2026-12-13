# Numerical illustration for Assumption 4: regional predictive equivalence
# and structural metastability
#
# Purpose
# -------
# This script constructs two distinct regression-tree representations that
# induce exactly the same partition on the observed design:
#
#   Region A: split at the root on sex;
#   Region B: split at the root on BMI >= 25.6.
#
# BMI is deliberately generated as a redundant encoding of sex, so the two
# split trees have identical Gaussian leaf posteriors and identical fitted-
# value posteriors.  Hence the predictive regional discrepancy Eq is exactly
# zero in this toy construction.  A birth--death-only sampler cannot replace
# one root rule directly: it must delete the signal split, visit the stump, and
# then birth the alternative rule.  The conjugate BART marginal likelihood
# makes the accepted death probability exponentially small with n.
#
# We calculate that genuine BART death acceptance and use half of it as the
# effective crossing probability in a transparent two-region coarse-grained
# chain (after reaching the stump, the reverse birth chooses either equivalent
# rule with probability 1/2).  This reduced chain makes Eq, Loc, Esc, Leak and
# the projected/tree mixing separation exactly computable.  It is a numerical
# illustration of Assumption 4's mechanism, not a verification for the full
# random-tree BART kernel.
#
# Run:
#   Rscript assumption4_numerical_illustration.R
#
# No contributed R packages are required.  Outputs are written to
# assumption4_numerical_output/ next to this script.

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- if (length(script_arg) == 1L) {
  dirname(normalizePath(sub("^--file=", "", script_arg)))
} else {
  normalizePath(getwd())
}

cfg <- list(
  n_grid = c(40L, 80L, 120L, 160L, 240L, 320L, 400L),
  sigma2 = 1.00,
  tau = 0.75,
  signal_half_difference = 0.30,
  bmi_cut = 25.6,
  alpha = 0.95,
  beta = 2.00,
  rule_probability = 0.50,
  epsilon = 0.10,
  seed = 20260826L
)

if (any(cfg$n_grid %% 4L != 0L)) {
  stop("Every n in n_grid must be divisible by four.")
}

output_dir <- file.path(script_dir, "assumption4_numerical_output")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# 1. Nested known-tree data with two redundant admissible root rules
# ---------------------------------------------------------------------------
#
# Each block of four observations is
#
#   F with errors -1,+1; M with errors -1,+1.
#
# This gives exactly balanced leaves, fixed within-leaf noise, and group means
# -signal and +signal for every n.  All F observations have BMI < 25.6 and all
# M observations have BMI >= 25.6, so sex and the BMI rule induce the same
# partition.  Age remains an unused candidate splitting variable.

generate_nested_data <- function(n_max, signal, bmi_cut, seed) {
  set.seed(seed)
  block_position <- rep(1:4, length.out = n_max)
  sex <- ifelse(block_position <= 2L, "F", "M")
  epsilon <- rep(c(-1, 1, -1, 1), length.out = n_max)
  f <- ifelse(sex == "F", -signal, signal)

  bmi <- numeric(n_max)
  bmi[sex == "F"] <- rep(c(22.0, 24.0), length.out = sum(sex == "F"))
  bmi[sex == "M"] <- rep(c(27.5, 30.0), length.out = sum(sex == "M"))
  age <- sample(27:51, n_max, replace = TRUE)

  data.frame(
    sex = factor(sex, levels = c("F", "M")),
    age = age,
    BMI = bmi,
    f = f,
    epsilon = epsilon,
    y = f + epsilon,
    sex_leaf = ifelse(sex == "F", 1L, 2L),
    bmi_leaf = ifelse(bmi < bmi_cut, 1L, 2L)
  )
}

dat_max <- generate_nested_data(
  max(cfg$n_grid), cfg$signal_half_difference, cfg$bmi_cut, cfg$seed
)
stopifnot(identical(dat_max$sex_leaf, dat_max$bmi_leaf))

# ---------------------------------------------------------------------------
# 2. Conjugate marginal likelihood and the signal-deletion barrier
# ---------------------------------------------------------------------------

log_marginal_leaf <- function(y, sigma2, tau2) {
  n <- length(y)
  precision <- n / sigma2 + 1 / tau2
  score <- sum(y) / sigma2

  -0.5 * n * log(2 * pi * sigma2) -
    0.5 * log(tau2 * precision) -
    0.5 * (sum(y^2) / sigma2 - score^2 / precision)
}

log_marginal_tree <- function(y, leaf, sigma2, tau2) {
  sum(vapply(
    split(y, leaf),
    log_marginal_leaf,
    numeric(1L),
    sigma2 = sigma2,
    tau2 = tau2
  ))
}

# Standard depth prior, restricted to the stump and the two equivalent root
# splits in this toy subspace.  The common normalizing constant is irrelevant.
p_split_depth0 <- cfg$alpha
p_split_depth1 <- cfg$alpha / (1 + 1)^cfg$beta
prior_stump <- 1 - p_split_depth0
prior_one_split <- p_split_depth0 * cfg$rule_probability *
  (1 - p_split_depth1)^2

stable_probability <- function(log_x) {
  if (log_x >= 0) 1 else exp(log_x)
}

exact_two_state_mixing_time <- function(crossing_probability, epsilon) {
  # For P=((1-p,p),(p,1-p)), starting in one region,
  # TV(r) = 0.5 * (1-2p)^r.
  if (crossing_probability <= 0) return(Inf)
  if (crossing_probability >= 0.5) return(1)
  ceiling(log(2 * epsilon) / log1p(-2 * crossing_probability))
}

results_list <- vector("list", length(cfg$n_grid))

for (j in seq_along(cfg$n_grid)) {
  n <- cfg$n_grid[j]
  dat <- dat_max[seq_len(n), ]

  log_ml_stump <- log_marginal_tree(
    dat$y, rep(1L, n), cfg$sigma2, cfg$tau^2
  )
  log_ml_sex <- log_marginal_tree(
    dat$y, dat$sex_leaf, cfg$sigma2, cfg$tau^2
  )
  log_ml_bmi <- log_marginal_tree(
    dat$y, dat$bmi_leaf, cfg$sigma2, cfg$tau^2
  )
  stopifnot(abs(log_ml_sex - log_ml_bmi) < 1e-12)

  # Marginal MH death acceptance from either split tree to the stump.  The
  # reverse birth proposes one of the two admissible rules with probability 1/2.
  log_death_ratio <-
    log(prior_stump) + log_ml_stump + log(cfg$rule_probability) -
    log(prior_one_split) - log_ml_sex
  death_acceptance <- stable_probability(log_death_ratio)

  # Effective regional crossing: accepted death, followed by selection of the
  # other equivalent birth.  This is the sole coarse-graining step.
  crossing_probability <- 0.5 * death_acceptance

  # Exact Assumption-4 analogues for the reduced regional chain.
  Eq_psi <- 0
  Loc_after_one <- 0
  horizon <- n
  Esc_horizon <- -expm1(horizon * log1p(-crossing_probability))
  region_mass <- 0.5
  initialization_defect <- 0
  one_sweep_leak <- crossing_probability

  tree_lower_bound <- ceiling(
    (1 - region_mass - initialization_defect - cfg$epsilon) /
      one_sweep_leak
  )
  tree_mixing_exact <- exact_two_state_mixing_time(
    crossing_probability, cfg$epsilon
  )

  # Conditional on either fixed split tree, all leaves are refreshed from their
  # exact Gaussian posterior in one Gibbs update.  Since the two partitions are
  # identical, the fitted projection reaches its common regional target after
  # one sweep even though the structural label may remain trapped.
  projected_mixing_upper <- 1L

  # Posterior contrast (M fitted mean minus F fitted mean), identical in A/B.
  group_stats <- lapply(split(dat$y, dat$sex_leaf), function(y_leaf) {
    n_leaf <- length(y_leaf)
    posterior_variance <- 1 / (n_leaf / cfg$sigma2 + 1 / cfg$tau^2)
    posterior_mean <- posterior_variance * sum(y_leaf) / cfg$sigma2
    c(mean = posterior_mean, variance = posterior_variance)
  })
  contrast_mean <- group_stats[[2L]]["mean"] - group_stats[[1L]]["mean"]
  contrast_sd <- sqrt(
    group_stats[[1L]]["variance"] + group_stats[[2L]]["variance"]
  )

  results_list[[j]] <- data.frame(
    n = n,
    log_marginal_stump = log_ml_stump,
    log_marginal_split = log_ml_sex,
    log_split_to_stump_BF = log_ml_sex - log_ml_stump,
    death_acceptance = death_acceptance,
    regional_crossing_probability = crossing_probability,
    barrier_minus_log_crossing = -log(crossing_probability),
    Eq_psi = Eq_psi,
    Loc_after_one = Loc_after_one,
    Esc_at_r_equal_n = Esc_horizon,
    region_mass = region_mass,
    initialization_defect = initialization_defect,
    one_sweep_leak = one_sweep_leak,
    projected_mixing_upper = projected_mixing_upper,
    tree_mixing_lower_bound = tree_lower_bound,
    tree_mixing_exact = tree_mixing_exact,
    mixing_ratio_exact = projected_mixing_upper / tree_mixing_exact,
    contrast_posterior_mean = unname(contrast_mean),
    contrast_posterior_sd = unname(contrast_sd)
  )
}

results <- do.call(rbind, results_list)
row.names(results) <- NULL

barrier_fit <- stats::lm(barrier_minus_log_crossing ~ n, data = results)
tree_fit <- stats::lm(log(tree_mixing_exact) ~ n, data = results)
fit_results <- data.frame(
  quantity = c("-log regional crossing", "log exact tree mixing time"),
  slope_per_observation = c(
    unname(stats::coef(barrier_fit)["n"]),
    unname(stats::coef(tree_fit)["n"])
  ),
  intercept = c(
    unname(stats::coef(barrier_fit)["(Intercept)"]),
    unname(stats::coef(tree_fit)["(Intercept)"])
  )
)

# Numerical checks for the intended construction.
stopifnot(
  all(diff(results$log_split_to_stump_BF) > 0),
  all(diff(results$regional_crossing_probability) < 0),
  all(results$tree_mixing_lower_bound <= results$tree_mixing_exact),
  all(results$Eq_psi == 0),
  all(results$Loc_after_one == 0)
)

# ---------------------------------------------------------------------------
# 3. Save numerical results
# ---------------------------------------------------------------------------

utils::write.csv(
  dat_max,
  file.path(output_dir, "assumption4_redundant_split_data.csv"),
  row.names = FALSE
)
utils::write.csv(
  results,
  file.path(output_dir, "assumption4_regional_summary.csv"),
  row.names = FALSE
)
utils::write.csv(
  fit_results,
  file.path(output_dir, "assumption4_exponential_fits.csv"),
  row.names = FALSE
)

# ---------------------------------------------------------------------------
# 4. Three-panel figure
# ---------------------------------------------------------------------------

colour_barrier <- "#0072B2"
colour_escape <- "#D55E00"
colour_tree <- "#7A5195"
colour_projected <- "#009E73"

draw_regional_figure <- function() {
  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)
  graphics::par(
    mfrow = c(1, 3),
    mar = c(4.5, 4.8, 2.5, 0.8),
    oma = c(0.2, 0.2, 1.0, 0.2),
    mgp = c(2.8, 0.8, 0),
    las = 1,
    family = "serif",
    cex = 0.92
  )

  # (a) The data-driven marginal-likelihood barrier.
  graphics::plot(
    results$n, results$barrier_minus_log_crossing,
    type = "b", pch = 16, lwd = 2, col = colour_barrier,
    xlab = expression("Sample size  " * n),
    ylab = expression(-log(p["cross",n])),
    main = "(a) Structural barrier"
  )
  graphics::abline(barrier_fit, lty = 2, lwd = 1.5, col = "grey45")
  graphics::legend(
    "topleft",
    legend = c("BART marginal calculation", "Linear fit in n"),
    col = c(colour_barrier, "grey45"), pch = c(16, NA_integer_),
    lty = c(1, 2), lwd = c(2, 1.5), bty = "n", cex = 0.76
  )
  graphics::mtext(
    paste0("slope = ",
           formatC(fit_results$slope_per_observation[1L],
                   digits = 3, format = "f")),
    side = 3, line = 0.2, cex = 0.76
  )

  # (b) On the polynomial horizon r=n, exit probability becomes tiny.  Eq and
  # Loc are exactly zero and are stated directly because zero cannot appear on
  # a logarithmic axis.
  positive_escape <- pmax(results$Esc_at_r_equal_n, .Machine$double.xmin)
  graphics::plot(
    results$n, positive_escape,
    log = "y", type = "b", pch = 17, lwd = 2,
    col = colour_escape,
    xlab = expression("Sample size  " * n),
    ylab = expression(Pr(tau["exit"] <= n)),
    main = "(b) Regional predictive terms"
  )
  graphics::legend(
    "topright",
    legend = c(expression("Escape at horizon  " * r == n),
               expression(Eq[Psi,n] == 0),
               expression(Loc[Psi,n](r) == 0 ~ "," ~ (r >= 1))),
    col = c(colour_escape, NA, NA), pch = c(17, NA, NA),
    lty = c(1, NA, NA), lwd = c(2, NA, NA),
    bty = "n", cex = 0.76
  )

  # (c) Constant projected mixing versus exponentially growing tree mixing.
  y_mix <- range(c(
    results$projected_mixing_upper,
    results$tree_mixing_lower_bound,
    results$tree_mixing_exact
  ))
  graphics::plot(
    results$n, results$tree_mixing_exact,
    log = "y", type = "b", pch = 18, lwd = 2,
    col = colour_tree, ylim = y_mix,
    xlab = expression("Sample size  " * n),
    ylab = expression("Mixing time at  " * epsilon == 0.10),
    main = "(c) Representation-specific mixing"
  )
  graphics::lines(
    results$n, results$tree_mixing_lower_bound,
    type = "b", pch = 1, lty = 2, lwd = 1.5, col = "grey40"
  )
  graphics::lines(
    results$n, results$projected_mixing_upper,
    type = "b", pch = 15, lwd = 2, col = colour_projected
  )
  graphics::legend(
    "topleft",
    legend = c("Exact tree-region chain", "Bottleneck lower bound",
               "Fitted projection"),
    col = c(colour_tree, "grey40", colour_projected),
    pch = c(18, 1, 15), lty = c(1, 2, 1),
    lwd = c(2, 1.5, 2), bty = "n", cex = 0.74
  )

  graphics::mtext(
    "Redundant BART splits: equivalent fitted posteriors, metastable tree labels",
    side = 3, outer = TRUE, line = -0.15, cex = 0.98
  )
}

grDevices::png(
  file.path(output_dir, "assumption4_regional_separation.png"),
  width = 2700, height = 950, res = 180
)
draw_regional_figure()
grDevices::dev.off()

grDevices::pdf(
  file.path(output_dir, "assumption4_regional_separation.pdf"),
  width = 14.2, height = 5.0, useDingbats = FALSE
)
draw_regional_figure()
grDevices::dev.off()

cat("\nAssumption 4 numerical illustration completed.\n")
cat("Equivalent root rules: sex and BMI >=", cfg$bmi_cut, "\n")
cat("Eq_psi = 0 exactly; Loc_psi(r) = 0 after one fixed-tree Gibbs refresh.\n")
cat("Epsilon:", cfg$epsilon, "\n\n")
print(fit_results, row.names = FALSE, digits = 4)
cat("\nSelected regional quantities:\n")
print(
  results[, c(
    "n", "regional_crossing_probability", "Esc_at_r_equal_n",
    "projected_mixing_upper", "tree_mixing_lower_bound",
    "tree_mixing_exact", "mixing_ratio_exact"
  )],
  row.names = FALSE, digits = 4
)
cat("\nOutputs:", normalizePath(output_dir), "\n")
