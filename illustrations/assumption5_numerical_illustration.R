# Numerical illustration for Assumption 5: four-move BART backfitting
#
# Purpose
# -------
# This script turns the six-tree cycle in toy-example Figure 1(b) into a small
# Metropolis-within-Gibbs sampler.  Each tree block performs
#
#   structural MH proposal (birth/death, change, or swap)
#   followed by an exact Gaussian leaf-mean Gibbs refresh.
#
# Starting from increasingly energetic but prediction-preserving two-tree
# cancellation states, the script estimates the one-sweep conditional mean of
# W_I under the complete four-move backfitting kernel.  It also calculates the
# spectral gap of the six-state marginal structural kernel as the positive
# birth--death mixture weight is varied.
#
# This finite tree-space experiment illustrates the two ingredients in
# Assumption 5.  It does not verify a common global drift inequality for the
# unrestricted dbarts tree space.
#
# Run:
#   Rscript assumption5_numerical_illustration.R
#   Rscript assumption5_numerical_illustration.R --quick
#
# No contributed packages are required.  Outputs are written to
# assumption5_numerical_output/ next to this script.

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- if (length(script_arg) == 1L) {
  dirname(normalizePath(sub("^--file=", "", script_arg)))
} else {
  normalizePath(getwd())
}

quick_run <- "--quick" %in% commandArgs(trailingOnly = TRUE)
cfg <- list(
  n = 120L,
  n_rep = if (quick_run) 300L else 1200L,
  seed = 20260827L,
  sigma_true = 0.50,
  tau = 0.75,
  sigma2_grid = c(0.25, 1.00, 4.00),
  cancellation_grid = c(0, 1, 2, 4, 6, 8),
  four_move_weights = c(BD = 0.40, Change = 0.30, Swap = 0.30),
  gap_bd_grid = seq(0, 0.80, by = 0.05),
  rule_probability = 1 / 6,
  alpha = 0.95,
  beta = 2.00
)

output_dir <- file.path(script_dir, "assumption5_numerical_output")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# 1. Known data and the six tree topologies from Figure 1(b)
# ---------------------------------------------------------------------------

generate_data <- function(n, sigma, seed) {
  set.seed(seed)
  sex <- sample(c("F", "M"), n, replace = TRUE)
  age <- sample(27:51, n, replace = TRUE)
  bmi <- sample(seq(19.1, 32.3, by = 0.1), n, replace = TRUE)

  true_leaf <- ifelse(sex == "M", 3L, ifelse(age >= 37L, 1L, 2L))
  true_mu <- c(1.50, -1.00, 0.50)
  f <- true_mu[true_leaf]
  y <- f + stats::rnorm(n, sd = sigma)

  data.frame(
    sex = factor(sex, levels = c("F", "M")),
    age = age,
    BMI = bmi,
    true_leaf = true_leaf,
    f = f,
    y = y
  )
}

dat <- generate_data(cfg$n, cfg$sigma_true, cfg$seed)
true_mu <- c(1.50, -1.00, 0.50)
cancellation_direction <- c(1, -1, 1)
tree_names <- LETTERS[1:6]

# Each function returns terminal-node memberships in left-to-right order.
tree_leaf <- list(
  A = function(d) ifelse(d$sex == "M", 3L,
                         ifelse(d$age >= 37L, 1L, 2L)),
  B = function(d) ifelse(
    d$sex == "F",
    ifelse(d$age >= 37L, 1L, 2L),
    ifelse(d$BMI >= 25.6, 3L, 4L)
  ),
  C = function(d) ifelse(
    d$sex == "F",
    ifelse(d$BMI >= 27.0, 1L, 2L),
    ifelse(d$BMI >= 25.6, 3L, 4L)
  ),
  D = function(d) ifelse(
    d$age < 37L, 3L,
    ifelse(d$sex == "F", 1L, 2L)
  ),
  E = function(d) ifelse(
    d$BMI < 27.0, 3L,
    ifelse(d$sex == "F", 1L, 2L)
  ),
  F = function(d) ifelse(
    d$BMI >= 27.0,
    ifelse(d$sex == "F", 1L, 2L),
    ifelse(d$BMI >= 25.6, 3L, 4L)
  )
)

leaf_id <- lapply(tree_leaf, function(fun) as.integer(fun(dat)))
n_leaves <- vapply(leaf_id, max, integer(1L))
if (any(vapply(leaf_id, function(x) any(tabulate(x, max(x)) == 0L),
               logical(1L)))) {
  stop("At least one Figure 1(b) topology has an empty terminal node.")
}

# BART depth-prior probabilities for the two topology sizes in the ring.
# A,D,E have internal depths (0,1) and terminal depths (2,2,1).
# B,C,F have internal depths (0,1,1) and four depth-2 terminals.
p_depth <- function(depth) cfg$alpha / (1 + depth)^cfg$beta
log_tree_prior <- function(number_of_leaves) {
  if (number_of_leaves == 3L) {
    internal_depths <- c(0, 1)
    terminal_depths <- c(2, 2, 1)
  } else if (number_of_leaves == 4L) {
    internal_depths <- c(0, 1, 1)
    terminal_depths <- rep(2, 4)
  } else {
    stop("Unexpected topology size.")
  }
  sum(log(p_depth(internal_depths))) +
    length(internal_depths) * log(cfg$rule_probability) +
    sum(log1p(-p_depth(terminal_depths)))
}
log_prior <- vapply(n_leaves, log_tree_prior, numeric(1L))

# Six bidirectional edges in the clockwise cycle A--B--C--F--E--D--A.
edge_table <- data.frame(
  from = c("A", "B", "C", "F", "E", "D"),
  to = c("B", "C", "F", "E", "D", "A"),
  move_class = c("BD", "Change", "Swap", "BD", "Change", "Swap"),
  forward_label = c("Birth", "Change", "Swap", "Death", "Change", "Swap"),
  reverse_label = c("Death", "Change", "Swap", "Birth", "Change", "Swap"),
  stringsAsFactors = FALSE
)

neighbor_for_move <- function(tree, move_class) {
  forward <- which(edge_table$from == tree & edge_table$move_class == move_class)
  if (length(forward) == 1L) {
    return(list(
      tree = edge_table$to[forward],
      label = edge_table$forward_label[forward]
    ))
  }
  reverse <- which(edge_table$to == tree & edge_table$move_class == move_class)
  if (length(reverse) == 1L) {
    return(list(
      tree = edge_table$from[reverse],
      label = edge_table$reverse_label[reverse]
    ))
  }
  NULL
}

# ---------------------------------------------------------------------------
# 2. Marginal structural MH and exact Gaussian leaf Gibbs
# ---------------------------------------------------------------------------

log_marginal_leaf <- function(y, sigma2, tau2) {
  n <- length(y)
  precision <- n / sigma2 + 1 / tau2
  score <- sum(y) / sigma2
  -0.5 * n * log(2 * pi * sigma2) -
    0.5 * log(tau2 * precision) -
    0.5 * (sum(y^2) / sigma2 - score^2 / precision)
}

log_marginal_tree <- function(residual, tree, sigma2, tau2) {
  groups <- split(residual, leaf_id[[tree]])
  sum(vapply(
    groups, log_marginal_leaf, numeric(1L), sigma2 = sigma2, tau2 = tau2
  ))
}

log_tree_target <- function(residual, tree, sigma2, tau2) {
  log_prior[tree] + log_marginal_tree(residual, tree, sigma2, tau2)
}

draw_leaf_means <- function(residual, tree, sigma2, tau2) {
  id <- leaf_id[[tree]]
  number <- n_leaves[tree]
  result <- numeric(number)
  for (leaf in seq_len(number)) {
    values <- residual[id == leaf]
    posterior_variance <- 1 / (length(values) / sigma2 + 1 / tau2)
    posterior_mean <- posterior_variance * sum(values) / sigma2
    result[leaf] <- stats::rnorm(
      1L, mean = posterior_mean, sd = sqrt(posterior_variance)
    )
  }
  result
}

tree_prediction <- function(tree, mu) {
  mu[leaf_id[[tree]]]
}

update_tree_block <- function(
    current_tree, other_prediction, sigma2, tau2, move_weights) {
  residual <- dat$y - other_prediction
  selected_class <- sample(names(move_weights), 1L, prob = move_weights)
  neighbor <- neighbor_for_move(current_tree, selected_class)
  proposed_tree <- current_tree
  accepted <- FALSE
  move_label <- "Hold"

  if (!is.null(neighbor) && move_weights[selected_class] > 0) {
    log_ratio <-
      log_tree_target(residual, neighbor$tree, sigma2, tau2) -
      log_tree_target(residual, current_tree, sigma2, tau2)
    # The reduced ring has one edge of each feasible class at a state, so the
    # forward and reverse proposal masses are equal and cancel here.
    if (log(stats::runif(1L)) < min(0, log_ratio)) {
      proposed_tree <- neighbor$tree
      accepted <- TRUE
      move_label <- neighbor$label
    }
  }

  mu_new <- draw_leaf_means(residual, proposed_tree, sigma2, tau2)
  list(
    tree = proposed_tree,
    mu = mu_new,
    prediction = tree_prediction(proposed_tree, mu_new),
    selected_class = selected_class,
    accepted = accepted,
    move_label = move_label
  )
}

make_initial_ensemble <- function(L) {
  mu1 <- true_mu + L * cancellation_direction
  mu2 <- -L * cancellation_direction
  z1 <- tree_prediction("A", mu1)
  z2 <- tree_prediction("A", mu2)
  stopifnot(max(abs(z1 + z2 - dat$f)) < 1e-12)
  list(
    tree1 = "A", mu1 = mu1, z1 = z1,
    tree2 = "A", mu2 = mu2, z2 = z2
  )
}

W_identity <- function(z1, z2) 1 + sum(z1^2) + sum(z2^2)

draw_one_sweep <- function(initial, sigma2, tau2, move_weights) {
  first <- update_tree_block(
    initial$tree1, initial$z2, sigma2, tau2, move_weights
  )
  second <- update_tree_block(
    initial$tree2, first$prediction, sigma2, tau2, move_weights
  )
  list(
    W_after = W_identity(first$prediction, second$prediction),
    first = first,
    second = second
  )
}

# ---------------------------------------------------------------------------
# 3. Structural spectral gap as omega_BD varies
# ---------------------------------------------------------------------------

structural_transition_matrix <- function(residual, sigma2, tau2, weights) {
  log_target <- vapply(
    tree_names,
    function(tree) log_tree_target(residual, tree, sigma2, tau2),
    numeric(1L)
  )
  target <- exp(log_target - max(log_target))
  target <- target / sum(target)
  names(target) <- tree_names

  P <- matrix(0, nrow = 6L, ncol = 6L,
              dimnames = list(tree_names, tree_names))
  for (tree in tree_names) {
    i <- match(tree, tree_names)
    for (move_class in names(weights)) {
      neighbor <- neighbor_for_move(tree, move_class)
      if (is.null(neighbor) || weights[move_class] == 0) next
      proposed <- neighbor$tree
      k <- match(proposed, tree_names)
      acceptance <- min(1, target[proposed] / target[tree])
      P[i, k] <- P[i, k] + weights[move_class] * acceptance
    }
    P[i, i] <- 1 - sum(P[i, -i])
  }
  list(P = P, target = target)
}

poincare_gap <- function(P) {
  eigenvalues <- sort(Re(eigen(P, only.values = TRUE)$values), decreasing = TRUE)
  max(0, 1 - eigenvalues[2L])
}

gap_results <- do.call(rbind, lapply(cfg$gap_bd_grid, function(weight_bd) {
  weights <- c(
    BD = weight_bd,
    Change = (1 - weight_bd) / 2,
    Swap = (1 - weight_bd) / 2
  )
  structural <- structural_transition_matrix(
    dat$y, sigma2 = 1, tau2 = cfg$tau^2, weights = weights
  )
  data.frame(
    omega_BD = weight_bd,
    omega_Change = weights["Change"],
    omega_Swap = weights["Swap"],
    spectral_gap = poincare_gap(structural$P)
  )
}))
row.names(gap_results) <- NULL

# ---------------------------------------------------------------------------
# 4. One-sweep drift under four moves and birth--death-only reference
# ---------------------------------------------------------------------------

kernel_weights <- list(
  four_move = cfg$four_move_weights,
  birth_death_only = c(BD = 1, Change = 0, Swap = 0)
)

set.seed(cfg$seed + 1L)
raw_list <- list()
summary_list <- list()
move_count_list <- list()
index <- 0L

for (kernel_name in names(kernel_weights)) {
  weights <- kernel_weights[[kernel_name]]
  for (sigma2 in cfg$sigma2_grid) {
    for (L in cfg$cancellation_grid) {
      index <- index + 1L
      initial <- make_initial_ensemble(L)
      W_before <- W_identity(initial$z1, initial$z2)
      W_after <- numeric(cfg$n_rep)
      accepted_labels <- character(0)

      for (b in seq_len(cfg$n_rep)) {
        sweep <- draw_one_sweep(initial, sigma2, cfg$tau^2, weights)
        W_after[b] <- sweep$W_after
        for (block in c("first", "second")) {
          update <- sweep[[block]]
          if (update$accepted) {
            accepted_labels <- c(accepted_labels, update$move_label)
          }
        }
      }

      mc_mean <- mean(W_after)
      mc_se <- stats::sd(W_after) / sqrt(cfg$n_rep)
      raw_list[[index]] <- data.frame(
        kernel = kernel_name,
        sigma2 = sigma2,
        cancellation_L = L,
        repetition = seq_len(cfg$n_rep),
        W_before = W_before,
        W_after = W_after
      )
      summary_list[[index]] <- data.frame(
        kernel = kernel_name,
        sigma2 = sigma2,
        cancellation_L = L,
        W_before = W_before,
        W_after_mc = mc_mean,
        mc_se = mc_se,
        mc_lower_95 = mc_mean - stats::qnorm(0.975) * mc_se,
        mc_upper_95 = mc_mean + stats::qnorm(0.975) * mc_se,
        contraction_ratio = mc_mean / W_before
      )

      count <- table(factor(
        accepted_labels,
        levels = c("Birth", "Death", "Change", "Swap")
      ))
      move_count_list[[index]] <- data.frame(
        kernel = kernel_name,
        sigma2 = sigma2,
        cancellation_L = L,
        move = names(count),
        accepted_count = as.integer(count)
      )
    }
  }
}

raw_results <- do.call(rbind, raw_list)
summary_results <- do.call(rbind, summary_list)
move_counts <- do.call(rbind, move_count_list)
row.names(raw_results) <- NULL
row.names(summary_results) <- NULL
row.names(move_counts) <- NULL

summary_results$Wbar_before <- (summary_results$W_before - 1) / (2 * cfg$n)
summary_results$Wbar_after <- (summary_results$W_after_mc - 1) / (2 * cfg$n)

drift_fits <- do.call(rbind, lapply(names(kernel_weights), function(kernel_name) {
  do.call(rbind, lapply(cfg$sigma2_grid, function(sigma2) {
    d <- summary_results[
      summary_results$kernel == kernel_name &
        summary_results$sigma2 == sigma2 &
        summary_results$cancellation_L >= 2,
    ]
    fit <- stats::lm(W_after_mc ~ W_before, data = d)
    data.frame(
      kernel = kernel_name,
      sigma2 = sigma2,
      high_energy_intercept = unname(stats::coef(fit)[1L]),
      high_energy_slope = unname(stats::coef(fit)[2L]),
      max_high_energy_ratio = max(d$contraction_ratio)
    )
  }))
}))
row.names(drift_fits) <- NULL

# A separate long structural audit at high conditional variance visits the ring
# broadly enough to confirm that all four directional move labels are active.
set.seed(cfg$seed + 2L)
audit_steps <- if (quick_run) 20000L else 80000L
audit_tree <- "A"
audit_counts <- setNames(integer(4L), c("Birth", "Death", "Change", "Swap"))
# Use a zero-signal residual only for this implementation audit.  The drift
# experiment above continues to use the known nonzero f and observed y.
audit_residual <- rep(0, cfg$n)
for (step in seq_len(audit_steps)) {
  selected_class <- sample(
    names(cfg$four_move_weights), 1L, prob = cfg$four_move_weights
  )
  neighbor <- neighbor_for_move(audit_tree, selected_class)
  if (is.null(neighbor)) next
  log_ratio <-
    log_tree_target(audit_residual, neighbor$tree, 4, cfg$tau^2) -
    log_tree_target(audit_residual, audit_tree, 4, cfg$tau^2)
  if (log(stats::runif(1L)) < min(0, log_ratio)) {
    audit_tree <- neighbor$tree
    audit_counts[neighbor$label] <- audit_counts[neighbor$label] + 1L
  }
}
audit_results <- data.frame(
  move = names(audit_counts),
  accepted_count = as.integer(audit_counts),
  audit_steps = audit_steps
)

# Numerical safeguards for the intended message.
stopifnot(
  gap_results$spectral_gap[gap_results$omega_BD == 0] < 1e-10,
  all(drift_fits$high_energy_slope < 1),
  all(audit_results$accepted_count > 0)
)

# ---------------------------------------------------------------------------
# 5. Save results
# ---------------------------------------------------------------------------

utils::write.csv(
  dat,
  file.path(output_dir, "assumption5_known_data.csv"),
  row.names = FALSE
)
utils::write.csv(
  edge_table,
  file.path(output_dir, "assumption5_six_tree_edges.csv"),
  row.names = FALSE
)
utils::write.csv(
  gap_results,
  file.path(output_dir, "assumption5_structural_gap.csv"),
  row.names = FALSE
)
utils::write.csv(
  summary_results,
  file.path(output_dir, "assumption5_drift_summary.csv"),
  row.names = FALSE
)
utils::write.csv(
  drift_fits,
  file.path(output_dir, "assumption5_high_energy_fits.csv"),
  row.names = FALSE
)
utils::write.csv(
  move_counts,
  file.path(output_dir, "assumption5_one_sweep_move_counts.csv"),
  row.names = FALSE
)
utils::write.csv(
  audit_results,
  file.path(output_dir, "assumption5_four_move_audit.csv"),
  row.names = FALSE
)
if (!quick_run) {
  utils::write.csv(
    raw_results,
    file.path(output_dir, "assumption5_one_sweep_draws.csv"),
    row.names = FALSE
  )
}

# ---------------------------------------------------------------------------
# 6. Three-panel figure
# ---------------------------------------------------------------------------

sigma_colours <- c("#D55E00", "#009E73", "#7A5195")
sigma_types <- c(17, 15, 18)
sigma_lines <- c(2, 3, 4)
sigma_labels <- as.expression(lapply(
  cfg$sigma2_grid,
  function(s) bquote(sigma^2 == .(s))
))

draw_assumption5_figure <- function() {
  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)
  graphics::par(
    mfrow = c(1, 3),
    mar = c(4.5, 4.7, 2.5, 0.8),
    oma = c(0.2, 0.2, 1.0, 0.2),
    mgp = c(2.8, 0.8, 0),
    las = 1,
    family = "serif",
    cex = 0.92
  )

  # (a) Structural role of a positive birth--death component in the six-tree
  # ring, with positive change and swap weights on the displayed grid.
  graphics::plot(
    gap_results$omega_BD, gap_results$spectral_gap,
    type = "b", pch = 16, lwd = 2, col = "#0072B2",
    xlab = expression("Birth-death weight  " * omega[BD]),
    ylab = "Conditional structural spectral gap",
    main = "(a) Six-tree structural kernel"
  )
  graphics::abline(v = cfg$four_move_weights["BD"],
                   lty = 2, lwd = 1.3, col = "grey45")
  graphics::legend(
    "topright",
    legend = c("Gap", expression("Drift experiment:  " * omega[BD] == 0.4)),
    col = c("#0072B2", "grey45"), pch = c(16, NA_integer_),
    lty = c(1, 2), lwd = c(2, 1.3), bty = "n", cex = 0.74
  )

  # (b) Four-move one-sweep drift for several conditional variances.
  d_four <- summary_results[summary_results$kernel == "four_move", ]
  plot_limit <- range(c(d_four$Wbar_before, d_four$Wbar_after))
  plot_limit <- c(0, plot_limit[2L] * 1.04)
  graphics::plot(
    NA_real_, NA_real_, xlim = plot_limit, ylim = plot_limit,
    xlab = expression(paste("Before sweep:  ", (W[I] - 1)/(2*n))),
    ylab = expression(paste("After sweep:  ", (E(W[I]^minute) - 1)/(2*n))),
    main = "(b) Four-move one-sweep drift",
    xaxs = "i", yaxs = "i"
  )
  graphics::abline(a = 0, b = 1, lty = 3, lwd = 1.3, col = "grey55")
  for (j in seq_along(cfg$sigma2_grid)) {
    d <- d_four[d_four$sigma2 == cfg$sigma2_grid[j], ]
    graphics::lines(
      d$Wbar_before, d$Wbar_after,
      col = sigma_colours[j], lty = sigma_lines[j], lwd = 2
    )
    graphics::points(
      d$Wbar_before, d$Wbar_after,
      col = sigma_colours[j], pch = sigma_types[j], cex = 0.8
    )
  }
  graphics::legend(
    "topleft", legend = c(sigma_labels, expression("No drift: " * y == x)),
    col = c(sigma_colours, "grey55"),
    pch = c(sigma_types, NA_integer_), lty = c(sigma_lines, 3),
    lwd = c(rep(2, 3), 1.3), bty = "n", cex = 0.73
  )

  # (c) High-energy slopes: four-move kernel versus BD-only reference.
  four_fit <- drift_fits[drift_fits$kernel == "four_move", ]
  bd_fit <- drift_fits[drift_fits$kernel == "birth_death_only", ]
  slope_range <- range(c(four_fit$high_energy_slope, bd_fit$high_energy_slope, 1))
  graphics::plot(
    cfg$sigma2_grid, four_fit$high_energy_slope,
    type = "b", pch = 16, lwd = 2, col = "#2474A6",
    ylim = c(max(0, slope_range[1L] - 0.05), 1.02),
    xlab = expression("Conditional variance  " * sigma^2),
    ylab = "High-energy affine slope",
    main = "(c) Empirical contraction slopes"
  )
  graphics::lines(
    cfg$sigma2_grid, bd_fit$high_energy_slope,
    type = "b", pch = 1, lty = 2, lwd = 1.7, col = "#B44A3F"
  )
  graphics::abline(h = 1, lty = 3, lwd = 1.3, col = "grey55")
  graphics::legend(
    "topright",
    legend = c("Four-move kernel", "Birth-death-only reference",
               "Unit slope"),
    col = c("#2474A6", "#B44A3F", "grey55"),
    pch = c(16, 1, NA_integer_), lty = c(1, 2, 3),
    lwd = c(2, 1.7, 1.3), bty = "n", cex = 0.72
  )

  graphics::mtext(
    "Finite four-move BART sweep: structural connectivity and energy drift",
    side = 3, outer = TRUE, line = -0.15, cex = 0.98
  )
}

grDevices::png(
  file.path(output_dir, "assumption5_four_move_drift.png"),
  width = 2700, height = 950, res = 180
)
draw_assumption5_figure()
grDevices::dev.off()

grDevices::pdf(
  file.path(output_dir, "assumption5_four_move_drift.pdf"),
  width = 14.2, height = 5.0, useDingbats = FALSE
)
draw_assumption5_figure()
grDevices::dev.off()

cat("\nAssumption 5 numerical illustration completed.\n")
cat("Monte Carlo repetitions per state:", cfg$n_rep, "\n")
cat("Four-move weights:",
    paste(names(cfg$four_move_weights), cfg$four_move_weights,
          sep = "=", collapse = ", "), "\n\n")
cat("High-energy drift fits:\n")
print(drift_fits, row.names = FALSE, digits = 4)
cat("\nAccepted-move audit (sigma^2 = 4):\n")
print(audit_results, row.names = FALSE)
cat("\nOutputs:", normalizePath(output_dir), "\n")
