metrics$group <- ifelse(
  metrics$model == "Probit BART",
  "Probit",
  paste0("Gaussian, sigma = ", format(metrics$sigma, nsmall = 2))
)
group_order <- c(
  "Gaussian, sigma = 0.15",
  "Gaussian, sigma = 0.30",
  "Gaussian, sigma = 0.60",
  "Probit"
)
group_short <- c(
  "atop(plain(Gaussian), sigma[plain(true)] == 0.15)",
  "atop(plain(Gaussian), sigma[plain(true)] == 0.30)",
  "atop(plain(Gaussian), sigma[plain(true)] == 0.60)",
  "Probit"
)

direct_components <- c("PTD", "f_signal", "f_mean", "sigma", "probit_deviance")
direct <- metrics[metrics$component %in% direct_components, , drop = FALSE]
direct$diagnostic <- c(
  PTD = "PTD",
  f_signal = "Oracle signal",
  f_mean = "Mean",
  sigma = "Scale/deviance",
  probit_deviance = "Scale/deviance"
)[direct$component]
direct <- direct[, c("replicate_id", "model", "group", "n", "sigma",
                     "diagnostic", "IAT_max", "Rhat")]

# Maximize IAT and R-hat separately over the ten directions in each data set.
random <- metrics[grepl("^f_random_", metrics$component), , drop = FALSE]
random_split <- split(
  random,
  interaction(random$group, random$n, random$replicate_id, drop = TRUE)
)
random_max <- do.call(rbind, lapply(random_split, function(d) {
  data.frame(
    replicate_id = d$replicate_id[1L],
    model = d$model[1L],
    group = as.character(d$group[1L]),
    n = d$n[1L],
    sigma = d$sigma[1L],
    diagnostic = "Random max",
    IAT_max = max(d$IAT_max, na.rm = TRUE),
    Rhat = max(d$Rhat, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}))

analysis_data <- rbind(direct, random_max)
diagnostic_order <- c("PTD", "Oracle signal", "Mean", "Random max",
                      "Scale/deviance")

bootstrap_interval <- function(x, statistic = c("median", "mean"),
                               repetitions = 5000L, seed = 1L) {
  statistic <- match.arg(statistic)
  x <- x[is.finite(x)]
  set.seed(seed)
  boot <- replicate(repetitions, {
    sample_x <- sample(x, length(x), replace = TRUE)
    if (statistic == "median") median(sample_x) else mean(sample_x)
  })
  unname(quantile(boot, c(0.025, 0.975), names = FALSE))
}

# Fix group order across locales because the bootstrap seeds use split indices.
analysis_data$group <- factor(analysis_data$group, levels = group_order)
analysis_data$diagnostic <- factor(analysis_data$diagnostic,
  levels = c("Mean", "Oracle signal", "PTD", "Random max", "Scale/deviance"))
random$group <- factor(random$group, levels = group_order)
summary_split <- split(
  analysis_data,
  interaction(analysis_data$group, analysis_data$n,
              analysis_data$diagnostic, drop = TRUE)
)
summary_rows <- lapply(seq_along(summary_split), function(i) {
  d <- summary_split[[i]]
  rhat_indicator <- as.numeric(d$Rhat > 1.05)
  iat_ci <- bootstrap_interval(d$IAT_max, "median", seed = 51000L + i)
  observed <- rhat_indicator[is.finite(rhat_indicator)]
  m <- length(observed)
  stopifnot(m == 100L)
  count <- sum(observed)
  proportion <- count / m
  z <- qnorm(0.975)
  denominator <- 1 + z^2 / m
  mid <- (proportion + z^2 / (2 * m)) / denominator
  half <- z * sqrt(proportion * (1 - proportion) / m + z^2 / (4 * m^2)) / denominator
  rhat_ci <- c(if (count == 0L) 0 else mid - half,
               if (count == m) 1 else mid + half)
  data.frame(
    group = as.character(d$group[1L]),
    model = d$model[1L],
    sigma = d$sigma[1L],
    n = d$n[1L],
    diagnostic = as.character(d$diagnostic[1L]),
    replicates = nrow(d),
    IAT_median = median(d$IAT_max, na.rm = TRUE),
    IAT_boot_lower = iat_ci[1L],
    IAT_boot_upper = iat_ci[2L],
    Rhat_above_1_05 = mean(rhat_indicator),
    Rhat_wilson_lower = rhat_ci[1L],
    Rhat_wilson_upper = rhat_ci[2L],
    stringsAsFactors = FALSE
  )
})
functional_summary <- do.call(rbind, summary_rows)
functional_summary <- functional_summary[
  order(match(functional_summary$group, group_order),
        functional_summary$n,
        match(functional_summary$diagnostic, diagnostic_order)),
  , drop = FALSE
]
row.names(functional_summary) <- NULL
write.csv(functional_summary,
          file.path(output_dir, "functional_diagnostic_summary.csv"),
          row.names = FALSE)

# Resample complete replicates to preserve dependence among random directions.
pooled_split <- split(random, interaction(random$group, random$n, drop = TRUE))
pooled_rows <- lapply(seq_along(pooled_split), function(i) {
  d <- pooled_split[[i]]
  by_rep <- split(as.numeric(d$Rhat > 1.05), d$replicate_id)
  set.seed(71000L + i)
  ids <- names(by_rep)
  boot <- replicate(5000L, {
    sampled_ids <- sample(ids, length(ids), replace = TRUE)
    mean(unlist(by_rep[sampled_ids], use.names = FALSE))
  })
  data.frame(
    group = as.character(d$group[1L]),
    model = d$model[1L],
    sigma = d$sigma[1L],
    n = d$n[1L],
    replicates = length(by_rep),
    directions_per_replicate = 10L,
    replicate_direction_pairs = nrow(d),
    pooled_Rhat_above_1_05 = mean(d$Rhat > 1.05),
    cluster_boot_lower = unname(quantile(boot, 0.025)),
    cluster_boot_upper = unname(quantile(boot, 0.975)),
    stringsAsFactors = FALSE
  )
})
pooled_summary <- do.call(rbind, pooled_rows)
pooled_summary <- pooled_summary[
  order(match(pooled_summary$group, group_order), pooled_summary$n),
  , drop = FALSE
]
row.names(pooled_summary) <- NULL
write.csv(pooled_summary,
          file.path(output_dir, "random_direction_pooled_summary.csv"),
          row.names = FALSE)

theme_paper <- function() {
  ggplot2::theme_classic(base_size = 9, base_family = "serif") +
    ggplot2::theme(
      axis.title = ggplot2::element_text(size = 9),
      axis.text = ggplot2::element_text(size = 7.4, colour = "black"),
      strip.background = ggplot2::element_rect(fill = "grey92", colour = "grey35"),
      strip.text = ggplot2::element_text(size = 8),
      panel.spacing.x = grid::unit(0.13, "cm"),
      plot.margin = ggplot2::margin(4, 4, 3, 3)
    )
}

plot_data <- functional_summary[functional_summary$n == 1000, , drop = FALSE]
plot_data$group <- factor(plot_data$group, levels = group_order,
                          labels = group_short)
plot_data$diagnostic <- factor(plot_data$diagnostic, levels = diagnostic_order,
                               labels = c("PTD", "Oracle", "Mean",
                                          "Random\nmax", "Scale/\ndeviance"))

p_iat <- ggplot2::ggplot(plot_data, ggplot2::aes(diagnostic, IAT_median)) +
  ggplot2::geom_errorbar(
    ggplot2::aes(ymin = IAT_boot_lower, ymax = IAT_boot_upper),
    width = 0.16, linewidth = 0.38
  ) +
  ggplot2::geom_point(shape = 21, size = 2.0, stroke = 0.45, fill = "white") +
  ggplot2::scale_y_log10(breaks = c(1, 3, 10, 30, 100)) +
  ggplot2::facet_grid(. ~ group, labeller = ggplot2::label_parsed) +
  ggplot2::labs(
    title = "(a) Persistence differs across posterior summaries",
    x = NULL,
    y = "Median max-chain IAT (log scale)"
  ) +
  theme_paper()

p_rhat <- ggplot2::ggplot(plot_data,
                          ggplot2::aes(diagnostic, Rhat_above_1_05)) +
  ggplot2::geom_errorbar(
    ggplot2::aes(ymin = Rhat_wilson_lower, ymax = Rhat_wilson_upper),
    width = 0.16, linewidth = 0.38
  ) +
  ggplot2::geom_point(shape = 21, size = 2.0, stroke = 0.45, fill = "white") +
  ggplot2::scale_y_continuous(
    limits = c(0, 1), breaks = seq(0, 1, 0.25),
    labels = function(x) paste0(round(100 * x), "%"),
    expand = ggplot2::expansion(mult = c(0, 0.03))
  ) +
  ggplot2::facet_grid(. ~ group, labeller = ggplot2::label_parsed) +
  ggplot2::labs(
    title = "(b) Data sets exceeding the cross-chain threshold",
    x = NULL,
    y = expression(Pr(hat(R) > 1.05))
  ) +
  theme_paper()

figure <- gridExtra::arrangeGrob(p_iat, p_rhat, ncol = 1, heights = c(1, 1))
ggplot2::ggsave(
  file.path(output_dir, "figure2_functional_contrasts_wilson.pdf"),
  figure, width = 7.4, height = 5.5, device = grDevices::cairo_pdf
)
ggplot2::ggsave(
  file.path(output_dir, "figure2_functional_contrasts_wilson.png"),
  figure, width = 7.4, height = 5.5, dpi = 300, bg = "white"
)


# Table S2. Probabilities and interval limits are stored as fractions.
at_1000 <- functional_summary[functional_summary$n == 1000L, ]
table_s2 <- do.call(rbind, lapply(group_order, function(label) {
  d <- at_1000[at_1000$group == label, ]
  pooled <- pooled_summary[pooled_summary$group == label & pooled_summary$n == 1000L, ]
  stopifnot(identical(d$diagnostic, diagnostic_order), nrow(pooled) == 1L)
  oracle <- d[d$diagnostic == "Oracle signal", ]
  avg <- d[d$diagnostic == "Mean", ]
  worst <- d[d$diagnostic == "Random max", ]
  data.frame(
    model = oracle$model, sigma = oracle$sigma,
    oracle_IAT = oracle$IAT_median, oracle_exceed = oracle$Rhat_above_1_05,
    mean_IAT = avg$IAT_median, mean_exceed = avg$Rhat_above_1_05,
    random_IAT = worst$IAT_median, any_exceed = worst$Rhat_above_1_05,
    wilson_lower = worst$Rhat_wilson_lower, wilson_upper = worst$Rhat_wilson_upper,
    pooled_count = round(pooled$pooled_Rhat_above_1_05 * pooled$replicate_direction_pairs),
    pooled_total = pooled$replicate_direction_pairs,
    pooled_exceed = pooled$pooled_Rhat_above_1_05,
    cluster_lower = pooled$cluster_boot_lower, cluster_upper = pooled$cluster_boot_upper
  )
}))
write.csv(table_s2, file.path(output_dir, "table_S2.csv"), row.names = FALSE)
