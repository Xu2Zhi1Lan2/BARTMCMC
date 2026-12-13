ptd_unique <- metrics[metrics$component == "PTD", , drop = FALSE]
ptd_unique$group <- ifelse(
  ptd_unique$model == "Probit BART",
  "Probit",
  paste0("Gaussian, sigma = ", format(ptd_unique$sigma, nsmall = 2))
)
group_order <- c(
  "Gaussian, sigma = 0.15",
  "Gaussian, sigma = 0.30",
  "Gaussian, sigma = 0.60",
  "Probit"
)
ptd_unique$group <- factor(ptd_unique$group, levels = group_order)

safe_quantile <- function(x, probability) {
  unname(stats::quantile(x, probability, na.rm = TRUE))
}

diagnostic_summary <- do.call(rbind, lapply(
  split(ptd_unique, interaction(ptd_unique$group, ptd_unique$n, drop = TRUE)),
  function(d) {
    reached_105 <- !is.na(d$time_to_Rhat_1_05)
    reached_101 <- !is.na(d$time_to_Rhat_1_01)
    data.frame(
      group = as.character(d$group[1L]),
      model = d$model[1L],
      sigma = d$sigma[1L],
      n = d$n[1L],
      replicates = nrow(d),
      IAT_median = median(d$IAT_max, na.rm = TRUE),
      IAT_q25 = safe_quantile(d$IAT_max, 0.25),
      IAT_q75 = safe_quantile(d$IAT_max, 0.75),
      Rhat_median = median(d$Rhat, na.rm = TRUE),
      Rhat_q95 = safe_quantile(d$Rhat, 0.95),
      Rhat_above_1_05 = mean(d$Rhat > 1.05, na.rm = TRUE),
      time_Rhat_1_05_median = if (any(reached_105)) {
        median(d$time_to_Rhat_1_05[reached_105])
      } else NA_real_,
      time_Rhat_1_05_not_reached = mean(!reached_105),
      time_Rhat_1_01_median = if (any(reached_101)) {
        median(d$time_to_Rhat_1_01[reached_101])
      } else NA_real_,
      time_Rhat_1_01_not_reached = mean(!reached_101),
      Geweke_above_2 = mean(d$Geweke_abs_max > 2, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  }
))
diagnostic_summary <- diagnostic_summary[
  order(match(diagnostic_summary$group, group_order), diagnostic_summary$n),
  ,
  drop = FALSE
]
row.names(diagnostic_summary) <- NULL

# Two complementary estimates are saved:
# 1. slope fitted to the four across-replicate median IAT values;
# 2. distribution of slopes fitted separately within each replicate.
median_slopes <- do.call(rbind, lapply(
  split(ptd_unique, ptd_unique$group),
  function(d) {
    medians <- aggregate(IAT_max ~ n, d, median)
    fit <- lm(log(IAT_max) ~ log(n), data = medians)
    data.frame(
      group = as.character(d$group[1L]),
      kappa_median_curve = unname(coef(fit)[2L]),
      median_curve_R2 = summary(fit)$r.squared,
      stringsAsFactors = FALSE
    )
  }
))

replicate_slopes <- do.call(rbind, lapply(
  split(
    ptd_unique,
    interaction(ptd_unique$group, ptd_unique$replicate_id, drop = TRUE)
  ),
  function(d) {
    fit <- lm(log(IAT_max) ~ log(n), data = d)
    data.frame(
      group = as.character(d$group[1L]),
      replicate_id = d$replicate_id[1L],
      kappa = unname(coef(fit)[2L]),
      R2 = summary(fit)$r.squared,
      stringsAsFactors = FALSE
    )
  }
))

slope_distribution <- do.call(rbind, lapply(
  split(replicate_slopes, replicate_slopes$group),
  function(d) {
    data.frame(
      group = d$group[1L],
      kappa_replicate_mean = mean(d$kappa),
      kappa_replicate_median = median(d$kappa),
      kappa_q025 = safe_quantile(d$kappa, 0.025),
      kappa_q975 = safe_quantile(d$kappa, 0.975),
      replicate_R2_median = median(d$R2),
      stringsAsFactors = FALSE
    )
  }
))
scaling_summary <- merge(median_slopes, slope_distribution, by = "group")
scaling_summary <- scaling_summary[
  match(group_order, scaling_summary$group),
  ,
  drop = FALSE
]
row.names(scaling_summary) <- NULL

write.csv(
  diagnostic_summary,
  file.path(output_dir, "table_S1.csv"),
  row.names = FALSE
)
write.csv(
  replicate_slopes,
  file.path(output_dir, "ptd_replicate_slopes.csv"),
  row.names = FALSE
)
write.csv(
  scaling_summary,
  file.path(output_dir, "ptd_scaling_summary.csv"),
  row.names = FALSE
)

theme_paper <- function() {
  ggplot2::theme_classic(base_size = 10, base_family = "serif") +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        face = "plain", size = 10, hjust = 0
      ),
      axis.title = ggplot2::element_text(size = 9),
      axis.text = ggplot2::element_text(size = 8, colour = "black"),
      legend.title = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(size = 8),
      legend.key.width = grid::unit(1.2, "cm"),
      plot.margin = ggplot2::margin(5, 7, 5, 5)
    )
}

example_setting <- list(n = 1000L, sigma = 0.30)
burn <- 1000L
to_trace_long <- function(draws, model_label) {
  data.frame(
    iteration = rep(seq_len(nrow(draws)), times = ncol(draws)),
    chain = factor(rep(seq_len(ncol(draws)), each = nrow(draws))),
    PTD = as.vector(draws),
    model = model_label
  )
}
trace_gaussian <- to_trace_long(
  example_chains$gaussian_ptd,
  "Gaussian BART"
)
trace_probit <- to_trace_long(
  example_chains$probit_ptd,
  "Probit BART"
)

chain_greys <- c("1" = "black", "2" = "grey30", "3" = "grey55", "4" = "grey72")
chain_linetypes <- c("1" = "solid", "2" = "dashed", "3" = "dotdash", "4" = "longdash")

p_trace_g <- ggplot2::ggplot(
  trace_gaussian,
  ggplot2::aes(iteration, PTD, group = chain, colour = chain, linetype = chain)
) +
  ggplot2::geom_line(linewidth = 0.28, alpha = 0.78) +
  ggplot2::geom_vline(xintercept = burn, linewidth = 0.35, linetype = "dotted") +
  ggplot2::scale_colour_manual(values = chain_greys) +
  ggplot2::scale_linetype_manual(values = chain_linetypes) +
  ggplot2::labs(
    title = "(a) Gaussian BART: PTD trace",
    x = "MCMC iteration",
    y = "Posterior tree deviance"
  ) +
  theme_paper() +
  ggplot2::theme(
    legend.position = "inside",
    legend.position.inside = c(0.85, 0.78)
  )

p_trace_p <- ggplot2::ggplot(
  trace_probit,
  ggplot2::aes(iteration, PTD, group = chain, colour = chain, linetype = chain)
) +
  ggplot2::geom_line(linewidth = 0.28, alpha = 0.78) +
  ggplot2::geom_vline(xintercept = burn, linewidth = 0.35, linetype = "dotted") +
  ggplot2::scale_colour_manual(values = chain_greys) +
  ggplot2::scale_linetype_manual(values = chain_linetypes) +
  ggplot2::labs(
    title = "(b) Probit BART: PTD trace",
    x = "MCMC iteration",
    y = "Posterior tree deviance"
  ) +
  theme_paper() +
  ggplot2::theme(legend.position = "none")

acf_long <- function(draws, model_label, lag_max = 100L) {
  rows <- lapply(seq_len(ncol(draws)), function(chain) {
    values <- as.numeric(stats::acf(
      draws[(burn + 1L):nrow(draws), chain],
      plot = FALSE,
      lag.max = lag_max
    )$acf)
    data.frame(
      lag = 0:lag_max,
      acf = values,
      chain = chain,
      model = model_label
    )
  })
  do.call(rbind, rows)
}
acf_all <- rbind(
  acf_long(example_chains$gaussian_ptd, "Gaussian BART"),
  acf_long(example_chains$probit_ptd, "Probit BART")
)
acf_summary <- do.call(rbind, lapply(
  split(acf_all, interaction(acf_all$model, acf_all$lag, drop = TRUE)),
  function(d) {
    data.frame(
      model = d$model[1L],
      lag = d$lag[1L],
      mean = mean(d$acf),
      minimum = min(d$acf),
      maximum = max(d$acf)
    )
  }
))

p_acf <- ggplot2::ggplot(
  acf_summary,
  ggplot2::aes(lag, mean, linetype = model)
) +
  ggplot2::geom_ribbon(
    ggplot2::aes(ymin = minimum, ymax = maximum, fill = model),
    alpha = 0.17,
    colour = NA
  ) +
  ggplot2::geom_line(colour = "black", linewidth = 0.55) +
  ggplot2::geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey55") +
  ggplot2::scale_linetype_manual(values = c("solid", "dashed")) +
  ggplot2::scale_fill_manual(values = c("grey45", "grey80")) +
  ggplot2::labs(
    title = "(c) PTD autocorrelation after burn-in",
    x = "Lag",
    y = "Autocorrelation"
  ) +
  theme_paper() +
  ggplot2::theme(
    legend.position = "inside",
    legend.position.inside = c(0.71, 0.77)
  )

heatmap_data <- diagnostic_summary
heatmap_data$group <- factor(heatmap_data$group, levels = rev(group_order))
heatmap_data$label <- sprintf(
  "%.0f%%\n%.1f",
  100 * heatmap_data$Rhat_above_1_05,
  heatmap_data$IAT_median
)
p_heatmap <- ggplot2::ggplot(
  heatmap_data,
  ggplot2::aes(factor(n), group, fill = Rhat_above_1_05)
) +
  ggplot2::geom_tile(colour = "grey35", linewidth = 0.25) +
  ggplot2::scale_y_discrete(labels = function(x) as.expression(lapply(x, function(z) {
    if (z == "Probit") quote(plain(Probit)) else
      bquote(plain("Gaussian, ") * sigma[plain(true)] == .(sub("Gaussian, sigma = ", "", z, fixed = TRUE)))
  }))) +
  ggplot2::geom_text(
    ggplot2::aes(label = label),
    size = 2.6,
    family = "serif",
    colour = "black"
  ) +
  ggplot2::scale_fill_gradient(
    low = "white",
    high = "grey55",
    limits = c(0, 1),
    breaks = c(0, 0.5, 1),
    labels = c("0", "0.5", "1")
  ) +
  ggplot2::labs(
    title = "(d) Across-replicate PTD diagnostics",
    x = "Sample size",
    y = NULL,
    fill = expression(Pr(hat(R) > 1.05))
  ) +
  theme_paper() +
  ggplot2::theme(
    legend.position = "right",
    axis.line = ggplot2::element_blank(),
    axis.ticks = ggplot2::element_blank()
  )

figure1 <- gridExtra::arrangeGrob(
  p_trace_g,
  p_trace_p,
  p_acf,
  p_heatmap,
  ncol = 2,
  top = grid::textGrob(
    bquote(plain("PTD diagnostics (illustrative traces: n = ") *
      .(example_setting$n) * plain(", Gaussian ") * sigma[plain(true)] ==
      .(formatC(example_setting$sigma, format = "f", digits = 2)) * plain(")")),
    gp = grid::gpar(fontfamily = "serif", fontsize = 11)
  )
)
ggplot2::ggsave(
  file.path(output_dir, "figure1_ptd_diagnostics.pdf"),
  figure1,
  width = 7.2,
  height = 7.0,
  device = grDevices::cairo_pdf
)
ggplot2::ggsave(
  file.path(output_dir, "figure1_ptd_diagnostics.png"),
  figure1,
  width = 7.2,
  height = 7.0,
  dpi = 300,
  bg = "white"
)
