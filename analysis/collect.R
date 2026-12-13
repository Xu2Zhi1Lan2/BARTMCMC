# Extract the inputs to Figures 1 and 2 and Tables S1 and S2 from full fits.
collect_results <- function(directory) {
  files <- file.path(directory, sprintf("bart_mixing_full_rep%03d.rds", 1:100))
  missing <- files[!file.exists(files)]
  if (length(missing)) stop("Missing replicate file: ", missing[1L])

  columns <- c("replicate_id", "model", "component", "n", "sigma",
               "Rhat", "IAT_max", "time_to_Rhat_1_05", "time_to_Rhat_1_01",
               "Geweke_abs_max")
  rows <- vector("list", length(files))
  for (i in seq_along(files)) {
    fit <- readRDS(files[i])
    stopifnot(fit$complete, fit$replicate_id == i, fit$mode == "full",
              identical(fit$config$change_kernel, "mh-v1"),
              fit$config$ntree == 50L, fit$config$burn == 1000L,
              fit$config$keep == 2000L, fit$config$nchain == 4L,
              length(fit$all_results) == 12L,
              all(vapply(fit$all_results, function(z) isTRUE(z$success), logical(1))))
    rows[[i]] <- fit$metrics[, columns]
    if (i == 1L) {
      index <- which(fit$setting_grid$n == 1000L & fit$setting_grid$sigma == 0.30)
      chains <- fit$all_results[[index]]$example_chains[c("gaussian_ptd", "probit_ptd")]
      stopifnot(length(chains) == 2L, all(vapply(chains, function(z) {
        identical(dim(z), c(3000L, 4L)) && all(is.finite(z))
      }, logical(1))))
    }
  }
  metrics <- do.call(rbind, rows)
  # One probit fit per replicate and n is shared by the three Gaussian pairings.
  key <- c("replicate_id", "model", "n", "sigma", "component")
  metrics <- metrics[!duplicated(metrics[key]), ]
  rownames(metrics) <- NULL
  stopifnot(nrow(metrics) == 22400L, all(is.finite(metrics$Rhat)),
            all(is.finite(metrics$IAT_max)))
  list(metrics = metrics, chains = chains)
}
