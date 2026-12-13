rm(list = ls())
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) stop("Usage: Rscript run_replicate.R replicate_id")

replicate_id <- suppressWarnings(as.integer(args[1L]))
if (is.na(replicate_id) || replicate_id < 1L) {
  stop("replicate_id must be a positive integer.")
}

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
study_dir <- if (length(script_arg) == 1L) {
  dirname(normalizePath(sub("^--file=", "", script_arg)))
} else normalizePath(getwd())
setwd(study_dir)

local_library <- normalizePath(
  file.path(study_dir, "Rlib"),
  winslash = "/",
  mustWork = TRUE
)

.libPaths(c(local_library, .libPaths()))

if ("dbarts" %in% loadedNamespaces()) {
  stop("dbarts was loaded before the project library was configured.")
}

library(dbarts, lib.loc = local_library)

loaded_dbarts <- normalizePath(
  find.package("dbarts"),
  winslash = "/",
  mustWork = TRUE
)

expected_dbarts <- normalizePath(
  file.path(local_library, "dbarts"),
  winslash = "/",
  mustWork = TRUE
)

cat("Using dbarts from: ", loaded_dbarts, "\n")

if (!identical(loaded_dbarts, expected_dbarts)) {
  stop(
    "Wrong dbarts installation loaded.\n",
    "Expected: ", expected_dbarts, "\n",
    "Actual:   ", loaded_dbarts
  )
}

source("config.R")
source("DGP.R")
source("diagnostics.R")

config <- get_simulation_config()
desc <- read.dcf(file.path(local_library, "dbarts", "DESCRIPTION"),
                 fields = "Config/BARTMCMC/Change")
config$change_kernel <- unname(desc[1L, 1L])
if (!identical(config$change_kernel, "mh-v1")) {
  stop("Rebuild the four-move sampler with Rscript --vanilla sampler/install.R")
}
setting_grid <- make_setting_grid(config)
results_dir <- file.path(study_dir, "results", config$change_kernel, config$mode)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

final_file <- file.path(
  results_dir, sprintf("bart_mixing_%s_rep%03d.rds", config$mode, replicate_id)
)
checkpoint_file <- file.path(
  results_dir, sprintf("checkpoint_%s_rep%03d.rds", config$mode, replicate_id)
)
if (file.exists(final_file)) {
  cat("Final result already exists; nothing to do:\n", final_file, "\n")
  quit(save = "no", status = 0L)
}

atomic_save_rds <- function(object, path) {
  temporary <- paste0(path, ".tmp_", Sys.getpid())
  saveRDS(object, temporary, compress = "xz")
  if (!file.rename(temporary, path)) stop("Could not move temporary result to ", path)
}

base_seed <- config$base_seed + replicate_id * 100000L
all_results <- vector("list", nrow(setting_grid))
all_metrics <- list()
metric_index <- 0L
first_setting <- 1L
start_total <- Sys.time()

if (file.exists(checkpoint_file)) {
  checkpoint <- tryCatch(readRDS(checkpoint_file), error = function(e) NULL)
  compatible <- !is.null(checkpoint) &&
    identical(checkpoint$study_name, config$study_name) &&
    identical(checkpoint$config, config) &&
    identical(checkpoint$replicate_id, replicate_id)
  if (compatible) {
    all_results <- checkpoint$all_results
    if (!is.null(checkpoint$metrics) && nrow(checkpoint$metrics) > 0L) {
      all_metrics <- lapply(
        seq_len(nrow(checkpoint$metrics)),
        function(j) checkpoint$metrics[j, , drop = FALSE]
      )
      metric_index <- length(all_metrics)
    }
    first_setting <- checkpoint$completed_settings + 1L
    cat(sprintf(
      "Resuming checkpoint after setting %d; next setting is %d.\n",
      checkpoint$completed_settings, first_setting
    ))
  } else {
    warning("Ignoring an incompatible or unreadable checkpoint: ", checkpoint_file)
  }
}

cat(strrep("=", 78), "\n", sep = "")
cat(sprintf("%s | mode=%s | replicate=%d\n",
            config$study_name, config$mode, replicate_id))
cat(strrep("=", 78), "\n", sep = "")
print(setting_grid)

# Probit does not depend on Gaussian sigma. Fit it once per n and reuse its
# diagnostics for all paired sigma settings.
probit_cache <- new.env(parent = emptyenv())

remaining_settings <- if (first_setting <= nrow(setting_grid)) {
  seq.int(first_setting, nrow(setting_grid))
} else integer(0)

for (setting_row in remaining_settings) {
  setting <- setting_grid[setting_row, ]
  n <- setting$n
  sigma <- setting$sigma
  setting_id <- setting$setting_id
  dgp_seed <- base_seed + match(n, config$n_grid) * 1000L

  cat("\n", strrep("-", 78), "\n", sep = "")
  cat(sprintf("Replicate %d | setting %d/%d | n=%d | sigma=%.2f\n",
              replicate_id, setting_id, nrow(setting_grid), n, sigma))

  start_setting <- Sys.time()
  all_results[[setting_id]] <- tryCatch({
    data <- generate_paired_bart_data(n, config$sigma_grid, dgp_seed)
    projections <- make_common_projections(
      data$f, config$n_projections, dgp_seed + 500L
    )

    sigma_index <- match(sigma, config$sigma_grid)
    gaussian_seed <- base_seed + setting_id * 100L + 1L
    cat("[1/3] Gaussian BART\n")
    gaussian_time <- system.time({
      gaussian_fit <- dbarts::bart(
        data$x, data$y_gaussian[[sigma_index]],
        ntree = config$ntree, nskip = 0L,
        ndpost = config$total_iterations,
        nchain = config$nchain, nthread = config$nthread,
        combinechains = FALSE, keeptrainfits = TRUE,
        verbose = FALSE, seed = gaussian_seed
      )
    })[["elapsed"]]
    gaussian_yhat <- extract_yhat(
      gaussian_fit, config$nchain, config$total_iterations, n
    )
    gaussian_projection <- project_yhat(gaussian_yhat, projections)

    local_metrics <- list()
    local_index <- 0L
    add_local <- function(row) {
      local_index <<- local_index + 1L
      local_metrics[[local_index]] <<- row
    }
    for (j in seq_len(dim(gaussian_projection)[3L])) {
      add_local(diagnostic_row(
        gaussian_projection[, , j], config$burn, gaussian_time,
        "Gaussian BART", dimnames(gaussian_projection)[[3L]][j],
        replicate_id, setting_id, n, sigma, config
      ))
    }
    add_local(diagnostic_row(
      as_iteration_by_chain(gaussian_fit$ptd, config$nchain, "Gaussian PTD"),
      config$burn, gaussian_time, "Gaussian BART", "PTD",
      replicate_id, setting_id, n, sigma, config
    ))
    add_local(diagnostic_row(
      as_iteration_by_chain(gaussian_fit$sigma, config$nchain, "sigma"),
      config$burn, gaussian_time, "Gaussian BART", "sigma",
      replicate_id, setting_id, n, sigma, config
    ))

    cache_key <- as.character(n)
    if (!exists(cache_key, envir = probit_cache, inherits = FALSE)) {
      cat("[2/3] Probit BART (new fit for this n)\n")
      probit_seed <- base_seed + match(n, config$n_grid) * 1000L + 2L
      probit_time <- system.time({
        probit_fit <- dbarts::bart(
          data$x, data$y_probit,
          ntree = config$ntree, nskip = 0L,
          ndpost = config$total_iterations,
          nchain = config$nchain, nthread = config$nthread,
          combinechains = FALSE, keeptrainfits = TRUE,
          verbose = FALSE, seed = probit_seed
        )
      })[["elapsed"]]
      probit_yhat <- extract_yhat(
        probit_fit, config$nchain, config$total_iterations, n
      )
      probit_projection <- project_yhat(probit_yhat, projections)
      probit_deviance <- compute_probit_deviance(probit_yhat, data$y_probit)
      assign(cache_key, list(
        elapsed = probit_time,
        projection = probit_projection,
        ptd = as_iteration_by_chain(
          probit_fit$ptd, config$nchain, "Probit PTD"
        ),
        deviance = probit_deviance,
        example_yhat = if (n == config$save_example_n) {
          probit_projection[, , "f_signal"]
        } else NULL
      ), envir = probit_cache)
      rm(probit_fit, probit_yhat, probit_projection, probit_deviance)
      gc()
    } else {
      cat("[2/3] Probit BART (reusing fit shared across sigma settings)\n")
    }

    probit <- get(cache_key, envir = probit_cache, inherits = FALSE)
    for (j in seq_len(dim(probit$projection)[3L])) {
      add_local(diagnostic_row(
        probit$projection[, , j], config$burn, probit$elapsed,
        "Probit BART", dimnames(probit$projection)[[3L]][j],
        replicate_id, setting_id, n, sigma, config
      ))
    }
    add_local(diagnostic_row(
      probit$ptd, config$burn, probit$elapsed, "Probit BART", "PTD",
      replicate_id, setting_id, n, sigma, config
    ))
    add_local(diagnostic_row(
      probit$deviance, config$burn, probit$elapsed,
      "Probit BART", "probit_deviance",
      replicate_id, setting_id, n, sigma, config
    ))

    setting_metrics <- do.call(rbind, local_metrics)
    for (j in seq_len(nrow(setting_metrics))) {
      metric_index <- metric_index + 1L
      all_metrics[[metric_index]] <- setting_metrics[j, , drop = FALSE]
    }

    cat("[3/3] Saving setting result\n")
    example <- NULL
    if (n == config$save_example_n &&
        abs(sigma - config$save_example_sigma) < 1e-12) {
      example <- list(
        gaussian_f_signal = gaussian_projection[, , "f_signal"],
        probit_f_signal = probit$example_yhat,
        gaussian_sigma = as_iteration_by_chain(
          gaussian_fit$sigma, config$nchain, "sigma"
        ),
        gaussian_ptd = as_iteration_by_chain(
          gaussian_fit$ptd, config$nchain, "Gaussian PTD"
        ),
        probit_ptd = probit$ptd
      )
    }

    result <- list(
      replicate_id = replicate_id,
      setting = setting,
      seeds = list(dgp = dgp_seed, gaussian_mcmc = gaussian_seed),
      metrics = setting_metrics,
      elapsed = list(gaussian = gaussian_time, probit = probit$elapsed),
      example_chains = example,
      success = TRUE
    )
    rm(gaussian_fit, gaussian_yhat, gaussian_projection, local_metrics)
    gc()
    result
  }, error = function(e) {
    stop("Replicate ", replicate_id, ", setting ", setting_id, ": ", conditionMessage(e), call. = FALSE)
  })

  checkpoint <- list(
    study_name = config$study_name,
    mode = config$mode,
    replicate_id = replicate_id,
    config = config,
    setting_grid = setting_grid,
    all_results = all_results,
    metrics = if (length(all_metrics)) do.call(rbind, all_metrics) else NULL,
    completed_settings = setting_id,
    complete = FALSE
  )
  atomic_save_rds(checkpoint, checkpoint_file)
  cat(sprintf("Setting elapsed: %.2f minutes\n",
              as.numeric(difftime(Sys.time(), start_setting, units = "mins"))))
}

final_result <- list(
  study_name = config$study_name,
  mode = config$mode,
  replicate_id = replicate_id,
  config = config,
  setting_grid = setting_grid,
  all_results = all_results,
  metrics = if (length(all_metrics)) do.call(rbind, all_metrics) else NULL,
  elapsed_hours = as.numeric(difftime(Sys.time(), start_total, units = "hours")),
  complete = TRUE,
  completed_at = Sys.time()
)
atomic_save_rds(final_result, final_file)
if (file.exists(checkpoint_file)) unlink(checkpoint_file)

cat("\n", strrep("=", 78), "\n", sep = "")
cat("Saved: ", final_file, "\n", sep = "")
cat(sprintf("Total elapsed: %.2f hours\n", final_result$elapsed_hours))
cat(sprintf("Successful settings: %d/%d\n",
            sum(vapply(all_results, function(x) isTRUE(x$success), logical(1))),
            nrow(setting_grid)))
cat(strrep("=", 78), "\n", sep = "")
