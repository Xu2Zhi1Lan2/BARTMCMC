get_simulation_config <- function(mode = Sys.getenv("SIM_MODE", "full")) {
  mode <- match.arg(mode, c("local", "pilot", "full"))

  design <- switch(
    mode,
    local = list(
      n_grid = c(60L, 100L),
      sigma_grid = c(0.30),
      ntree = 10L, burn = 30L, keep = 70L, n_projections = 2L
    ),
    pilot = list(
      n_grid = c(100L, 250L, 500L),
      sigma_grid = c(0.15, 0.30, 0.60),
      ntree = 30L, burn = 300L, keep = 600L, n_projections = 5L
    ),
    full = list(
      n_grid = c(100L, 250L, 500L, 1000L),
      sigma_grid = c(0.15, 0.30, 0.60),
      ntree = 50L, burn = 1000L, keep = 2000L, n_projections = 10L
    )
  )

  list(
    study_name = "Gaussian_vs_probit_BART_mixing",
    mode = mode,
    n_grid = as.integer(design$n_grid),
    sigma_grid = as.numeric(design$sigma_grid),
    ntree = as.integer(design$ntree),
    burn = as.integer(design$burn),
    keep = as.integer(design$keep),
    total_iterations = as.integer(design$burn + design$keep),
    n_projections = as.integer(design$n_projections),
    nchain = 4L,
    nthread = 1L,
    base_seed = 27072026L,
    rhat_thresholds = c(1.05, 1.01),
    rhat_grid_size = 40L,
    save_example_n = max(design$n_grid),
    save_example_sigma = 0.30
  )
}

make_setting_grid <- function(config) {
  grid <- expand.grid(
    n = config$n_grid,
    sigma = config$sigma_grid,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  grid <- grid[order(grid$n, grid$sigma), , drop = FALSE]
  grid$setting_id <- seq_len(nrow(grid))
  grid[, c("setting_id", "n", "sigma")]
}
