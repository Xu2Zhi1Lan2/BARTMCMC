# Run with Rscript from the root of this repository.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L || (length(args) && args[1L] != "--from-fits")) {
  stop("Usage: Rscript reproduce.R [--from-fits]")
}
for (pkg in c("ggplot2", "gridExtra")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Install the R package ", pkg)
}
if (length(args)) {
  source("analysis/collect.R")
  inputs <- collect_results("simulation/results/mh-v1/full")
  output_dir <- "outputs/from-fits"
} else {
  inputs <- readRDS("data/paper_inputs.rds")
  output_dir <- "outputs/paper"
}
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
metrics <- inputs$metrics
example_chains <- inputs$chains
source("analysis/ptd.R")
source("analysis/projections.R")
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
message("Figures, tables and session information written to ", output_dir)
