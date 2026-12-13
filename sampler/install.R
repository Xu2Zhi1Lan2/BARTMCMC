
# Run from the repository root. Build from a fresh copy on every platform.
archive <- "sampler/dbarts_0.9-33.tar.gz"
overlay <- "sampler/modified"
stopifnot(file.exists(archive), dir.exists(overlay))
build <- tempfile("dbarts-build-")
dir.create(build)
untar(archive, exdir = build)
pkg <- file.path(build, "dbarts")
stopifnot(read.dcf(file.path(pkg, "DESCRIPTION"))[1, "Version"] == "0.9-33")
changes <- list.files(overlay, recursive = TRUE)
stopifnot(length(changes) == 12L, "src/dbarts/changeRule.cpp" %in% changes, all(file.exists(file.path(pkg, changes))))
for (path in changes) {
  if (!file.copy(file.path(overlay, path), file.path(pkg, path), overwrite = TRUE)) {
    stop("Could not install source change in ", path)
  }
}
# The CRAN checksum manifest refers to the upstream files.
stopifnot(file.remove(file.path(pkg, "MD5")))
cat("Config/BARTMCMC/Change: mh-v1\n", file = file.path(pkg, "DESCRIPTION"), append = TRUE)
lib <- "simulation/Rlib"
dir.create(lib, showWarnings = FALSE)
install.packages(pkg, lib = lib, repos = NULL, type = "source")
library(dbarts, lib.loc = lib)
desc <- read.dcf(file.path(lib, "dbarts", "DESCRIPTION"),
                 fields = "Config/BARTMCMC/Change")
stopifnot(identical(unname(desc[1L, 1L]), "mh-v1"))
set.seed(123)
x <- matrix(rnorm(80), 40, 2)
for (y in list(rnorm(40), rep(0:1, 20))) {
  fit <- bart(x, y, ntree = 3L, nskip = 1L, ndpost = 5L, nchain = 2L,
              nthread = 1L, combinechains = FALSE, verbose = FALSE, seed = 42L)
  stopifnot(length(fit$ptd) == 10L, all(is.finite(fit$ptd)))
}
message("Gaussian and probit PTD checks passed.")
