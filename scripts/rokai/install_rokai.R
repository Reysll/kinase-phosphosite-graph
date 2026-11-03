# Install RoKAI and its dependencies into the per-user R library.
# Run: Rscript scripts/rokai/install_rokai.R
options(repos = c(CRAN = "https://cloud.r-project.org"))

lib <- Sys.getenv("R_LIBS_USER")
if (!dir.exists(lib)) dir.create(lib, recursive = TRUE)
cat("library path:", lib, "\n")

need <- function(pkgs) pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]

base_pkgs <- c("remotes", "Matrix", "data.table", "ggplot2", "dplyr", "tidyr", "readr")
miss <- need(base_pkgs)
if (length(miss)) {
  cat("installing from CRAN:", paste(miss, collapse = ", "), "\n")
  install.packages(miss, lib = lib, dependencies = TRUE)
} else {
  cat("CRAN prerequisites already present\n")
}

if (!requireNamespace("RoKAI", quietly = TRUE)) {
  cat("installing RoKAI from GitHub (serhan-yilmaz/RoKAI)\n")
  remotes::install_github("serhan-yilmaz/RoKAI", lib = lib, upgrade = "never")
} else {
  cat("RoKAI already installed\n")
}

cat("\n=== result ===\n")
for (p in c(base_pkgs, "RoKAI")) {
  cat(sprintf("  %-12s %s\n", p,
      if (requireNamespace(p, quietly = TRUE)) "OK" else "MISSING"))
}
