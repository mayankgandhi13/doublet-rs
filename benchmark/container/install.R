# Installs the two tools being compared, pinned:
#   DoubletFinder  from GitHub at a fixed commit (it is not on CRAN)
#   doubletrs      from CRAN at a fixed version, or from the repo source
#                  when DOUBLETRS_FROM=source (for testing unreleased code)
options(repos = c(CRAN = "https://cloud.r-project.org"), Ncpus = 4L)
lib <- .libPaths()[1]

df_sha <- Sys.getenv("DOUBLETFINDER_SHA", "1b244d8f0d54b4b1cb4365639931bbb16f01e1cd")
# The commit's source archive, not install_github(): no GitHub API calls,
# which shared cluster IPs often exhaust.
remotes::install_url(
  sprintf("https://github.com/chris-mcginnis-ucsf/DoubletFinder/archive/%s.tar.gz", df_sha),
  dependencies = FALSE, upgrade = "never", lib = lib)

from <- Sys.getenv("DOUBLETRS_FROM", "cran")
if (from == "cran") {
  remotes::install_version("doubletrs", Sys.getenv("DOUBLETRS_VERSION", "0.1.0"),
                           dependencies = FALSE, upgrade = "never", lib = lib)
} else {
  install.packages("/opt/doublet-rs/bindings/r", repos = NULL, type = "source", lib = lib)
}

ok <- vapply(c("Seurat", "DoubletFinder", "doubletrs", "PRROC", "hdf5r", "ggplot2"),
             requireNamespace, logical(1), quietly = TRUE)
print(ok)
if (!all(ok)) stop("missing packages: ", paste(names(ok)[!ok], collapse = ", "))
cat("DoubletFinder", as.character(packageVersion("DoubletFinder")), df_sha, "\n")
cat("doubletrs", as.character(packageVersion("doubletrs")), from, "\n")
