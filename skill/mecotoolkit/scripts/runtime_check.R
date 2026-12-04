#!/usr/bin/env Rscript
# runtime_check.R -- minimal runtime probe used by scripts/mec.py.
#
# Depends only on base R; it does not load jsonlite / microecoshiny, avoiding the chicken-and-egg
# problem of needing packages from the runtime to check the runtime itself. Emits key=value lines for Python to parse.
#
# Usage:
#   Rscript --vanilla runtime_check.R

cat("OK=TRUE\n")
cat("R_VERSION=", R.version.string, "\n", sep = "")
cat("R_NUM=", as.character(getRversion()), "\n", sep = "")
cat("R_HOME=", R.home(), "\n", sep = "")
cat("R_ARCH=", R.version$arch, "\n", sep = "")
cat("R_PLATFORM=", R.version$platform, "\n", sep = "")
cat("LIB_PATHS=", paste(.libPaths(), collapse = "|"), "\n", sep = "")

check_pkg <- function(pkg) {
  key <- toupper(gsub("[^A-Za-z0-9]", "_", pkg))
  ok <- suppressWarnings(requireNamespace(pkg, quietly = TRUE))
  cat(sprintf("HAS_%s=%s\n", key, if (ok) "TRUE" else "FALSE"))
  if (ok) {
    ver <- tryCatch(as.character(utils::packageVersion(pkg)),
                    error = function(e) "")
    cat(sprintf("VERSION_%s=%s\n", key, ver))
  }
}

for (pkg in c("jsonlite", "microecoshiny", "microeco", "file2meco",
              "NetCoMi", "SpiecEasi", "beemStatic",
              "mixOmics", "plspm", "DESeq2", "edgeR", "limma",
              "WGCNA", "Boruta", "caret", "ropls", "SRS", "ggplot2", "ape")) {
  check_pkg(pkg)
}
