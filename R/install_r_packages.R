#!/usr/bin/env Rscript
# Install required R packages for ggtree plotting

repos <- "https://cloud.r-project.org"

# CRAN packages
cran_pkgs <- c("ape", "ggplot2", "dplyr", "stringr", "optparse")
for (pkg in cran_pkgs) {
  if (!requireNamespace(pkg, quietly=TRUE)) {
    cat(sprintf("Installing %s...\n", pkg))
    install.packages(pkg, repos=repos, quiet=TRUE)
  } else {
    cat(sprintf("  %s already installed\n", pkg))
  }
}

# Bioconductor packages
if (!requireNamespace("BiocManager", quietly=TRUE))
  install.packages("BiocManager", repos=repos)
bioc_pkgs <- c("ggtree", "treeio")
for (pkg in bioc_pkgs) {
  if (!requireNamespace(pkg, quietly=TRUE)) {
    cat(sprintf("Installing %s from Bioconductor...\n", pkg))
    BiocManager::install(pkg, ask=FALSE, quiet=TRUE)
  } else {
    cat(sprintf("  %s already installed\n", pkg))
  }
}
cat("All packages ready.\n")
