# Paths are relative to the repository root unless an environment variable is set.
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(tibble)
  library(stringr)
  library(ggplot2)
})

input_dir <- Sys.getenv("ANALYSIS_DATA", "data")
results_root <- Sys.getenv("ANALYSIS_RESULTS", "results")
input <- function(...) {
  path <- file.path(input_dir, ...)
  if (!file.exists(path)) stop("Missing input ", path)
  path
}
output_files <- function(section) {
  path <- file.path(results_root, section)
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(path)) stop("Cannot create ", path)
  function(filename) file.path(path, filename)
}
check_packages <- function(packages) {
  missing_pkgs <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_pkgs)) stop("Install required packages first: ", paste(missing_pkgs, collapse = ", "))
}
check_columns <- function(dat, expected) {
  missing_names <- setdiff(expected, names(dat))
  if (length(missing_names)) stop("Missing columns: ", paste(missing_names, collapse = ", "))
}
check_mags <- function(dat) {
  check_columns(dat, c("id", "Species", "population", "Completeness", "Contamination"))
  stopifnot(!anyNA(dat$id), !anyDuplicated(dat$id), all(nzchar(dat$id)), !anyNA(dat$Species),
            !anyNA(dat$population), !("MGYG000197446" %in% dat$id),
            all(is.finite(dat$Completeness)), all(is.finite(dat$Contamination)),
            all(dat$Completeness >= 80), all(dat$Contamination <= 5))
  expected <- c("Hadza", "North America", "Europe", "Asia")
  stopifnot(setequal(as.character(dat$population), expected), all(table(dat$Species, dat$population) >= 20))
  if (nrow(dat) != 16959L || n_distinct(dat$Species) != 17L)
    warning("MAG set differs from the reported 16,959 genomes in 17 species. Check inputs.")
}
check_lookup <- function(file) {
  # Both analyses require the family sheet plus the curated substrate-to-class sheet.
  if (length(openxlsx::getSheetNames(file)) < 2L) stop("The substrate workbook needs two input sheets.")
  families <- openxlsx::read.xlsx(file, sheet = 1)
  check_columns(families, c("Family", "Substrate_high_level"))
  map <- openxlsx::read.xlsx(file, sheet = 2)
  check_columns(map, c("Substrate_high_level", "Broad_categories"))
  classes <- str_squish(map$Broad_categories)
  if (!all(c("pectin/hemicellulose-associated glycan", "cellulose-associated glycan", "HMO") %in% classes) ||
      any(classes %in% c("hemicellulose", "pectic glycan")))
    stop("Check substrate lookup version. Expected the merged pectin/hemicellulose label, cellulose and HMO.")
}
audit_fits <- function(models, keys, filename) {
  audit <- models %>% ungroup() %>% select(all_of(keys), converged)
  write.csv(audit, filename, row.names = FALSE)
  if (!all(audit$converged)) warning("Some fits failed or did not converge. See ", filename)
}
