# Shared input for the two MAG analyses. Keep the distinct id and genome fields separate.
population_levels <- c("Hadza", "North America", "Europe", "Asia")
min_per_population <- 20L
min_nonmodal <- 5L
mag_file <- Sys.getenv("MAG_MANIFEST", file.path(results_root, "kegg", "mags.csv"))
if (!file.exists(mag_file)) stop("Run 01_kegg.R first or supply MAG_MANIFEST.")
info_model <- read.csv(mag_file, stringsAsFactors = FALSE, check.names = FALSE)
check_mags(info_model)
info_model <- info_model %>% mutate(population = factor(population, levels = population_levels))
cazyme_metadata <- info_model %>% select(id, Species, population, Completeness, Contamination)

# Preserve one overview row per predicted protein before collapsing types within MAGs.
read_overview <- function(filename_in, dataset) {
  raw <- read.delim(input(filename_in), header = TRUE, comment.char = "", check.names = FALSE)
  check_columns(raw, c("filename", "HMMER"))
  ids <- str_remove(raw$filename, "_overview\\.txt$")
  gene_key <- intersect(c("Gene ID", "Gene.ID", "Gene_ID", "gene_id"), names(raw))
  if (length(gene_key)) {
    idx <- ids %in% info_model$id
    gene <- raw[[gene_key[1]]][idx]
    if (anyNA(gene) || anyDuplicated(data.frame(id = ids[idx], gene = gene)))
      stop("Check missing or duplicated protein identifiers within MAGs in ", filename_in)
  } else {
    warning("No protein ID column recognized in ", filename_in, ". Verify one row per protein.")
  }
  raw %>%
    transmute(source = .env$dataset, gene_row = row_number(), id = str_remove(filename, "_overview\\.txt$"), HMMER = str_squish(HMMER)) %>%
    filter(!is.na(HMMER), HMMER != "-") %>%
    mutate(
      HMMER = str_remove_all(HMMER, "\\s*\\([^()]*\\)"),
      HMMER = str_replace_all(HMMER, "\\s*\\+\\s*", "+")
    ) %>%
    filter(HMMER != "") %>%
    distinct(source, gene_row, id, HMMER)
}
ho2 <- read_overview("dbcan4_hadza_overviews.tsv", "Hadza")
uo2 <- read_overview("dbcan4_uhgg_overviews.tsv", "UHGG")
stopifnot(!length(intersect(ho2$id, uo2$id)))
cazyme_proteins <- bind_rows(ho2, uo2) %>% filter(id %in% info_model$id)
stopifnot(!anyDuplicated(cazyme_proteins[c("source", "gene_row")]))
missing_ids <- setdiff(info_model$id, cazyme_proteins$id)
if (length(missing_ids)) {
  write.csv(data.frame(id = missing_ids), out("mags_without_hits.csv"), row.names = FALSE)
  warning(length(missing_ids), " MAGs have no HMMER hits. Verify overview coverage before interpreting zeros.")
}
stopifnot(nrow(cazyme_proteins) > 0L)
rm(ho2, uo2)
