# KEGG Level 3 completeness and targeted KO prevalence
source("R/common.R")
check_packages(c("rlang", "readr", "broom", "brglm2", "mclink", "patchwork"))
library(patchwork)
out <- output_files("kegg")

# Build the candidate MAG pool from the two taxonomy tables.
taxa_h <- read.csv(input("Raw_Delta_HadzaPlus_genomes_v7_oak.csv"), header = TRUE)

taxa_u <- read.csv(input("genomes_all_metadata_v2.0.2.csv"), header = TRUE)

expand_taxonomy <- function(tbl, lineage) {
  tbl %>%
    separate({{ lineage }}, into = c("Domain","Phylum","Class","Order","Family","Genus","Species"), sep = "\\;", extra = "merge") %>%
    mutate(Phylum=str_sub(Phylum, start=4)) %>%
    mutate(Class=str_sub(Class, start=4)) %>%
    mutate(Order=str_sub(Order, start=4)) %>%
    mutate(Family=str_sub(Family, start=4)) %>%
    mutate(Genus=str_sub(Genus, start=4)) %>%
    mutate(Species=str_sub(Species, start=4)) %>%
    mutate(Species=ifelse(Species=="","unk",Species)) %>%
    mutate(Genus=ifelse(Genus=="","unk",Genus)) %>%
    mutate(Family=ifelse(Family=="","unk",Family)) %>%
    mutate(Order=ifelse(Order=="","unk",Order)) %>%
    mutate(Family=ifelse(Family=="unk",paste(!!!rlang::syms(c("Order","Family")),sep="_"),Family)) %>%
    mutate(Genus=ifelse(Genus=="unk",paste(!!!rlang::syms(c("Family","Genus")),sep="_"),Genus)) %>%
    mutate(Species=ifelse(Species=="unk",paste(!!!rlang::syms(c("Genus","Species")),sep="_"),Species))
}
taxa_h2 <- expand_taxonomy(taxa_h, gtdbtk_ref202)
taxa_u2 <- expand_taxonomy(taxa_u, Lineage)

# Start with the 31 retained prevalent species.
both <- read.csv(input("Hadza_study_taxa_prevalent_in_both_populations2_wo_Bwexlerae.csv"), header = TRUE)
hadza_list2 <- taxa_h2 %>%
  filter(Species%in%c(both$Species)) %>%
  select(id, genome, Species, SUBSTUDY, contig_bp, Completeness, Contamination) %>%
  mutate(genome=sub("\\.fa$", "", genome)) %>%
  rename(population=SUBSTUDY, Length=contig_bp)

uhgg_list2 <- taxa_u2 %>%
  filter(Species%in%c(both$Species)) %>%
  mutate(id=Genome) %>%
  rename(genome=Genome, population=Continent) %>%
  select(id, genome, Species, population, Length, Completeness,Contamination)

info <- bind_rows(hadza_list2,uhgg_list2)
taxa_u_s <- taxa_u %>%
  select(Genome,Country, Continent) %>%
  rename(genome=Genome, population=Continent, country=Country)

# The MAG analysis includes both HADZA and HADZA_INFANT.
info2 <- info %>%
  filter(population%in%c("HADZA","HADZA_INFANT","PILOT","North America","Europe","Asia","NEPAL")) %>%
  left_join(.,taxa_u_s, by=c("genome","population")) %>%
  mutate(country=case_when(population=="PILOT"~"United States",
                           population=="NEPAL"~"Nepal",
                           population=="HADZA"~"Hadza",
                           population=="HADZA_INFANT"~"Hadza_infant",
                           TRUE~country)) %>%
  mutate(population=ifelse(population=="PILOT", "North America", population)) %>%
  mutate(population=ifelse(population=="NEPAL", "Asia", population)) %>%
  mutate(population=ifelse(population=="HADZA_INFANT", "HADZA", population)) %>%
  mutate(population=ifelse(population=="HADZA", "Hadza", population)) %>%
  filter(Completeness>=80&Contamination<=5) %>%   #Filter based on MAG quality 80%/5%
  filter(id!="MGYG000197446")   # Exclude the mis-binned outlier.
stopifnot(!anyNA(info2$genome), !anyDuplicated(info2$genome), !anyDuplicated(info2$id))

# These files contain propagated KO assignments, with one column each for KO and genome_id.
dataframe_paths <- list.files(input("kofam"), full.names = TRUE, pattern = "\\.tsv$")
if (!length(dataframe_paths)) stop("No parsed KofamScan TSV files were found.")
ko_hits <- map_dfr(dataframe_paths, function(path) {
  readr::read_tsv(path, na = "NA", show_col_types = FALSE) %>% select(KO, genome_id)
})
list2 <- ko_hits %>% filter(genome_id %in% info2$genome) %>% distinct(genome_id, KO)
stopifnot(nrow(list2) > 0L, !anyNA(list2$KO))
rm(ko_hits)
ko_mat <- list2 %>%
  select(genome_id,KO) %>%
  mutate(No=1) %>%
  pivot_wider(values_from = No, values_fill = 0, names_from = genome_id) %>%
  data.frame()

# Preserve the original coverage CSV round trip and its column names.
data("KO_pathway_ref", package = "mclink")
results <- mclink::mclink(ref = KO_pathway_ref, data = ko_mat, table_feature = "completeness", plus_scale_method = "min", comma_scale_method = "max")
coverage_file <- out("module_coverage.csv")
write.csv(data.frame(results$coverage), coverage_file, row.names = FALSE)
rm(results)
d1 <- read.csv(coverage_file, header = TRUE)
pops_keep <- c("Hadza", "North America", "Europe", "Asia")

# The matrix conversion changes hyphens to periods in column names.
info_model <- info2 %>% filter(population %in% pops_keep) %>% mutate(genome = gsub("-", ".", genome, fixed = TRUE))
stopifnot(!anyDuplicated(info_model$genome))
coverage_ids <- setdiff(names(d1), c("Module_Entry", "Level_2", "Level_3", "Module_Name", "Definition"))
matrix_ids <- gsub("-", ".", setdiff(names(ko_mat), "KO"), fixed = TRUE)
stopifnot(!anyDuplicated(matrix_ids), setequal(matrix_ids, coverage_ids), all(coverage_ids %in% info_model$genome))
if (!setequal(coverage_ids, info_model$genome))
  warning("Some candidate MAGs have no KO coverage. Check the parsed files and identifiers.")
d11 <- d1 %>%
  select(-Definition) %>%
  pivot_longer(-c(Module_Entry, Level_2, Level_3, Module_Name), names_to = "genome", values_to = "module_completeness") %>%
  left_join(info_model %>% select(genome, Species, Completeness, Contamination, population), by = "genome") %>%
  mutate(module_completeness = as.numeric(module_completeness), population = factor(population, levels = pops_keep)) %>%
  filter(!is.na(Species), !is.na(population), is.finite(module_completeness), between(module_completeness, 0, 1))

stopifnot(all(d11$module_completeness >= 0 & d11$module_completeness <= 1))

# Species represented by at least 20 MAGs in every population ----
min_number <- 20

species_keep2 <- d11 %>%
  distinct(genome, Species, population) %>%
  count(Species, population) %>%
  pivot_wider(names_from = population, values_from = n, values_fill = 0) %>%
  mutate(min_n = pmin(Hadza, `North America`, Europe, Asia)) %>%
  filter(min_n >= min_number)

species_keep <- species_keep2 %>% pull(Species)
write.csv(species_keep2, out("species_used.csv"), row.names = FALSE)
info3 <- info2 %>% filter(population %in% pops_keep, Species %in% species_keep)
check_mags(info3)
analysis_ids <- unique(d11$genome[d11$Species %in% species_keep])
stopifnot(setequal(gsub("-", ".", info3$genome, fixed = TRUE), analysis_ids))
write.csv(info3, out("mags.csv"), row.names = FALSE)

# L3-level analysis ----
# Summarize module completeness at KEGG Level 3 ----
population_levels <- c("Hadza", "North America", "Europe", "Asia")
nonhadza_levels <- c("North America", "Europe", "Asia")
min_minor <- 5
min_boundary_deviants <- 10
tol <- 1e-8

e11 <- d11 %>%
  filter(Species %in% species_keep, population %in% population_levels, !is.na(Level_2), !is.na(Level_3)) %>%
  mutate(population = factor(population, levels = population_levels), module_completeness = as.numeric(module_completeness)) %>%
  filter(is.finite(module_completeness), is.finite(Completeness), is.finite(Contamination)) %>%
  group_by(Level_2, Level_3, Species, genome, population) %>%
  summarise(
    l3_completeness = mean(module_completeness),
    n_modules = n_distinct(Module_Entry),
    Completeness = first(Completeness),
    Contamination = first(Contamination),
    .groups = "drop"
  )

# Check consistency of the number of modules ----
l3_module_count_check <- e11 %>%
  group_by(Level_2, Level_3, Species) %>%
  summarise(min_modules = min(n_modules), max_modules = max(n_modules), .groups = "drop") %>%
  filter(min_modules != max_modules)

stopifnot(nrow(l3_module_count_check) == 0)

# Quality control for L3 ----
qc_l3 <- e11 %>%
  group_by(Level_2, Level_3, Species) %>%
  summarise(
    n = n(),
    n_pop = n_distinct(population),
    n_levels = n_distinct(round(l3_completeness, 10)),
    max_count = max(table(round(l3_completeness, 10))),
    n_nonmodal = n - max_count,
    n_below_one = sum(l3_completeness < 1 - tol),
    n_above_zero = sum(l3_completeness > tol),
    .groups = "drop"
  ) %>%
  mutate(keep_for_glm = n_pop == 4 & n_levels >= 2 & n_nonmodal >= min_minor & n_below_one >= min_boundary_deviants & n_above_zero >= min_boundary_deviants)

write.csv(qc_l3, out("l3_qc.csv"), row.names = FALSE)

e11_f <- e11 %>%
  inner_join(qc_l3 %>% filter(keep_for_glm) %>% select(Level_2, Level_3, Species), by = c("Level_2", "Level_3", "Species"))

# Make models ----
l3_models <- e11_f %>%
  group_by(Level_2, Level_3, Species) %>%
  nest() %>%
  mutate(
    n = map_int(data, nrow),
    fit = map(data, ~glm(l3_completeness ~ population + Completeness + Contamination, family = quasibinomial(link = "logit"), data = .x)),
    converged = map_lgl(fit, ~isTRUE(.x$converged)),
    dispersion = map_dbl(fit, ~if (isTRUE(.x$converged)) summary(.x)$dispersion else NA_real_),
    p_pop = map_dbl(fit, ~{
      if (!isTRUE(.x$converged)) return(NA_real_)
      drop_out <- drop1(.x, test = "F")
      if (!"population" %in% rownames(drop_out)) return(NA_real_)
      as.numeric(drop_out["population", "Pr(>F)"])
    }),
    group_effect = map(fit, ~{
      if (!isTRUE(.x$converged)) return(tibble())

      pop_n <- table(factor(model.frame(.x)$population, levels = population_levels))
      nonhadza_w <- as.numeric(pop_n[nonhadza_levels])/sum(pop_n[nonhadza_levels])
      names(nonhadza_w) <- nonhadza_levels

      beta <- coef(.x)
      vcov_matrix <- vcov(.x)
      contrast_terms <- paste0("population", nonhadza_levels)

      if (!all(contrast_terms %in% names(beta)) || any(!is.finite(beta[contrast_terms]))) return(tibble())

      contrast_vector <- setNames(rep(0, length(beta)), names(beta))
      contrast_vector[contrast_terms] <- -nonhadza_w

      estimate <- sum(contrast_vector * beta)
      standard_error <- sqrt(max(0, as.numeric(t(contrast_vector) %*% vcov_matrix %*% contrast_vector)))
      degrees_freedom <- df.residual(.x)
      statistic <- estimate/standard_error
      p_value <- 2 * pt(-abs(statistic), df = degrees_freedom)
      critical_value <- qt(0.975, df = degrees_freedom)
      lower_value <- estimate - critical_value * standard_error
      upper_value <- estimate + critical_value * standard_error

      tibble(
        contrast = "Hadza vs Non-Hadza",
        estimate_log_odds_Hadza_vs_NonHadza = estimate,
        std.error = standard_error,
        statistic = statistic,
        df = degrees_freedom,
        p_group = p_value,
        odds_ratio_Hadza_vs_NonHadza = base::exp(estimate),
        odds_ratio_lo = base::exp(lower_value),
        odds_ratio_hi = base::exp(upper_value),
        n_Hadza = as.numeric(pop_n["Hadza"]),
        n_North_America = as.numeric(pop_n["North America"]),
        n_Europe = as.numeric(pop_n["Europe"]),
        n_Asia = as.numeric(pop_n["Asia"]),
        weight_North_America = nonhadza_w["North America"],
        weight_Europe = nonhadza_w["Europe"],
        weight_Asia = nonhadza_w["Asia"]
      )
    })
  ) %>%
  ungroup() %>%
  mutate(q_pop = p.adjust(p_pop, method = "BH"))
audit_fits(l3_models, c("Level_2", "Level_3", "Species"), out("l3_fits.csv"))

# The weighted test uses log odds. The reported difference uses predicted probabilities.
l3_group_effect <- l3_models %>%
  filter(converged) %>%
  select(Level_2, Level_3, Species, group_effect) %>%
  unnest(group_effect) %>%
  mutate(q_group = p.adjust(p_group, method = "BH"))

l3_pred <- l3_models %>%
  mutate(
    pred = map2(fit, data, ~{
      if (!isTRUE(.x$converged)) return(tibble())

      pop_levels <- .x$xlevels$population
      pop_n <- table(factor(model.frame(.x)$population, levels = pop_levels))
      nonhadza_w <- as.numeric(pop_n[nonhadza_levels])/sum(pop_n[nonhadza_levels])
      names(nonhadza_w) <- nonhadza_levels

      newdat <- tibble(
        population = factor(pop_levels, levels = pop_levels),
        Completeness = median(.y$Completeness, na.rm = TRUE),
        Contamination = median(.y$Contamination, na.rm = TRUE)
      )

      population_predictions <- as.numeric(predict(.x, newdata = newdat, type = "response"))
      names(population_predictions) <- pop_levels

      p_hadza <- population_predictions["Hadza"]
      p_nonhadza <- sum(population_predictions[nonhadza_levels] * nonhadza_w)

      tibble(
        p_Hadza = as.numeric(p_hadza),
        p_NonHadza = as.numeric(p_nonhadza),
        delta_p = as.numeric(p_hadza - p_nonhadza),
        delta_pp = 100 * as.numeric(p_hadza - p_nonhadza),
        abs_delta_pp = 100 * abs(as.numeric(p_hadza - p_nonhadza))
      )
    })
  ) %>%
  select(Level_2, Level_3, Species, n, dispersion, p_pop, q_pop, pred) %>%
  unnest(pred)

l3_all <- l3_pred %>%
  left_join(l3_group_effect, by = c("Level_2", "Level_3", "Species")) %>%
  mutate(
    sig = !is.na(q_group) & q_group < 0.05,
    Group = case_when(
      delta_p > 0 ~ "Enriched in Hadza",
      delta_p < 0 ~ "Depleted in Hadza",
      TRUE ~ NA_character_
    )
  )

write.csv(l3_all, out("mclink_level3_fractional_quasibinomial_Hadza_vs_NonHadza_weighted.csv"), row.names = FALSE)
if (any(l3_all$delta_pp * l3_all$estimate_log_odds_Hadza_vs_NonHadza < 0, na.rm = TRUE))
  warning("Check signs of the link-scale test and the percentage-point effect.")

# Summary plot ----
# Individual Hadza-versus-population effects ----
l3_pairwise <- l3_models %>%
  filter(converged) %>%
  mutate(
    effects = map(fit, ~broom::tidy(.x) %>%
                    filter(str_detect(term, "^population")) %>%
                    transmute(
                      other_pop = str_remove(term, "^population"),
                      estimate_log_odds_Hadza_vs_other = -as.numeric(estimate),
                      std.error = as.numeric(std.error),
                      statistic = -as.numeric(statistic),
                      p_pair = as.numeric(p.value)
                    ))
  ) %>%
  select(Level_2, Level_3, Species, effects) %>%
  unnest(effects) %>%
  filter(other_pop %in% nonhadza_levels)

# Adjust P values separately within each comparison ----
l3_pairwise <- l3_pairwise %>%
  group_by(other_pop) %>%
  mutate(
    q_pair = p.adjust(p_pair, method = "BH")
  ) %>%
  ungroup()
write.csv(l3_pairwise, out("l3_pairwise_by_comparator.csv"), row.names = FALSE)

# Count significant enriched and depleted L3 categories ----
l3_pair_counts0 <- l3_pairwise %>%
  filter(!is.na(q_pair), q_pair < 0.05, !is.na(estimate_log_odds_Hadza_vs_other), estimate_log_odds_Hadza_vs_other != 0) %>%
  mutate(
    Direction = if_else(estimate_log_odds_Hadza_vs_other > 0, "Enriched in Hadza", "Depleted in Hadza")
  ) %>%
  count(Species, other_pop, Direction, name = "n_associations")

# Add zero counts for missing combinations ----
l3_pair_counts <- tidyr::crossing(Species = unique(as.character(l3_pairwise$Species)), other_pop = nonhadza_levels, Direction = c("Enriched in Hadza", "Depleted in Hadza")) %>%
  left_join(l3_pair_counts0, by = c("Species", "other_pop", "Direction")) %>%
  mutate(
    n_associations = replace_na(n_associations, 0L)
  )

# Arrange species by total number of Hadza-enriched associations ----
species_order_count <- l3_pair_counts %>%
  filter(Direction == "Enriched in Hadza") %>%
  group_by(Species) %>%
  summarise(
    total_hadza_enriched = sum(n_associations),
    .groups = "drop"
  ) %>%
  arrange(total_hadza_enriched) %>%
  pull(Species)

l3_pair_counts <- l3_pair_counts %>%
  mutate(
    Species = factor(Species, levels = species_order_count),
    other_pop = factor(other_pop, levels = nonhadza_levels),
    Direction = factor(Direction, levels = c("Depleted in Hadza", "Enriched in Hadza"))
  )
write.csv(l3_pair_counts, out("l3_figure_counts.csv"), row.names = FALSE)

# Calculate separate ranges for enrichment and depletion ----
l3_pair_ranges <- l3_pair_counts %>%
  group_by(Species, Direction) %>%
  summarise(
    range_min = min(n_associations),
    range_max = max(n_associations),
    .groups = "drop"
  )

# Visualization ----
j_range <- ggplot() +

  # Depleted range
  geom_segment(data = filter(l3_pair_ranges, Direction == "Depleted in Hadza"), aes(x = range_min, xend = range_max, y = Species, yend = Species, color = Direction), linewidth = 1.5, alpha = 0.8, lineend = "round", position = position_nudge(y = -0.14)) +

  # Enriched range
  geom_segment(data = filter(l3_pair_ranges, Direction == "Enriched in Hadza"), aes(x = range_min, xend = range_max, y = Species, yend = Species, color = Direction), linewidth = 1.5, alpha = 0.8, lineend = "round", position = position_nudge(y = 0.14)) +

  # Depleted dots
  geom_point(data = filter(l3_pair_counts, Direction == "Depleted in Hadza"), aes(x = n_associations, y = Species, color = Direction, shape = other_pop), size = 2, stroke = 0.5, position = position_nudge(y = -0.14)) +

  # Enriched dots
  geom_point(data = filter(l3_pair_counts, Direction == "Enriched in Hadza"), aes(x = n_associations, y = Species, color = Direction, shape = other_pop), size = 2, stroke = 0.5, position = position_nudge(y = 0.14)) +

  scale_x_continuous(breaks=seq(0, 20, by = 10), limits=c(0, max(25, l3_pair_counts$n_associations))) +
  scale_color_manual(name = "Direction", values = c("Enriched in Hadza" = "steelblue", "Depleted in Hadza" = "firebrick")) +
  scale_shape_manual(name = "Comparison", values = c("North America" = 21, "Europe" = 24, "Asia" = 22)) +
  scale_y_discrete(limits = species_order_count, drop = FALSE) +
  labs(x = "Number of significant KEGG Level 3 associations", y = NULL) +
  theme_bw() +
  theme(
    axis.title.x = element_text(size = rel(1.4), color = "black"),
    axis.text.x = element_text(size = rel(1.3), color = "black"),
    axis.text.y = element_text(size = rel(1.3), color = "black"),
    panel.grid.minor = element_blank(),
    axis.ticks.y = element_blank(),
    legend.title = element_text(size = rel(1.2), color = "black"),
    legend.text = element_text(size = rel(1.2), color = "black")
  )

# Select the 15 most recurrent L3 categories ----
n_l3_main <- 15

l3_combined <- l3_all %>%
  filter(sig, is.finite(delta_pp), !is.na(Group), !is.na(Level_2), !is.na(Level_3)) %>%
  mutate(
    Group = factor(Group, levels = c("Enriched in Hadza", "Depleted in Hadza")),
    Species = as.character(Species)
  )

l3_main_rank <- l3_combined %>%
  group_by(Level_2, Level_3) %>%
  summarise(
    n_species_sig = n_distinct(Species),
    median_abs_delta_pp = median(abs_delta_pp, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(n_species_sig), desc(median_abs_delta_pp)) %>%
  slice_head(n = n_l3_main) %>%
  mutate(
    Level_3_key = paste(Level_2, Level_3, sep = "___")
  )
write.csv(l3_main_rank, out("l3_top15.csv"), row.names = FALSE)

# Prepare the selected L3 results ----
l3_main <- l3_combined %>%
  semi_join(l3_main_rank, by = c("Level_2", "Level_3")) %>%
  left_join(l3_main_rank, by = c("Level_2", "Level_3")) %>%
  mutate(
    Species = factor(Species, levels = species_order_count),
    Level_3_key = factor(Level_3_key, levels = l3_main_rank$Level_3_key)
  )

# Detailed L3 plot ----
j_main_l3 <- ggplot(l3_main, aes(x = Level_3_key, y = Species)) +
  geom_point(aes(size = abs_delta_pp, fill = Group), shape = 21, color = "black", stroke = 0.3, alpha = 0.85) +
  scale_size_area(name = "Absolute difference\nin completeness (pp)", breaks = c(5, 10), limits = c(0, max(10, max(l3_main$abs_delta_pp, na.rm = TRUE))), max_size = 9) +
  scale_fill_manual(name = "Direction", values = c("Enriched in Hadza" = "steelblue", "Depleted in Hadza" = "firebrick")) +
  scale_x_discrete(labels = ~sub("^.*___", "", .x)) +
  scale_y_discrete(limits = species_order_count, position = "right", drop = FALSE) +
  facet_grid(. ~ Level_2, scales = "free_x", space = "free_x") +
  labs(x = NULL, y = NULL) +
  theme_bw() +
  theme(
    axis.title = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_text(size = rel(1.3), color = "black", angle = 90, hjust = 1, vjust = 0.5),
    axis.text.y.right = element_text(size = rel(1.3), color = "black"),
    panel.grid.minor = element_blank(),
    legend.title = element_text(size = rel(1.2), color = "black"),
    legend.text = element_text(size = rel(1.2), color = "black"),
    strip.text.x = element_blank(),
    strip.background = element_rect(fill = "white", color = "grey70")
  )

# Keep Level 2 groupings in the output table. Suppress clipped facet headings in this compact layout.
j_combined <- j_range +  theme(axis.title.x = element_blank()) +
  j_main_l3 + theme(axis.text.y.right = element_blank(), axis.title.y=element_blank()) +
  plot_layout(widths = c(3, 8), guides = "collect") &
  theme(legend.position = "right")
ggsave(out("l3_summary.pdf"), j_combined, width = 11, height = 8, useDingbats = FALSE)

# Both targeted modules use the same model. Adjust within each module and comparison.
min_present <- 5
min_absent <- 5
min_per_pop <- 20
info_ko <- info_model %>% filter(Species %in% species_keep)
fit_module <- function(target_module) {
  target <- KO_pathway_ref %>%
    filter(Module_Entry == target_module, !is.na(Orthology_Entry)) %>%
    distinct(KO = Orthology_Entry)
  # Test all eligible KOs before restricting the plot to a subset.

  ko_presence <- ko_mat %>%
    filter(KO %in% target$KO) %>%
    pivot_longer(-KO, names_to = "genome", values_to = "presence") %>%
    mutate(
      genome = gsub("\\-", ".", genome),
      presence = as.numeric(as.character(presence)),
      presence = as.integer(presence > 0)
    ) %>%
    inner_join(info_ko %>% select(genome, Species, Completeness, Contamination, population), by = "genome") %>%
    filter(!is.na(Species), !is.na(population), !is.na(presence), is.finite(Completeness), is.finite(Contamination)) %>%
    distinct(Species, KO, genome, .keep_all = TRUE) %>%
    mutate(
      population = factor(population, levels = pops_keep)
    )

  stopifnot(all(ko_presence$presence %in% c(0L, 1L)))

  # QC for each Species × KO model ----
  target_qc <- ko_presence %>%
    group_by(Species, KO) %>%
    summarise(
      n_total = n(),
      n_pop = n_distinct(population),
      n_present = sum(presence == 1),
      n_absent = sum(presence == 0),
      min_n_pop = min(as.integer(table(population))),
      .groups = "drop"
    ) %>%
    mutate(
      keep = n_pop == length(pops_keep) & min_n_pop >= min_per_pop & n_present >= min_present & n_absent >= min_absent
    )
  write.csv(target_qc, out(paste0(target_module, "_qc.csv")), row.names = FALSE)
  ko_filtered <- ko_presence %>%
    semi_join(target_qc %>% filter(keep), by = c("Species", "KO"))

  # Bias-reduced binomial regression ----
  target_models <- ko_filtered %>%
    group_by(Species, KO) %>%
    nest() %>%
    mutate(
      n = map_int(data, nrow),
      n_pop = map_int(data, ~n_distinct(.x$population)),
      fit = map(data, ~glm(presence ~ population + Completeness + Contamination, family = binomial(link = "logit"), data = .x, method = brglm2::brglmFit, type = "AS_mean")),
      converged = map_lgl(fit, ~isTRUE(.x$converged)),
      p_pop = map_dbl(fit, ~{
        if (!isTRUE(.x$converged)) return(NA_real_)
        out <- tryCatch(drop1(.x, test = "Chisq"), error = function(e) NULL)
        if (is.null(out) || !"population" %in% rownames(out)) return(NA_real_)
        as.numeric(out["population", "Pr(>Chi)"])
      }),
      effects = map(fit, ~broom::tidy(.x) %>%
                      filter(str_detect(term, "^population")) %>%
                      transmute(
                        other_pop = str_remove(term, "^population"),
                        estimate_log_odds_other_vs_Hadza = as.numeric(estimate),
                        std.error = as.numeric(std.error),
                        statistic = as.numeric(statistic),
                        p_pair = as.numeric(p.value)
                      ))
    ) %>%
    ungroup() %>%
    mutate(
      p_pop = if_else(converged & n_pop == length(pops_keep), p_pop, NA_real_),
      q_pop = p.adjust(p_pop, method = "BH")
    )
  audit_fits(target_models, c("Species", "KO"), out(paste0(target_module, "_fits.csv")))
  # Hadza-versus-population comparisons ----
  target_pairwise <- target_models %>%
    filter(converged) %>%
    select(Species, KO, effects) %>%
    unnest(effects) %>%
    filter(other_pop %in% nonhadza_levels) %>%
    mutate(
      contrast = paste("Hadza vs", other_pop),
      estimate_log_odds_Hadza_vs_other = -estimate_log_odds_other_vs_Hadza,
      odds_ratio_Hadza_vs_other = exp(estimate_log_odds_Hadza_vs_other),
      log2_odds_ratio_Hadza_vs_other = estimate_log_odds_Hadza_vs_other/log(2)
    ) %>%
    group_by(other_pop) %>%
    mutate(
      q_pair = p.adjust(p_pair, method = "BH")
    ) %>%
    ungroup()

  # Adjusted predicted KO prevalence ----
  predictions <- target_models %>%
    filter(converged) %>%
    mutate(
      pred = map2(fit, data, ~{
        pop_levels <- .x$xlevels$population
        newdat <- tibble(population = factor(pop_levels, levels = pop_levels), Completeness = median(.y$Completeness, na.rm = TRUE), Contamination = median(.y$Contamination, na.rm = TRUE))
        pr <- predict(.x, newdata = newdat, type = "link", se.fit = TRUE)

        newdat <- newdat %>%
          mutate(
            eta = as.numeric(pr$fit),
            se = as.numeric(pr$se.fit),
            p_hat = plogis(eta),
            lo = plogis(eta - 1.96 * se),
            hi = plogis(eta + 1.96 * se)
          )

        p_hadza <- newdat$p_hat[newdat$population == "Hadza"][1]

        newdat %>%
          mutate(
            delta_pp_Hadza_vs_population = 100 * (p_hadza - p_hat)
          )
      })
    ) %>%
    select(Species, KO, n, n_pop, p_pop, q_pop, pred) %>%
    unnest(pred) %>%
    mutate(
      population = as.character(population)
    )

  # Combine predictions and pairwise tests ----
  summary_table <- predictions %>%
    left_join(target_pairwise %>% select(Species, KO, population = other_pop, contrast, estimate_log_odds_Hadza_vs_other, odds_ratio_Hadza_vs_other, log2_odds_ratio_Hadza_vs_other, p_pair, q_pair), by = c("Species", "KO", "population"))
  write.csv(summary_table, out(paste0(target_module, "_predicted_prevalence.csv")), row.names = FALSE)
  list(predicted = summary_table, pairwise = target_pairwise)
}

save_ko_panel <- function(result, kos_focus, name, height) {
  # Require significance and consistent direction in all three comparisons ----
  hadza_hl <- result$pairwise %>%
    filter(KO %in% kos_focus, other_pop %in% nonhadza_levels) %>%
    group_by(Species, KO) %>%
    summarise(
      n_comp = n_distinct(other_pop),
      n_sig = sum(!is.na(q_pair) & q_pair < 0.05),
      n_hadza_higher = sum(estimate_log_odds_Hadza_vs_other > 0),
      n_hadza_lower = sum(estimate_log_odds_Hadza_vs_other < 0),
      median_log_odds = median(estimate_log_odds_Hadza_vs_other, na.rm = TRUE),
      sig_3of3 = n_comp == 3 & n_sig == 3 & (n_hadza_higher == 3 | n_hadza_lower == 3),
      .groups = "drop"
    ) %>%
    mutate(
      hadza_dir = case_when(
        sig_3of3 & median_log_odds > 0 ~ "Enriched in Hadza",
        sig_3of3 & median_log_odds < 0 ~ "Depleted in Hadza",
        TRUE ~ "Not highlighted"
      )
    ) %>%
    select(Species, KO, hadza_dir)
  plot_df <- result$predicted %>%
    filter(KO %in% kos_focus) %>%
    left_join(hadza_hl, by = c("Species", "KO")) %>%
    mutate(
      population = factor(population, levels = c("North America", "Europe", "Asia", "Hadza")),
      Species = factor(Species, levels = rev(species_order_count)),
      KO = factor(KO, levels = kos_focus),
      prev_pp = 100 * p_hat,
      hadza_dir = replace_na(hadza_dir, "Not highlighted"),
      bubble_fill = if_else(population == "Hadza", hadza_dir, "Not highlighted"),
      bubble_fill = factor(bubble_fill, levels = c("Enriched in Hadza", "Depleted in Hadza", "Not highlighted"))
    )
  p <- ggplot(plot_df, aes(x = Species, y = population)) +
    geom_point(aes(size = prev_pp, fill = bubble_fill), shape = 21, color = "black", stroke = 0.3, alpha = 0.85) +
    facet_grid(KO ~ ., switch = "y") +
    scale_size_area(name = "Predicted prevalence (%)", breaks = c(25, 50, 75, 100), limits = c(0, 100), max_size = 8) +
    scale_fill_manual(name = "Hadza differs in\nall 3 comparisons", values = c("Enriched in Hadza" = "steelblue", "Depleted in Hadza" = "firebrick", "Not highlighted" = "grey85"), breaks = c("Enriched in Hadza", "Depleted in Hadza")) +
    scale_x_discrete(drop = FALSE) +
    scale_y_discrete(position = "right", drop = FALSE) +
    labs(x = NULL, y = NULL) +
    theme_bw() +
    theme(
      axis.title = element_blank(),
      axis.ticks = element_blank(),
      axis.text.x = element_text(size = rel(1.5), color = "black", vjust = 0.5, hjust = 1, angle = 90),
      axis.text.y.right = element_text(size = rel(1.5), color = "black"),
      axis.text.y.left = element_blank(),
      panel.grid.major.y = element_blank(),
      panel.grid.minor.y = element_blank(),
      legend.title = element_text(size = rel(1.3), color = "black"),
      legend.text = element_text(size = rel(1.3), color = "black"),
      strip.placement = "outside",
      strip.text.y.left = element_text(size = rel(1.4), hjust = 0.5, color = "black"),
      strip.text.y.right = element_blank(),
      strip.background = element_rect(fill = "white", color = "white", linewidth = 0.5)
    )

  write.csv(plot_df, out(paste0(name, ".csv")), row.names = FALSE)
  ggsave(out(paste0(name, ".pdf")), p, width = 9, height = height, useDingbats = FALSE)
}

# Select KOs for display after BH adjustment across all eligible tests in each module and comparison.
# Tryptophan synthase
trp <- fit_module("M00023")
save_ko_panel(trp, c("K01695", "K01696"), "M00023_synthase", height = 5)

# D-galacturonate degradation
gal <- fit_module("M00631")
save_ko_panel(gal, c("K01812", "K00041", "K01685", "K00874", "K01625"), "M00631_subset", height = 8.5)

writeLines(capture.output(sessionInfo()), out("sessionInfo.txt"))
