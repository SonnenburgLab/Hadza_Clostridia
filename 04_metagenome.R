# Metagenomic CAZyme richness, substrate composition and concordance
source("R/common.R")
check_packages(c("Matrix", "scales", "brglm2", "broom", "emmeans", "ggrepel", "openxlsx", "readr"))
library(Matrix)
library(readr)
out <- output_files("metagenome")
output_prefix <- out("metagenome")
cazyme_annotation_file <- input("CAZyme_substrate_list2.xlsx")
check_lookup(cazyme_annotation_file)
set.seed(1)

population_levels_mapping <- c("Hadza", "Nepal", "US")
population_colors_mapping <- c("Hadza" = "#E69F00", "Nepal" = "#9467BD", "US" = "#0072B2")
min_group_n <- 5
min_positive <- 5
detection_numreads <- 1    # Apply after summing fractional counts for each profile.
min_type_sample_prevalence <- 1L
substrate_levels_mapping <- c("plant cell-wall glycan", "fructan", "starch-associated glycan", "fungal glycan", "host glycan", "algal glycan")

substrate_labels_mapping <- c(
  "plant cell-wall glycan" = "Plant cell-wall",
  "fructan" = "Fructan",
  "starch-associated glycan" = "Starch",
  "fungal glycan" = "Fungal glycan",
  "host glycan" = "Host glycan",
  "algal glycan" = "Algal glycan"
)

comparison_definitions <- tibble(
  comparison = c("Hadza vs Nepal", "Hadza vs US"),
  other_population = c("Nepal", "US")
)
# Load rarefied Salmon results and sample manifest ----
dn <- readRDS(input("salmon_NumReads_matrix.CAZyme.nonzero_rarefied.rds"))
dn <- as.data.frame(dn, optional = TRUE)
names(dn)[1] <- "Name"

rarefaction_manifest <- read_tsv(input("CAZyme_rarefaction_manifest.tsv"), show_col_types = FALSE)

hmmer_file <- read.delim(input("hmmer.out"), header = TRUE, sep = "\t", comment.char = "", quote = "\"", check.names = FALSE)
rate <- read_tsv(input("salmon_mapping_qc_with_population.tsv"))

# Use the same set of samples for the analysis and the mapping-rate summary.
check_columns(rate, c("sample", "Population", "num_processed", "num_mapped", "reported_mapping_rate"))
check_columns(rarefaction_manifest, c("sample", "Population", "original_pairs", "target_pairs"))
stopifnot(!anyDuplicated(names(dn)), !anyNA(dn$Name))
manifest <- rarefaction_manifest %>% filter(Population %in% population_levels_mapping)
stopifnot(!anyNA(manifest$sample), !anyDuplicated(manifest$sample), !anyDuplicated(rate$sample))
merged <- manifest %>% left_join(rate %>% select(sample, Population, num_processed, num_mapped, reported_mapping_rate),
                                by = c("sample", "Population")) %>%
  mutate(mapping_rate = 100 * num_mapped / num_processed)
stopifnot(all(is.finite(merged$reported_mapping_rate)), all(is.finite(merged$mapping_rate)),
          all((merged$reported_mapping_rate < 70) == (merged$mapping_rate < 70)))
mapping_metadata <- merged %>% filter(reported_mapping_rate >= 70) %>%
  transmute(sample, Population = factor(Population, levels = population_levels_mapping), original_pairs, target_pairs,
            num_processed, mapping_rate)
mapping_summary <- mapping_metadata %>% group_by(Population) %>%
  summarise(n = n(), mean_rate = mean(mapping_rate), sd_rate = sd(mapping_rate),
            min_pairs = min(num_processed), max_pairs = max(num_processed), .groups = "drop")
write_tsv(mapping_summary, out("mapping_summary.tsv"))
if (!identical(as.integer(table(mapping_metadata$Population)), c(249L, 56L, 12L)))
  warning("Population counts differ from the manuscript. Check that the same manifest was used.")
stopifnot(!anyDuplicated(mapping_metadata$sample), n_distinct(mapping_metadata$target_pairs) == 1)

missing_samples <- setdiff(mapping_metadata$sample, names(dn))
if (length(missing_samples) > 0) stop("Rarefied NumReads columns are missing for: ", paste(missing_samples, collapse = ", "))

mapping_metadata <- mapping_metadata %>% arrange(match(sample, names(dn)))
sample_ids <- mapping_metadata$sample
write_tsv(mapping_metadata, paste0(output_prefix, "_samples.tsv"))

# Prepare all dbCAN HMMER annotations ----
hm_all <- hmmer_file %>%
  transmute(
    gene = `Gene ID`,
    family = str_squish(str_remove(`HMM Profile`, "\\.hmm$"))
  ) %>%
  filter(!is.na(gene), !is.na(family), family != "", family != "-") %>%
  distinct(gene, family)

gene_family_all <- hm_all

# Includes GH, GT, PL, CE, AA, CBM, cohesin, SLH etc
# homology domains, and any other profiles present in the HMMER output
# Prepare catalytic annotations for substrate analyses ----
hm_catalytic <- hm_all %>%
  mutate(
    family = str_extract(family, "^(GH|PL|CE)\\d+(?:_\\d+)?"),
    cazyme_family = str_extract(family, "^(GH|PL|CE)\\d+")
  ) %>%
  filter(!is.na(family), !is.na(cazyme_family)) %>%
  distinct(gene, family, cazyme_family)

gene_family_catalytic <- hm_catalytic

# Construct NumReads-based CAZyme type detection matrix ----
stopifnot(!anyDuplicated(dn$Name), all(sample_ids %in% names(dn)))

# Construct the complete dbCAN-annotated reference-gene NumReads matrix
gene_numreads_mapping <- dn %>%
  filter(Name %in% gene_family_all$gene) %>%
  select(Name, all_of(sample_ids)) %>%
  as.data.frame() %>%
  column_to_rownames("Name") %>%
  as.matrix()

storage.mode(gene_numreads_mapping) <- "numeric"

stopifnot(all(is.finite(gene_numreads_mapping)), all(gene_numreads_mapping >= 0))
gene_numreads_mapping <- gene_numreads_mapping[rowSums(gene_numreads_mapping) > 0, , drop = FALSE]

stopifnot(identical(colnames(gene_numreads_mapping), sample_ids),
          nrow(gene_numreads_mapping) > 0)

# Detect dbCAN-annotated reference genes and HMM profile types ----
# Each reference gene is counted once, irrespective of how many HMM profiles it has
gene_detected <- 1L * (gene_numreads_mapping >= detection_numreads)
total_cazyme_gene_richness <- colSums(gene_detected)
rm(gene_detected, dn)

# Connect reference genes to complete dbCAN HMM profile types
gene_type_map <- gene_family_all %>%
  filter(gene %in% rownames(gene_numreads_mapping)) %>%
  distinct(gene, cazyme_type = family)

cazyme_types <- sort(unique(gene_type_map$cazyme_type))

gene_type_matrix <- sparseMatrix(
  i = match(gene_type_map$gene, rownames(gene_numreads_mapping)),
  j = match(gene_type_map$cazyme_type, cazyme_types),
  x = 1,
  dims = c(nrow(gene_numreads_mapping), length(cazyme_types)),
  dimnames = list(rownames(gene_numreads_mapping), cazyme_types)
)

# Sum estimated fragments across reference genes assigned to each exact CAZyme type
cazyme_type_signal <- as.matrix(t(gene_type_matrix) %*% gene_numreads_mapping)

# Detect a type when its aggregate signal is supported by at least one estimated fragment
cazyme_type_detected_all <- 1L * (cazyme_type_signal >= detection_numreads)

# Remove types detected in fewer than the specified number of metagenomes
cazyme_type_sample_frequency <- rowSums(cazyme_type_detected_all)
cazyme_type_keep <- names(cazyme_type_sample_frequency)[cazyme_type_sample_frequency >= min_type_sample_prevalence]

rm(cazyme_type_signal)
cazyme_type_detected <- cazyme_type_detected_all[cazyme_type_keep, , drop = FALSE]
total_cazyme_type_richness <- colSums(cazyme_type_detected)

stopifnot(identical(colnames(cazyme_type_detected), sample_ids),
          all(cazyme_type_detected %in% c(0L, 1L)),
          all(total_cazyme_type_richness > 0))
cat("Complete dbCAN types before prevalence filtering:", nrow(cazyme_type_detected_all), "\n")
cat("Types detected in at least one metagenome:", sum(cazyme_type_sample_frequency >= 1), "\n")
cat("Singleton types detected:", sum(cazyme_type_sample_frequency == 1), "\n")
cat("Types retained for analysis:", nrow(cazyme_type_detected), "\n")

# Overall CAZyme richness table
cazyme_richness_df <- tibble(
  sample = sample_ids,
  `Detected CAZyme reference genes` = total_cazyme_gene_richness[sample_ids],
  `Detected CAZyme types` = total_cazyme_type_richness[sample_ids]
) %>%
  pivot_longer(
    -sample,
    names_to = "metric",
    values_to = "richness"
  ) %>%
  left_join(
    mapping_metadata %>% select(sample, Population),
    by = "sample"
  ) %>%
  mutate(
    metric = factor(
      metric,
      levels = c(
        "Detected CAZyme reference genes",
        "Detected CAZyme types"
      )
    )
  )

cazyme_richness_summary <- cazyme_richness_df %>%
  group_by(metric, Population) %>%
  summarise(
    n_samples = n(),
    mean = mean(richness),
    sd = sd(richness),
    median = median(richness),
    iqr = IQR(richness),
    .groups = "drop"
  )
richness_qc <- cazyme_richness_df %>%
  group_by(metric) %>%
  summarise(
    n = n(),
    n_populations = n_distinct(Population),
    min_n_population = min(as.integer(table(factor(Population, levels = population_levels_mapping)))),
    n_levels = n_distinct(richness),
    modal_count = max(table(richness)),
    n_nonmodal = n - modal_count,
    keep = n_populations == length(population_levels_mapping) & min_n_population >= min_group_n & n_levels >= 2 & n_nonmodal >= 5,
    .groups = "drop"
  )

# Quasi-Poisson richness models with all three populations ----
extract_richness_contrasts <- function(fit) {
  emm <- emmeans::emmeans(fit, ~Population, df = df.residual(fit))
  out <- emmeans::contrast(emm, method = "pairwise", adjust = "none") %>% summary(infer = c(TRUE, TRUE)) %>% as.data.frame()
  statistic_name <- intersect(c("t.ratio", "z.ratio"), names(out))[1]
  lower_name <- intersect(c("lower.CL", "asymp.LCL"), names(out))[1]
  upper_name <- intersect(c("upper.CL", "asymp.UCL"), names(out))[1]

  tibble(
    comparison = str_replace(as.character(out$contrast), " - ", " vs "),
    estimate = as.numeric(out$estimate),
    std.error = as.numeric(out$SE),
    statistic = if (!is.na(statistic_name)) as.numeric(out[[statistic_name]]) else NA_real_,
    df = if ("df" %in% names(out)) as.numeric(out$df) else Inf,
    p_value = as.numeric(out$p.value),
    conf.low = if (!is.na(lower_name)) as.numeric(out[[lower_name]]) else NA_real_,
    conf.high = if (!is.na(upper_name)) as.numeric(out[[upper_name]]) else NA_real_
  )
}

richness_models <- cazyme_richness_df %>%
  semi_join(richness_qc %>% filter(keep), by = "metric") %>%
  mutate(Population = factor(Population, levels = population_levels_mapping)) %>%
  group_by(metric) %>%
  nest() %>%
  mutate(
    fit = map(data, ~glm(richness ~ Population, family = quasipoisson(link = "log"), data = .x, control = glm.control(maxit = 100))),
    converged = map_lgl(fit, ~isTRUE(.x$converged) && all(is.finite(coef(.x)))),
    dispersion = map_dbl(fit, ~summary(.x)$dispersion),
    p_population = map_dbl(fit, ~as.numeric(drop1(.x, test = "F")["Population", "Pr(>F)"])),
    pairwise = map(fit, extract_richness_contrasts)
  ) %>%
  ungroup() %>%
  mutate(q_population = p.adjust(p_population, method = "BH"))

cazyme_richness_results <- richness_models %>%
  filter(converged) %>%
  select(metric, dispersion, p_population, q_population, pairwise) %>%
  unnest(pairwise) %>%
  group_by(metric) %>%
  mutate(q_value = p.adjust(p_value, method = "BH")) %>%
  ungroup() %>%
  mutate(
    ratio_population_1_vs_2 = exp(estimate),
    log2_ratio_population_1_vs_2 = estimate / log(2),
    log2_ratio_lo = conf.low / log(2),
    log2_ratio_hi = conf.high / log(2),
    significant = !is.na(q_value) & q_value < 0.05
  )
audit_fits(richness_models, "metric", out("richness_fits.csv"))

# Load substrate annotations from CAZyme list 2 ----
cazy2_family <- openxlsx::read.xlsx(cazyme_annotation_file, sheet = 1, rowNames = FALSE) %>%
  transmute(
    annotation_type = str_extract(str_squish(Family), "^(GH|PL|CE)\\d+(?:_\\d+)?"),
    substrate = str_squish(Substrate_high_level)) %>%
  mutate(parent_family = str_extract(annotation_type, "^(GH|PL|CE)\\d+")) %>%
  filter(
    !is.na(annotation_type),
    !is.na(parent_family),
    !is.na(substrate),
    substrate != "") %>%
  distinct()

cazy2_category <- openxlsx::read.xlsx(cazyme_annotation_file, sheet = 2, rowNames = FALSE) %>%
  transmute(
    substrate = str_squish(Substrate_high_level),
    substrate_class = str_squish(Broad_categories)
  ) %>%
  mutate(
    substrate_class = if_else(substrate_class == "HMO", "host glycan", substrate_class),
    substrate_class = if_else(substrate_class == "pectin/hemicellulose-associated glycan", "plant cell-wall glycan", substrate_class),
    substrate_class = if_else(substrate_class == "cellulose-associated glycan", "plant cell-wall glycan", substrate_class)
    ) %>%
  filter(
    !is.na(substrate),
    !is.na(substrate_class),
    substrate_class %in% substrate_levels_mapping
  ) %>%
  distinct()

# Assign substrates only to detected GH, PL and CE profiles.
detected_catalytic_types <- gene_family_catalytic %>%
  filter(gene %in% rownames(gene_numreads_mapping)) %>%
  transmute(cazyme_type = family, parent_family = cazyme_family) %>%
  distinct() %>%
  filter(cazyme_type %in% rownames(cazyme_type_detected))

stopifnot(!anyDuplicated(detected_catalytic_types$cazyme_type))
rm(gene_numreads_mapping, gene_type_matrix, gene_type_map)

# Use exact type or subfamily annotations when available ----
exact_type_substrate <- detected_catalytic_types %>%
  inner_join(cazy2_family %>% select(annotation_type, substrate), by = c("cazyme_type" = "annotation_type")) %>%
  mutate(mapping_source = "Exact type")

# For types without exact annotations, inherit the parent-family annotation ----
types_with_exact_annotation <- exact_type_substrate %>%
  distinct(cazyme_type)

parent_annotations <- cazy2_family %>%
  filter(annotation_type == parent_family) %>%
  select(parent_annotation = annotation_type, substrate) %>%
  distinct()

parent_fallback_substrate <- detected_catalytic_types %>%
  anti_join(types_with_exact_annotation, by = "cazyme_type") %>%
  inner_join(parent_annotations, by = c("parent_family" = "parent_annotation"), relationship = "many-to-many") %>%
  mutate(mapping_source = "Parent-family fallback") %>%
  distinct(cazyme_type, parent_family, substrate, mapping_source)

# Convert annotations to broad substrate classes ----
type_substrate_all <- bind_rows(exact_type_substrate, parent_fallback_substrate) %>%
  inner_join(cazy2_category, by = "substrate") %>%
  distinct(cazyme_type, parent_family, substrate_class, mapping_source)

# Retain types mapping to one unambiguous broad substrate class ----
type_substrate_summary <- type_substrate_all %>%
  group_by(cazyme_type, parent_family) %>%
  summarise(
    n_substrate_classes = n_distinct(substrate_class),
    substrate_candidate = paste(sort(unique(substrate_class)), collapse = ";"),
    mapping_source = first(mapping_source),
    .groups = "drop")

cazyme_substrate_ambiguous <- type_substrate_summary %>%
  filter(n_substrate_classes > 1)

informative_type_map <- type_substrate_summary %>%
  filter(n_substrate_classes == 1, substrate_candidate %in% substrate_levels_mapping) %>%
  transmute(
    cazyme_type,
    parent_family,
    substrate_class = substrate_candidate,
    mapping_source
  )

stopifnot(!anyDuplicated(informative_type_map$cazyme_type))

# Check annotation coverage ----
substrate_mapping_qc <- detected_catalytic_types %>%
  left_join(informative_type_map %>% select(cazyme_type, substrate_class, mapping_source), by = "cazyme_type") %>%
  mutate(mapping_status = case_when(!is.na(substrate_class) ~ "Assigned",
                                    cazyme_type %in% cazyme_substrate_ambiguous$cazyme_type ~ "Ambiguous",
                                    TRUE ~ "Unannotated")) %>%
  count(mapping_status, mapping_source, name = "n_types")

substrate_mapping_qc
write_tsv(substrate_mapping_qc, out("substrate_assignment_coverage.tsv"))
write_tsv(informative_type_map, out("type_to_substrate.tsv"))

# Substrate composition of informative CAZyme types ----
informative_types <- informative_type_map$cazyme_type

informative_type_detected <- cazyme_type_detected[informative_types, , drop = FALSE]

type_substrate_matrix <- sparseMatrix(i = match(informative_type_map$cazyme_type, informative_types),
                                      j = match(informative_type_map$substrate_class, substrate_levels_mapping),
                                      x = 1,
                                      dims = c(length(informative_types), length(substrate_levels_mapping)),
                                      dimnames = list(informative_types, substrate_levels_mapping))

substrate_type_counts <- as.matrix(t(type_substrate_matrix) %*% informative_type_detected)

total_informative_type_counts <- colSums(informative_type_detected)
stopifnot(identical(colnames(substrate_type_counts), names(total_informative_type_counts)),
          isTRUE(all.equal(colSums(substrate_type_counts), total_informative_type_counts, tolerance = 1e-8)))

# Construct the sample-level composition table ----
substrate_type_composition_df <- as.data.frame(t(substrate_type_counts), check.names = FALSE) %>%
  rownames_to_column("sample") %>%
  as_tibble() %>%
  pivot_longer(-sample, names_to = "substrate_class", values_to = "substrate_type_count") %>%
  mutate(total_informative_type_count = total_informative_type_counts[match(sample, names(total_informative_type_counts))]) %>%
  left_join(mapping_metadata %>% select(sample, Population), by = "sample") %>%
  mutate(
    other_informative_type_count = total_informative_type_count - substrate_type_count,
    substrate_type_fraction = substrate_type_count / total_informative_type_count,
    substrate_type_percent = 100 * substrate_type_fraction,
    Population = factor(Population, levels = population_levels_mapping),
    substrate_class = factor(substrate_class, levels = substrate_levels_mapping)
  ) %>%
  filter(total_informative_type_count > 0)

stopifnot(!anyDuplicated(substrate_type_composition_df[c("sample", "substrate_class")]))

# Composition QC: exclude a substrate from all comparisons if any population fails ----
composition_population_qc <- substrate_type_composition_df %>%
  group_by(substrate_class, Population) %>%
  summarise(
    n_samples = n(),
    n_focal_positive = sum(substrate_type_count > 0),
    n_complement_positive = sum(other_informative_type_count > 0),
    .groups = "drop"
  )

composition_response_qc <- substrate_type_composition_df %>%
  group_by(substrate_class) %>%
  summarise(
    n = n(),
    n_levels = n_distinct(round(substrate_type_fraction, 10)),
    modal_count = max(table(round(substrate_type_fraction, 10))),
    n_nonmodal = n - modal_count,
    .groups = "drop")

composition_substrate_qc <- composition_population_qc %>%
  group_by(substrate_class) %>%
  summarise(
    n_populations = n_distinct(Population),
    min_n_population = min(n_samples),
    min_focal_positive = min(n_focal_positive),
    min_complement_positive = min(n_complement_positive),
    .groups = "drop"
  ) %>%
  left_join(composition_response_qc, by = "substrate_class") %>%
  mutate(
    keep = n_populations == length(population_levels_mapping) &
      min_n_population >= min_group_n &
      n_levels >= 2 &
      n_nonmodal >= 5 &
      min_focal_positive >= min_positive &
      min_complement_positive >= min_positive
  )

# Hadza versus Nepal and Hadza versus US composition models ----
composition_pair_df <- crossing(
  substrate_type_composition_df %>% semi_join(composition_substrate_qc %>% filter(keep), by = "substrate_class"),
  comparison_definitions
) %>%
  filter(as.character(Population) == "Hadza" | as.character(Population) == other_population)

extract_hadza_composition_contrast <- function(fit) {
  out <- broom::tidy(fit) %>% filter(str_detect(term, "^Population")) %>% slice(1)
  critical <- qt(0.975, df = df.residual(fit))

  tibble(
    estimate = -out$estimate,
    std.error = out$std.error,
    statistic = -out$statistic,
    df = df.residual(fit),
    p_value = out$p.value,
    conf.low = -out$estimate - critical * out$std.error,
    conf.high = -out$estimate + critical * out$std.error
  )
}

composition_models <- composition_pair_df %>%
  group_by(substrate_class, comparison, other_population) %>%
  nest() %>%
  mutate(model_data = map2(data, other_population, ~.x %>% mutate(Population = factor(as.character(Population), levels = c("Hadza", .y)))),
         fit = map(model_data, ~glm(cbind(substrate_type_count, other_informative_type_count) ~ Population, family = quasibinomial(link = "logit"), data = .x)),
         converged = map_lgl(fit, ~isTRUE(.x$converged) && all(is.finite(coef(.x)))),
         result = map2(fit, converged, ~if (.y) {
           extract_hadza_composition_contrast(.x)
         } else {tibble()
         })) %>%
  ungroup()
audit_fits(composition_models, c("substrate_class", "comparison"), out("composition_fits.csv"))
substrate_type_composition_results <- composition_models %>%
  filter(converged) %>%
  select(substrate_class, comparison, other_population, result) %>%
  unnest(result) %>%
  group_by(comparison) %>%
  mutate(q_value = p.adjust(p_value, method = "BH")) %>%
  ungroup() %>%
  mutate(
    log2_odds_ratio_hadza_vs_other = estimate / log(2),
    odds_ratio_hadza_vs_other = exp(estimate),
    log2_odds_ratio_lo = conf.low / log(2),
    log2_odds_ratio_hi = conf.high / log(2),
    significant = !is.na(q_value) & q_value < 0.05
  )

substrate_type_composition_complete <- expand_grid(
  substrate_class = substrate_levels_mapping,
  comparison = comparison_definitions$comparison
) %>%
  left_join(comparison_definitions, by = "comparison") %>%
  left_join(composition_substrate_qc %>% select(substrate_class, keep), by = "substrate_class") %>%
  left_join(substrate_type_composition_results, by = c("substrate_class", "comparison", "other_population")) %>%
  mutate(
    keep = coalesce(keep, FALSE),
    tested = keep & !is.na(p_value),
    exclusion_reason = case_when(
      !keep ~ "Substrate did not meet the QC criteria in all three populations",
      keep & !tested ~ "Model did not produce an estimable result",
      TRUE ~ NA_character_
    )
  )

# Summaries and output ----
substrate_type_composition_summary <- substrate_type_composition_df %>%
  group_by(substrate_class, Population) %>%
  summarise(
    n_samples = n(),
    mean_type_count = mean(substrate_type_count),
    sd_type_count = sd(substrate_type_count),
    median_type_count = median(substrate_type_count),
    iqr_type_count = IQR(substrate_type_count),
    mean_percent = mean(substrate_type_percent),
    median_percent = median(substrate_type_percent),
    detection_prevalence = mean(substrate_type_count > 0),
    .groups = "drop"
  )

write_tsv(cazyme_richness_summary, paste0(output_prefix, "_richness_summary.tsv"))
write_tsv(richness_qc, paste0(output_prefix, "_richness_QC.tsv"))
write_tsv(cazyme_richness_results, paste0(output_prefix, "_richness_stats.tsv"))
write_tsv(composition_population_qc, paste0(output_prefix, "_substrate_composition_population_QC.tsv"))
write_tsv(composition_substrate_qc, paste0(output_prefix, "_substrate_composition_QC.tsv"))
write_tsv(substrate_type_composition_summary, paste0(output_prefix, "_substrate_composition_summary.tsv"))
write_tsv(substrate_type_composition_complete, paste0(output_prefix, "_substrate_composition_stats.tsv"))

# Richness visualization ----
cazyme_richness_df2 <- cazyme_richness_df %>%
  mutate(metric = case_when(metric == "Detected CAZyme reference genes" ~ "CAZyme gene counts",
                            metric == "Detected CAZyme types" ~ "CAZyme types"))

p_cazyme_richness <- ggplot(cazyme_richness_df2, aes(x = Population, y = richness, fill = Population, color = Population)) +
  geom_boxplot(width = 0.55, color = "black", alpha = 0.65, outlier.shape = NA) +
  geom_jitter(width = 0.15, height = 0, size = 1.5, alpha = 0.6) +
  facet_wrap(~metric, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = population_colors_mapping, guide = "none") +
  scale_color_manual(values = population_colors_mapping, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
  labs(x = NULL, y = "Metagenomic CAZyme richness", title = NULL) +
  expand_limits(y = 0) +
  theme_classic() +
  theme(axis.title.y = element_text(size = rel(1.3), color = "black"),
        axis.text.y = element_text(size = rel(1.4), color = "black"),
        axis.text.x = element_text(size = rel(1.4), angle = 45, hjust = 1, color = "black"),
        axis.ticks.x = element_blank(),
        strip.text = element_text(size = rel(1.3), color = "black"),
        strip.background = element_blank())
ggsave(paste0(output_prefix, "_richness.pdf"), p_cazyme_richness, width = 5, height = 4, useDingbats = FALSE)

# Forest plot of substrate composition effects ----
composition_forest_df <- substrate_type_composition_complete %>%
  filter(
    keep,
    tested,
    is.finite(log2_odds_ratio_hadza_vs_other),
    is.finite(log2_odds_ratio_lo),
    is.finite(log2_odds_ratio_hi)
  ) %>%
  mutate(
    substrate_label = factor(
      substrate_labels_mapping[as.character(substrate_class)],
      levels = rev(unname(substrate_labels_mapping))
    ),
    comparison = factor(
      comparison,
      levels = c("Hadza vs Nepal", "Hadza vs US")
    ),
    significance = case_when(
      q_value < 0.001 ~ "***",
      q_value < 0.01 ~ "**",
      q_value < 0.05 ~ "*",
      p_value < 0.05 ~ "\u2020",
      TRUE ~ ""
    ),
    point_status = case_when(
      q_value < 0.05 & log2_odds_ratio_hadza_vs_other > 0 ~ "Hadza (BH-adjusted)",
      q_value < 0.05 & other_population == "Nepal" & log2_odds_ratio_hadza_vs_other < 0 ~ "Nepal (BH-adjusted)",
      q_value < 0.05 & other_population == "US" & log2_odds_ratio_hadza_vs_other < 0 ~ "US (BH-adjusted)",
      p_value < 0.05 & log2_odds_ratio_hadza_vs_other > 0 ~ "Hadza (nominal)",
      p_value < 0.05 & other_population == "Nepal" & log2_odds_ratio_hadza_vs_other < 0 ~ "Nepal (nominal)",
      p_value < 0.05 & other_population == "US" & log2_odds_ratio_hadza_vs_other < 0 ~ "US (nominal)",
      TRUE ~ "Not significant"
    ),
    point_status = factor(point_status, levels = c("Hadza (BH-adjusted)", "Hadza (nominal)", "Nepal (BH-adjusted)", "Nepal (nominal)", "US (BH-adjusted)", "US (nominal)", "Not significant"))
  )
p_substrate_type_forest <- ggplot(
  composition_forest_df,
  aes(x = log2_odds_ratio_hadza_vs_other, y = substrate_label)
) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.45, color = "grey55") +
  geom_errorbar(
    aes(xmin = log2_odds_ratio_lo, xmax = log2_odds_ratio_hi),
    orientation = "y",
    width = 0.15,
    linewidth = 0.65,
    color = "grey40"
  ) +
  geom_point(
    aes(fill = point_status),
    shape = 21,
    size = 3.5,
    color = "black",
    stroke = 0.45
  ) +
  geom_text(
    aes(label = significance),
    nudge_y = 0.22,
    size = 3.5,
    fontface = "bold"
  ) +
  facet_wrap(~comparison, nrow = 1, scales = "free_x") +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 5)) +
  scale_fill_manual(
    name = "Higher representation",
    values = c(
      "Hadza (BH-adjusted)" = "#E69F00",
      "Nepal (BH-adjusted)" = "#9467BD",
      "US (BH-adjusted)" = "#0072B2",
      "Hadza (nominal)" = "#F3E5AB",
      "Nepal (nominal)" = "#C8B8DF", "US (nominal)" = "#ACD9F0",
      "Not significant" = "white"),
    breaks = c("Hadza (BH-adjusted)",  "Hadza (nominal)", "Nepal (BH-adjusted)", "Nepal (nominal)", "US (BH-adjusted)", "US (nominal)", "Not significant")) +
  labs(
    x = expression(log[2]*" odds ratio for substrate representation"),
    y = NULL,
    title = NULL
  ) +
  theme_classic() +
  theme(axis.title.x = element_text(size = rel(1.3), color = "black"),
        axis.text.y = element_text(size = rel(1.4), color = "black"),
        axis.text.x = element_text(size = rel(1.4), color = "black"),
        axis.ticks.y = element_blank(),
        strip.text = element_text(size = rel(1.3), color = "black"),
        legend.text = element_text(size = rel(1.3), color=1),
        legend.title = element_text(size = rel(1.3), color=1),
        strip.background = element_blank())
ggsave(paste0(output_prefix, "_substrate_composition.pdf"), p_substrate_type_forest, width = 9, height = 4, useDingbats = FALSE, encoding = "WinAnsi.enc")

# One model per type across all three populations. Use Hadza as the reference.
# The pooled 5-present and 5-absent rule applies to models only.
names(dimnames(cazyme_type_detected)) <- c("Var1", "Var2")
cazyme_type_long <- as.data.frame(as.table(cazyme_type_detected), responseName = "detected", stringsAsFactors = FALSE) %>%
  transmute(cazyme_type = as.character(Var1), sample = as.character(Var2), detected = as.integer(detected)) %>%
  left_join(mapping_metadata %>% select(sample, Population), by = "sample") %>%
  mutate(Population = factor(Population, levels = population_levels_mapping))

stopifnot(
  !anyDuplicated(cazyme_type_long[c("cazyme_type", "sample")]),
  all(cazyme_type_long$detected %in% c(0L, 1L)),
  !anyNA(cazyme_type_long$Population)
)

# Apply type-level QC
cazyme_type_qc <- cazyme_type_long %>%
  group_by(cazyme_type) %>%
  summarise(
    n = n(),
    n_populations = n_distinct(Population),
    min_n_population = min(as.integer(table(factor(Population, levels = population_levels_mapping)))),
    n_levels = n_distinct(detected),
    modal_count = max(table(detected)),
    n_nonmodal = n - modal_count,
    keep = n_populations == length(population_levels_mapping) & min_n_population >= min_group_n & n_levels == 2 & n_nonmodal >= 5,
    .groups = "drop"
  )

# Fit one bias-reduced logistic model per type

cazyme_type_models <- cazyme_type_long %>%
  semi_join(cazyme_type_qc %>% filter(keep), by = "cazyme_type") %>%
  group_by(cazyme_type) %>%
  nest() %>%
  mutate(
    fit = map(data, ~glm(detected ~ Population, family = binomial(link = "logit"), data = .x, method = brglm2::brglmFit, type = "AS_mean")),
    converged = map_lgl(fit, ~isTRUE(.x$converged) && all(is.finite(coef(.x)))),
    coefficients = map(fit, broom::tidy)
  ) %>%
  ungroup()
audit_fits(cazyme_type_models, "cazyme_type", out("type_fits.csv"))
cazyme_type_effects <- cazyme_type_models %>%
  filter(converged) %>%
  select(cazyme_type, coefficients) %>%
  unnest(coefficients) %>%
  filter(term %in% c("PopulationNepal", "PopulationUS")) %>%
  mutate(
    other_population = str_remove(term, "^Population"),
    comparison = paste("Hadza vs", other_population),
    estimate_log_odds = -estimate,
    estimate_log2_odds = -estimate / log(2),
    statistic = -statistic,
    conf.low_log2 = (-estimate - qnorm(0.975) * std.error) / log(2),
    conf.high_log2 = (-estimate + qnorm(0.975) * std.error) / log(2),
    p_value = p.value
  ) %>%
  group_by(other_population) %>%
  mutate(q_value = p.adjust(p_value, method = "BH")) %>%
  ungroup()

# Reshape the two comparisons

cazyme_type_agreement <- cazyme_type_effects %>%
  select(cazyme_type, other_population, estimate_log2_odds, p_value, q_value) %>%
  pivot_wider(names_from = other_population, values_from = c(estimate_log2_odds, p_value, q_value), names_glue = "{.value}_{other_population}") %>%
  drop_na(estimate_log2_odds_Nepal, estimate_log2_odds_US) %>%
  mutate(
    sig_score = (-log10(pmax(q_value_US, 1e-300)) - log10(pmax(q_value_Nepal, 1e-300))) / 2,
    group = case_when(
      q_value_US < 0.05 & q_value_Nepal < 0.05 & estimate_log2_odds_US > 0 & estimate_log2_odds_Nepal > 0 ~ "Higher in Hadza",
      q_value_US < 0.05 & q_value_Nepal < 0.05 & estimate_log2_odds_US < 0 & estimate_log2_odds_Nepal < 0 ~ "Lower in Hadza",
      TRUE ~ "Other"
    )
  )

cazyme_type_labels <- cazyme_type_agreement %>%
  filter(group != "Other") %>%
  mutate(max_effect = pmax(abs(estimate_log2_odds_US), abs(estimate_log2_odds_Nepal))) %>%
  slice_max(max_effect, n = 20, with_ties = FALSE)

p_cazyme_type_agreement <- ggplot(
  cazyme_type_agreement,
  aes(x = estimate_log2_odds_US, y = estimate_log2_odds_Nepal, color = group, size = sig_score)
) +
  geom_hline(yintercept = 0, linetype = 2, color = "grey60") +
  geom_vline(xintercept = 0, linetype = 2, color = "grey60") +
  geom_abline(intercept = 0, slope = 1, linetype = 3, color = "grey75") +
  geom_point(alpha = 0.7) +
  ggrepel::geom_text_repel(
    data = cazyme_type_labels,
    aes(label = cazyme_type),
    size = 3,
    seed = 1, max.overlaps = 30,
    color = "black"
  ) +
  scale_color_manual(
    values = c(
      "Higher in Hadza" = "#E69F00",
      "Lower in Hadza" = "#0072B2",
      "Other" = "grey75"
    ),
    name = NULL
  ) +
  scale_size_continuous(name = expression("Mean "-log[10](Q)), range = c(1.5, 7)) +
  labs(
    x = expression(log[2]*" odds ratio for detection: Hadza vs US"),
    y = expression(log[2]*" odds ratio for detection: Hadza vs Nepal")
  ) +
  theme_classic()
ggsave(out("type_agreement.pdf"), p_cazyme_type_agreement, width = 6, height = 4, useDingbats = FALSE)
write_tsv(cazyme_type_qc, out("type_qc.tsv"))
write_tsv(cazyme_type_agreement, out("type_agreement.tsv"))

# These comparisons share the Hadza reference. The correlation is descriptive.
concordance <- cor.test(cazyme_type_agreement$estimate_log2_odds_US, cazyme_type_agreement$estimate_log2_odds_Nepal, method = "pearson")
write_tsv(broom::tidy(concordance) %>% mutate(n_types = nrow(cazyme_type_agreement)), out("pearson.tsv"))

writeLines(capture.output(sessionInfo()), out("sessionInfo.txt"))
