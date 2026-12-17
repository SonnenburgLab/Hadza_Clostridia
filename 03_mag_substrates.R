# Absolute substrate-associated protein counts, plant totals and type-specific copy counts
source("R/common.R")
check_packages(c("openxlsx", "patchwork", "scales"))
library(patchwork)
out <- output_files("mag_substrates")
lookup <- input("CAZyme_substrate_list2.xlsx")
check_lookup(lookup)
source("R/mag_profiles.R")
substrate_levels <- c(
  "plant cell-wall glycan",
  "fructan",
  "starch-associated glycan",
  "fungal glycan",
  "host glycan",
  "algal glycan"
)
# Load substrate annotations ----
cazy_family_substrate <- openxlsx::read.xlsx(lookup, sheet = 1, rowNames = FALSE) %>%
  transmute(annotation_type = str_extract(str_squish(Family), "^(GH|PL|CE)\\d+(?:_\\d+)?"),
            substrate = str_squish(Substrate_high_level)) %>%
  mutate(parent_family = str_extract(annotation_type, "^(GH|PL|CE)\\d+")) %>%
  filter(!is.na(annotation_type), !is.na(parent_family), !is.na(substrate), substrate != "") %>%
  distinct()

cazy_substrate_category <- openxlsx::read.xlsx(lookup, sheet = 2, rowNames = FALSE) %>%
  transmute(substrate = str_squish(Substrate_high_level),
            substrate_class = str_squish(Broad_categories)) %>%
  mutate(substrate_class = case_when(
    substrate_class == "HMO" ~ "host glycan",
    substrate_class %in% c("pectin/hemicellulose-associated glycan", "cellulose-associated glycan") ~ "plant cell-wall glycan",
    TRUE ~ substrate_class
  )) %>%
  filter(!is.na(substrate), !is.na(substrate_class), substrate_class %in% substrate_levels) %>%
  distinct()

cazy_reference <- cazy_family_substrate %>%
  inner_join(cazy_substrate_category, by = "substrate") %>%
  distinct(annotation_type, parent_family, substrate_class)

# Extract GH, PL, and CE types from each intact protein architecture ----
architecture_component_base <- cazyme_proteins %>%
  filter(!is.na(HMMER), HMMER != "-") %>%
  distinct(HMMER) %>%
  transmute(CAZyme_architecture = HMMER,
            cazyme_type = str_split(HMMER, fixed("+"))) %>%
  unnest(cazyme_type) %>%
  mutate(cazyme_type = str_squish(cazyme_type),
         parent_family = str_extract(cazyme_type, "^(GH|PL|CE)\\d+")) %>%
  filter(str_detect(cazyme_type, "^(GH|PL|CE)\\d+(?:_\\d+)?$"),
         !is.na(parent_family)) %>%
  distinct(CAZyme_architecture, cazyme_type, parent_family)

# Use exact family or subfamily annotations when available ----
types_with_exact_annotation <- cazy_family_substrate %>%
  distinct(annotation_type)

exact_type_substrate <- architecture_component_base %>%
  distinct(cazyme_type, parent_family) %>%
  inner_join(cazy_reference %>% select(annotation_type, substrate_class),
             by = c("cazyme_type" = "annotation_type")) %>%
  mutate(annotation_source = "Exact type")

# Otherwise, inherit the parent-family annotation ----
parent_annotations <- cazy_reference %>%
  filter(annotation_type == parent_family) %>%
  transmute(parent_annotation = annotation_type, substrate_class) %>%
  distinct()

parent_fallback_substrate <- architecture_component_base %>%
  distinct(cazyme_type, parent_family) %>%
  anti_join(types_with_exact_annotation, by = c("cazyme_type" = "annotation_type")) %>%
  inner_join(parent_annotations, by = c("parent_family" = "parent_annotation"), relationship = "many-to-many") %>%
  mutate(annotation_source = "Parent-family fallback") %>%
  distinct(cazyme_type, parent_family, substrate_class, annotation_source)

type_substrate_all <- bind_rows(exact_type_substrate, parent_fallback_substrate) %>%
  distinct(cazyme_type, parent_family, substrate_class, annotation_source)

# Determine whether each GH, PL, or CE type has one broad substrate class ----
type_substrate_summary <- architecture_component_base %>%
  distinct(cazyme_type, parent_family) %>%
  left_join(
    type_substrate_all %>%
      group_by(cazyme_type, parent_family) %>%
      summarise(n_substrate_classes = n_distinct(substrate_class),
                substrate_candidate = paste(sort(unique(substrate_class)), collapse = ";"),
                annotation_source = first(annotation_source),
                .groups = "drop"),
    by = c("cazyme_type", "parent_family")
  ) %>%
  mutate(n_substrate_classes = replace_na(n_substrate_classes, 0L),
         substrate_class = if_else(n_substrate_classes == 1, substrate_candidate, NA_character_))

# Assign each protein architecture to one broad substrate class ----
architecture_substrate_map <- architecture_component_base %>%
  left_join(type_substrate_summary, by = c("cazyme_type", "parent_family")) %>%
  group_by(CAZyme_architecture) %>%
  summarise(
    n_components = n_distinct(cazyme_type),
    n_catalytic_components = n_distinct(cazyme_type),
    n_informative_catalytic = n_distinct(cazyme_type[n_substrate_classes == 1]),
    n_ambiguous_catalytic = n_distinct(cazyme_type[n_substrate_classes > 1]),
    n_catalytic_substrate_classes = n_distinct(substrate_class, na.rm = TRUE),
    catalytic_candidate = paste(sort(unique(na.omit(substrate_class))), collapse = ";"),
    catalytic_families = paste(sort(unique(cazyme_type)), collapse = "+"),
    annotation_sources = paste(sort(unique(na.omit(annotation_source))), collapse = ";"),
    .groups = "drop"
  ) %>%
  mutate(
    substrate_class = case_when(
      n_ambiguous_catalytic > 0 ~ NA_character_,
      n_catalytic_substrate_classes > 1 ~ NA_character_,
      n_catalytic_substrate_classes == 1 ~ catalytic_candidate,
      TRUE ~ NA_character_
    ),
    mapping_source = case_when(
      n_ambiguous_catalytic > 0 ~ "Excluded",
      n_catalytic_substrate_classes > 1 ~ "Excluded",
      n_catalytic_substrate_classes == 1 ~ "Catalytic domain",
      TRUE ~ "None"
    ),
    mapping_status = case_when(
      n_ambiguous_catalytic > 0 ~ "Ambiguous catalytic type",
      n_catalytic_substrate_classes > 1 ~ "Conflicting catalytic domains",
      n_catalytic_substrate_classes == 1 ~ "Assigned from catalytic domain",
      TRUE ~ "Unannotated"
    )
  )

# The denominator is the set of distinct intact architectures with a GH, PL or CE component.
mapping_counts <- architecture_substrate_map %>% count(mapping_status, name = "n_types") %>%
  mutate(fraction = n_types / sum(n_types))
write.csv(mapping_counts, out("annotation_coverage.csv"), row.names = FALSE)

# Retain assigned GH/PL/CE architectures ----
architecture_substrate_map_f <- architecture_substrate_map %>%
  filter(mapping_source == "Catalytic domain", !is.na(substrate_class)) %>%
  select(CAZyme_architecture, substrate_class, mapping_source)

stopifnot(!anyDuplicated(architecture_substrate_map_f$CAZyme_architecture))

substrate_levels_available <- substrate_levels[
  substrate_levels %in% unique(architecture_substrate_map_f$substrate_class)
]
# One row per dbCAN HMMER-annotated protein ----
cazyme_protein_architectures <- cazyme_proteins %>%
  filter(!is.na(HMMER), HMMER != "-") %>%
  distinct(source, id, gene_row, .keep_all = TRUE) %>%
  transmute(source, id, gene_row, CAZyme_architecture = HMMER)

stopifnot(!anyDuplicated(cazyme_protein_architectures[c("source", "id", "gene_row")]))

# connect the proteins to their substrate assignments

cazyme_protein_substrate <- cazyme_protein_architectures %>%
  inner_join(architecture_substrate_map_f, by = "CAZyme_architecture")

stopifnot(!anyDuplicated(cazyme_protein_substrate[c("source", "id", "gene_row")]),
          !anyNA(cazyme_protein_substrate$substrate_class))

# Assign proteins to substrate categories ----
genome_substrate_proteins <- cazyme_protein_substrate %>%
  filter(id %in% cazyme_metadata$id) %>%
  distinct(source, id, gene_row, .keep_all = TRUE)

stopifnot(!anyDuplicated(genome_substrate_proteins[c("source", "id", "gene_row")]),
          !anyNA(genome_substrate_proteins$substrate_class))

genome_substrate_counts <- genome_substrate_proteins %>%
  count(id, substrate_class, name = "substrate_protein_count")

genome_informative_counts <- genome_substrate_proteins %>%
  count(id, name = "total_informative_cazyme_protein_count")

# Include zero counts before model QC.
substrate_df <- expand_grid(cazyme_metadata, substrate_class = substrate_levels_available) %>%
  left_join(genome_substrate_counts, by = c("id", "substrate_class")) %>%
  left_join(genome_informative_counts, by = "id") %>%
  mutate(substrate_class = factor(substrate_class, levels = substrate_levels),
         substrate_protein_count = replace_na(substrate_protein_count, 0L),
         total_informative_cazyme_protein_count = replace_na(total_informative_cazyme_protein_count, 0L),
         other_substrate_protein_count = total_informative_cazyme_protein_count - substrate_protein_count)
stopifnot(all(substrate_df$substrate_protein_count <= substrate_df$total_informative_cazyme_protein_count),
          all(substrate_df$other_substrate_protein_count >= 0))

# Check
substrate_count_check <- substrate_df %>%
  group_by(id) %>%
  summarise(sum_substrate_counts = sum(substrate_protein_count),
            total_informative_count = first(total_informative_cazyme_protein_count),
            .groups = "drop")

stopifnot(all(substrate_count_check$sum_substrate_counts == substrate_count_check$total_informative_count))

# QC ----
qc_substrate <- substrate_df %>%
  group_by(Species, substrate_class) %>%
  summarise(
    n = n(),
    n_pop = n_distinct(population),
    min_n_pop = min(as.integer(table(factor(population, levels = population_levels)))),
    n_absolute_levels = n_distinct(substrate_protein_count),
    absolute_modal_count = max(table(substrate_protein_count)),
    absolute_nonmodal = n - absolute_modal_count,
    .groups = "drop"
  ) %>%
  mutate(
    keep_absolute = n_pop == length(population_levels) &
      min_n_pop >= min_per_population &
      n_absolute_levels >= 2 &
      absolute_nonmodal >= min_nonmodal
  )

# Absolute substrate-associated protein counts ----
substrate_absolute_f <- substrate_df %>%
  semi_join(qc_substrate %>% filter(keep_absolute), by = c("Species", "substrate_class"))

substrate_absolute_models <- substrate_absolute_f %>%
  group_by(Species, substrate_class) %>%
  nest() %>%
  mutate(
    n = map_int(data, nrow),
    fit = map(data, ~tryCatch(glm(substrate_protein_count ~ population + Completeness + Contamination, family = quasipoisson(link = "log"), data = .x, control = glm.control(maxit = 100)), error = function(e) NULL)),
    converged = map_lgl(fit, ~!is.null(.x) && isTRUE(.x$converged) && all(is.finite(coef(.x)))),
    dispersion = map_dbl(fit, ~if (is.null(.x) || !isTRUE(.x$converged)) NA_real_ else summary(.x)$dispersion),
    p_pop = map_dbl(fit, ~{
      if (is.null(.x) || !isTRUE(.x$converged)) return(NA_real_)
      test <- tryCatch(drop1(.x, test = "F"), error = function(e) NULL)
      if (is.null(test) || !"population" %in% rownames(test)) return(NA_real_)
      as.numeric(test["population", "Pr(>F)"])
    }),
    weighted_contrast = map2(fit, data, ~{
      if (is.null(.x) || !isTRUE(.x$converged)) return(tibble())

      newdata <- tibble(population = factor(population_levels, levels = population_levels), Completeness = median(.y$Completeness, na.rm = TRUE), Contamination = median(.y$Contamination, na.rm = TRUE))
      X <- model.matrix(delete.response(terms(.x)), newdata, contrasts.arg = .x$contrasts)
      eta <- as.numeric(X %*% coef(.x))
      adjusted_count <- exp(eta)

      population_n <- as.numeric(table(factor(.y$population, levels = population_levels)))
      nonhadza_weights <- population_n
      nonhadza_weights[population_levels == "Hadza"] <- 0
      nonhadza_weights <- nonhadza_weights/sum(nonhadza_weights)

      hadza_index <- which(population_levels == "Hadza")
      adjusted_hadza <- adjusted_count[hadza_index]
      adjusted_nonhadza <- sum(nonhadza_weights * adjusted_count)
      log_ratio <- log(adjusted_hadza/adjusted_nonhadza)

      nonhadza_gradient_weights <- nonhadza_weights * adjusted_count/adjusted_nonhadza
      gradient <- as.numeric(X[hadza_index, ] - colSums(sweep(X, 1, nonhadza_gradient_weights, "*")))
      variance <- as.numeric(t(gradient) %*% vcov(.x) %*% gradient)
      standard_error <- sqrt(max(variance, 0))
      df <- df.residual(.x)
      statistic <- log_ratio/standard_error
      p_value <- 2 * pt(abs(statistic), df = df, lower.tail = FALSE)
      critical_value <- qt(0.975, df = df)

      tibble(
        adjusted_hadza_count = adjusted_hadza,
        adjusted_nonhadza_count = adjusted_nonhadza,
        difference_hadza_minus_nonhadza = adjusted_hadza - adjusted_nonhadza,
        ratio_hadza_vs_nonhadza = exp(log_ratio),
        log2_ratio_hadza_vs_nonhadza = log_ratio/log(2),
        log2_ratio_lo = (log_ratio - critical_value * standard_error)/log(2),
        log2_ratio_hi = (log_ratio + critical_value * standard_error)/log(2),
        p_weighted = p_value,
        weight_North_America = nonhadza_weights[population_levels == "North America"],
        weight_Europe = nonhadza_weights[population_levels == "Europe"],
        weight_Asia = nonhadza_weights[population_levels == "Asia"]
      )
    })
  ) %>%
  ungroup() %>%
  mutate(
    q_pop = p.adjust(p_pop, method = "BH")
  )

substrate_absolute_results <- substrate_absolute_models %>%
  filter(converged) %>%
  select(Species, substrate_class, n, dispersion, p_pop, q_pop, weighted_contrast) %>%
  unnest(weighted_contrast) %>%
  mutate(
    q_weighted = p.adjust(p_weighted, method = "BH"),
    direction = case_when(
      log2_ratio_hadza_vs_nonhadza > 0 ~ "Higher protein count in Hadza",
      log2_ratio_hadza_vs_nonhadza < 0 ~ "Lower protein count in Hadza",
      TRUE ~ "Tie"
    ),
    is_sig = !is.na(q_weighted) & q_weighted < 0.05
  )
audit_fits(substrate_absolute_models, c("Species", "substrate_class"), out("substrate_fits.csv"))
write.csv(architecture_substrate_map, out("CAZyme_protein_substrate_mapping.csv"), row.names = FALSE)
write.csv(qc_substrate, out("CAZyme_substrate_protein_analysis_QC.csv"), row.names = FALSE)
write.csv(substrate_absolute_results, out("CAZyme_absolute_substrate_protein_counts.csv"), row.names = FALSE)

# All six substrate classes enter the analysis. The main heatmap displays five.
substrate_levels_main <- c("plant cell-wall glycan", "fructan", "starch-associated glycan", "fungal glycan", "host glycan")

substrate_labels <- c(
  "plant cell-wall glycan" = "Plant cell-wall",
  "fructan" = "Fructan",
  "starch-associated glycan" = "Starch",
  "fungal glycan" = "Fungal glycan",
  "host glycan" = "Host glycan"
)
species_order_substrate <- sort(unique(as.character(substrate_absolute_results$Species)))
substrate_template <- expand_grid(Species = species_order_substrate, substrate_class = substrate_levels_main) %>%
  mutate(
    Species = factor(Species, levels = species_order_substrate),
    substrate_class = factor(substrate_class, levels = substrate_levels_main),
    substrate_label = factor(substrate_labels[as.character(substrate_class)], levels = unname(substrate_labels)),
    substrate_group = case_when(
      substrate_class %in% c("plant cell-wall glycan", "fructan", "starch-associated glycan") ~ "Plant substrates",
      TRUE ~ "Other substrates"
    ),
    substrate_group = factor(substrate_group, levels = c("Plant substrates", "Other substrates"))
  )

# Absolute protein counts ----
plot_absolute <- substrate_template %>%
  left_join(
    substrate_absolute_results %>%
      transmute(Species = as.character(Species), substrate_class = as.character(substrate_class), absolute_effect = log2_ratio_hadza_vs_nonhadza, absolute_q = q_weighted),
    by = c("Species", "substrate_class")
  ) %>%
  mutate(
    tested = !is.na(absolute_q),
    significant = tested & absolute_q < 0.05,
    plot_value = case_when(!tested ~ NA_real_, significant ~ absolute_effect, TRUE ~ 0),
    significance = case_when(
      !tested ~ "",
      absolute_q < 0.001 ~ "***",
      absolute_q < 0.01 ~ "**",
      absolute_q < 0.05 ~ "*",
      TRUE ~ ""
    )
  )

absolute_values <- abs(plot_absolute$plot_value[is.finite(plot_absolute$plot_value) & plot_absolute$plot_value != 0])
absolute_limit <- if (length(absolute_values) > 0) unname(quantile(absolute_values, 0.95)) else 1

# Aggregate plant-polysaccharide-associated CAZyme protein count ----
available_substrates <- unique(as.character(substrate_df$substrate_class))

plant_source_categories <- c(
  "plant cell-wall glycan",
  "fructan",
  "starch-associated glycan"
)

stopifnot(all(plant_source_categories %in% available_substrates))

# Construct the aggregate count ----
plant_source_df <- substrate_df %>%
  mutate(substrate_class = as.character(substrate_class)) %>%
  filter(substrate_class %in% plant_source_categories) %>%
  group_by(
    id, Species, population,
    Completeness, Contamination
  ) %>%
  summarise(
    plant_wall_count = sum(
      substrate_protein_count[substrate_class == "plant cell-wall glycan"]
    ),
    fructan_count = sum(
      substrate_protein_count[substrate_class == "fructan"]
    ),
    starch_count = sum(
      substrate_protein_count[
        substrate_class == "starch-associated glycan"
      ]
    ),
    plant_polysaccharide_protein_count =
      plant_wall_count + fructan_count + starch_count,
    .groups = "drop"
  ) %>%
  mutate(
    population = factor(population, levels = population_levels)
  )

stopifnot(!anyDuplicated(plant_source_df$id))

# QC ----
qc_plant_source <- plant_source_df %>%
  group_by(Species) %>%
  summarise(
    n = n(),
    n_pop = n_distinct(population),
    min_n_pop = min(
      as.integer(
        table(factor(population, levels = population_levels))
      )
    ),
    n_levels = n_distinct(plant_polysaccharide_protein_count),
    modal_count = max(table(plant_polysaccharide_protein_count)),
    n_nonmodal = n - modal_count,
    n_nonzero = sum(plant_polysaccharide_protein_count > 0),
    keep =
      n_pop == length(population_levels) &
      min_n_pop >= min_per_population &
      n_levels >= 2 &
      n_nonmodal >= min_nonmodal,
    .groups = "drop"
  )

# Fit one quasi-poisson model per species

plant_source_f <- plant_source_df %>%
  semi_join(
    qc_plant_source %>% filter(keep),
    by = "Species"
  )

# Fit aggregate plant-source models ----
plant_source_models <- plant_source_f %>%
  group_by(Species) %>%
  nest() %>%
  mutate(
    n = map_int(data, nrow),
    fit = map(data, ~tryCatch(glm(plant_polysaccharide_protein_count ~ population + Completeness + Contamination, family = quasipoisson(link = "log"), data = .x, control = glm.control(maxit = 100)), error = function(e) NULL)),
    converged = map_lgl(fit, ~!is.null(.x) && isTRUE(.x$converged) && all(is.finite(coef(.x)))),
    dispersion = map_dbl(fit, ~if (is.null(.x) || !isTRUE(.x$converged)) NA_real_ else summary(.x)$dispersion),
    p_population = map_dbl(fit, ~{
      if (is.null(.x) || !isTRUE(.x$converged)) return(NA_real_)
      test <- tryCatch(drop1(.x, test = "F"), error = function(e) NULL)
      if (is.null(test) || !"population" %in% rownames(test)) return(NA_real_)
      as.numeric(test["population", "Pr(>F)"])
    })
  )
audit_fits(plant_source_models, "Species", out("plant_fits.csv"))

# Adjusted Hadza versus weighted non-Hadza contrast ----
plant_source_models <- plant_source_models %>%
  mutate(
    weighted_contrast = map2(fit, data, ~{
      if (is.null(.x) || !isTRUE(.x$converged)) return(tibble())

      newdata <- tibble(population = factor(population_levels, levels = population_levels), Completeness = median(.y$Completeness, na.rm = TRUE), Contamination = median(.y$Contamination, na.rm = TRUE))
      X <- model.matrix(delete.response(terms(.x)), newdata, contrasts.arg = .x$contrasts)
      beta <- coef(.x)
      adjusted_count <- exp(as.numeric(X %*% beta))

      population_n <- as.numeric(table(factor(.y$population, levels = population_levels)))
      nonhadza_weights <- population_n
      nonhadza_weights[population_levels == "Hadza"] <- 0
      nonhadza_weights <- nonhadza_weights/sum(nonhadza_weights)

      hadza_index <- which(population_levels == "Hadza")
      adjusted_hadza <- adjusted_count[hadza_index]
      adjusted_nonhadza <- sum(nonhadza_weights * adjusted_count)
      log_ratio <- log(adjusted_hadza/adjusted_nonhadza)

      nonhadza_gradient_weights <- nonhadza_weights * adjusted_count/adjusted_nonhadza
      gradient <- as.numeric(X[hadza_index, ] - colSums(sweep(X, 1, nonhadza_gradient_weights, "*")))
      variance <- as.numeric(t(gradient) %*% vcov(.x) %*% gradient)
      standard_error <- sqrt(max(variance, 0))
      residual_df <- df.residual(.x)
      statistic <- if (is.finite(standard_error) && standard_error > 0) log_ratio/standard_error else NA_real_
      p_value <- if (is.finite(statistic)) 2 * pt(abs(statistic), df = residual_df, lower.tail = FALSE) else NA_real_
      critical_value <- qt(0.975, df = residual_df)

      tibble(
        adjusted_hadza_count = adjusted_hadza,
        adjusted_nonhadza_count = adjusted_nonhadza,
        absolute_count_difference = adjusted_hadza - adjusted_nonhadza,
        count_ratio_hadza_vs_nonhadza = adjusted_hadza/adjusted_nonhadza,
        log2_ratio_hadza_vs_nonhadza = log_ratio/log(2),
        log2_ratio_lo = (log_ratio - critical_value * standard_error)/log(2),
        log2_ratio_hi = (log_ratio + critical_value * standard_error)/log(2),
        p_weighted = p_value,
        weight_North_America = nonhadza_weights[population_levels == "North America"],
        weight_Europe = nonhadza_weights[population_levels == "Europe"],
        weight_Asia = nonhadza_weights[population_levels == "Asia"]
      )
    })
  ) %>%
  ungroup() %>%
  mutate(q_population = p.adjust(p_population, method = "BH"))

# Final results ----
plant_source_results <- plant_source_models %>%
  filter(converged) %>%
  select(Species, n, dispersion, p_population, q_population, weighted_contrast) %>%
  unnest(weighted_contrast) %>%
  mutate(
    q_weighted = p.adjust(p_weighted, method = "BH"),
    direction = case_when(
      absolute_count_difference > 0 ~ "Hadza higher",
      absolute_count_difference < 0 ~ "Non-Hadza higher",
      TRUE ~ "Tie"
    ),
    significance = case_when(
      q_weighted < 0.001 ~ "***",
      q_weighted < 0.01 ~ "**",
      q_weighted < 0.05 ~ "*",
      TRUE ~ ""
    ),
    significant = !is.na(q_weighted) & q_weighted < 0.05
  )
write.csv(qc_plant_source, out("CAZyme_plant_polysaccharide_protein_count_QC.csv"), row.names = FALSE)
write.csv(plant_source_results, out("CAZyme_plant_polysaccharide_protein_count_results.csv"), row.names = FALSE)

# Order species by Hadza minus weighted non-Hadza absolute count difference ----
# Ascending factor levels place the largest positive difference at the top.

species_order_plant <- plant_source_results %>%
  filter(as.character(Species) %in% species_order_substrate) %>%
  arrange(absolute_count_difference) %>%
  pull(Species) %>%
  as.character()

plant_count_plot_df <- plant_source_results %>%
  filter(as.character(Species) %in% species_order_plant) %>%
  mutate(
    Species = factor(as.character(Species), levels = species_order_plant),
    larger_count = pmax(adjusted_hadza_count, adjusted_nonhadza_count),
    significance_x = larger_count * 1.15
  )

plant_count_points <- plant_count_plot_df %>%
  select(Species, adjusted_hadza_count, adjusted_nonhadza_count) %>%
  pivot_longer(c(adjusted_hadza_count, adjusted_nonhadza_count), names_to = "comparison_group", values_to = "adjusted_count") %>%
  mutate(
    comparison_group = recode(comparison_group, adjusted_hadza_count = "Hadza", adjusted_nonhadza_count = "Weighted non-Hadza"),
    comparison_group = factor(comparison_group, levels = c("Hadza", "Weighted non-Hadza"))
  )

plant_point_colors <- c("Hadza" = "#E69F00", "Weighted non-Hadza" = "#0072B2")

# Define log2-axis range and breaks ----
stopifnot(all(plant_count_points$adjusted_count > 0))

count_min <- min(plant_count_points$adjusted_count, na.rm = TRUE)
count_max <- max(plant_count_plot_df$significance_x, na.rm = TRUE)
count_lower <- 2^floor(log2(count_min))
count_upper <- 2^ceiling(log2(count_max))
count_breaks <- 2^(floor(log2(count_min)):ceiling(log2(count_max)))

# Plot ----
p_plant_absolute_count <- ggplot(plant_count_plot_df, aes(y = Species)) +
  geom_segment(aes(x = adjusted_nonhadza_count, xend = adjusted_hadza_count, yend = Species), color = "grey30", linewidth = 1, alpha = 0.8, lineend = "round") +
  geom_point(data = plant_count_points, aes(x = adjusted_count, fill = comparison_group), shape = 21, color = "black", stroke = 0.4, size = 3.2) +
  geom_text(data = plant_count_plot_df %>% filter(significance != ""), aes(x = significance_x, label = significance), size = 4.5, fontface = "bold", hjust = 0) +
  scale_fill_manual(name = NULL, values = plant_point_colors, breaks = c("Hadza", "Weighted non-Hadza")) +
  scale_x_continuous(
    trans = scales::transform_log2(),
    breaks = count_breaks,
    limits = c(count_lower, count_upper),
    labels = scales::label_number(accuracy = 1),
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  scale_y_discrete(limits = species_order_plant, drop = FALSE) +
  labs(x = "Adjusted plant-polysaccharide-associated\nCAZyme proteins per MAG (log2 scale)", y = NULL) +
  theme_classic() +
  theme(
    axis.title.x = element_text(size = rel(1.2), color = "black"),
    axis.text.x = element_text(size = rel(1.2), color = "black"),
    axis.text.y = element_text(size = rel(1.2), color = "black"),
    axis.ticks.y = element_blank(),
    panel.grid.minor = element_blank(),
    legend.text = element_text(size = rel(1.05), color = "black")
  )

# Apply the same species order to the heatmap ----
plot_absolute_aligned <- plot_absolute %>%
  mutate(Species = factor(as.character(Species), levels = species_order_plant)) %>%
  filter(!is.na(Species))

p_substrate_absolute_aligned <- ggplot(plot_absolute_aligned, aes(x = substrate_label, y = Species)) +
  geom_tile(aes(fill = plot_value), color = "black", linewidth = 0.3) +
  geom_text(aes(label = significance), size = 3, fontface = "bold") +
  facet_grid(. ~ substrate_group, scales = "free_x", space = "free_x", drop = TRUE) +
  scale_fill_gradient2(name = expression(log[2]*"(Hadza / weighted non-Hadza protein count)"), low = "#0072B2", mid = "#F7F7F7", high = "#E69F00", midpoint = 0, limits = c(-absolute_limit, absolute_limit), oob = scales::squish, na.value = "grey85") +
  scale_x_discrete(drop = TRUE, expand = expansion(mult = c(0, 0))) +
  scale_y_discrete(limits = species_order_plant, drop = FALSE) +
  labs(x = NULL, y = NULL) +
  theme_void() +
  theme(
    panel.grid = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_text(size = rel(1.2), angle = 45, hjust = 1, vjust = 1, color = "black"),
    axis.text.y = element_blank(),
    legend.title = element_text(size = rel(1.05), color = "black"),
    legend.text = element_text(size = rel(1.05), color = "black"),
    strip.text.x = element_text(size = rel(1.15), color = "black"),
    strip.background = element_rect(fill = "white", color = "white"),
    plot.title = element_text(size = rel(1.2), hjust = 0.5, color = "black")
  )

# Combine: aggregate absolute count on the left and heatmap on the right ----
p_plant_count_heatmap <- p_plant_absolute_count + p_substrate_absolute_aligned +
  plot_layout(ncol = 2, widths = c(4, 2), guides = "collect") +
  plot_annotation(caption = "* BH-adjusted P < 0.05; ** P < 0.01; *** P < 0.001; white, tested but nonsignificant; grey, no test result.")
pdf(out("CAZyme_plant_count_and_substrate_heatmap.pdf"), width = 10, height = 6, useDingbats = FALSE)
print(p_plant_count_heatmap)
dev.off()

# CAZyme annotation level analysis ----
# CAZyme protein counts per MAG ----
cazyme_type_counts <- cazyme_protein_architectures %>%
  rename(HMMER = CAZyme_architecture) %>%
  count(id, HMMER, name = "cazyme_protein_count")

# Identify CAZyme types observed within each species ----
cazyme_species_types <- cazyme_type_counts %>%
  inner_join(cazyme_metadata %>% select(id, Species), by = "id") %>%
  distinct(Species, HMMER)

# Complete genome-by-CAZyme-type table within each species ----
cazyme_count_df <- cazyme_metadata %>%
  inner_join(cazyme_species_types, by = "Species", relationship = "many-to-many") %>%
  left_join(cazyme_type_counts, by = c("id", "HMMER")) %>%
  mutate(cazyme_protein_count = replace_na(cazyme_protein_count, 0L))

stopifnot(!anyDuplicated(cazyme_count_df[c("id", "HMMER")]))

# QC ----
qc_cazyme_count <- cazyme_count_df %>%
  group_by(Species, HMMER) %>%
  summarise(
    n = n(),
    n_pop = n_distinct(population),
    min_n_pop = min(as.integer(table(factor(population, levels = population_levels)))),
    n_positive = sum(cazyme_protein_count > 0),
    n_multicopy = sum(cazyme_protein_count > 1),
    n_levels = n_distinct(cazyme_protein_count),
    modal_count = max(table(cazyme_protein_count)),
    n_nonmodal = n - modal_count,
    keep = n_pop == 4 & min_n_pop >= min_per_population & n_positive >= 5 & n_levels >= 2 & n_nonmodal >= min_nonmodal,
    .groups = "drop"
  )

# Filter CAZyme types passing QC ----
cazyme_count_f <- cazyme_count_df %>%
  semi_join(qc_cazyme_count %>% filter(keep), by = c("Species", "HMMER"))

# Species-specific CAZyme protein-count models ----
cazyme_count_models <- cazyme_count_f %>%
  group_by(Species, HMMER) %>%
  nest() %>%
  mutate(
    n = map_int(data, nrow),
    fit = map(data, ~tryCatch(glm(cazyme_protein_count ~ population + Completeness + Contamination, family = quasipoisson(link = "log"), data = .x, control = glm.control(maxit = 100)), error = function(e) NULL)),
    converged = map_lgl(fit, ~!is.null(.x) && isTRUE(.x$converged) && all(is.finite(coef(.x)))),
    dispersion = map_dbl(fit, ~if (is.null(.x) || !isTRUE(.x$converged)) NA_real_ else summary(.x)$dispersion),
    p_population = map_dbl(fit, ~{
      if (is.null(.x) || !isTRUE(.x$converged)) return(NA_real_)
      test <- tryCatch(drop1(.x, test = "F"), error = function(e) NULL)
      if (is.null(test) || !"population" %in% rownames(test)) return(NA_real_)
      as.numeric(test["population", "Pr(>F)"])
    }),
    weighted_contrast = map2(fit, data, ~{
      if (is.null(.x) || !isTRUE(.x$converged) || any(!is.finite(coef(.x)))) return(tibble())

      covariance <- tryCatch(vcov(.x), error = function(e) NULL)
      if (is.null(covariance) || any(!is.finite(covariance))) return(tibble())

      newdata <- tibble(population = factor(population_levels, levels = population_levels), Completeness = median(.y$Completeness, na.rm = TRUE), Contamination = median(.y$Contamination, na.rm = TRUE))
      X <- model.matrix(delete.response(terms(.x)), newdata, contrasts.arg = .x$contrasts)
      adjusted_count <- exp(as.numeric(X %*% coef(.x)))

      population_n <- as.numeric(table(factor(.y$population, levels = population_levels)))
      nonhadza_weights <- population_n
      nonhadza_weights[population_levels == "Hadza"] <- 0
      nonhadza_weights <- nonhadza_weights/sum(nonhadza_weights)

      hadza_index <- match("Hadza", population_levels)
      adjusted_hadza <- adjusted_count[hadza_index]
      adjusted_nonhadza <- sum(nonhadza_weights * adjusted_count)
      log_ratio <- log(adjusted_hadza/adjusted_nonhadza)

      nonhadza_gradient_weights <- nonhadza_weights * adjusted_count/adjusted_nonhadza
      gradient <- as.numeric(X[hadza_index, ] - colSums(sweep(X, 1, nonhadza_gradient_weights, "*")))
      variance <- as.numeric(t(gradient) %*% covariance %*% gradient)
      standard_error <- sqrt(max(variance, 0))
      residual_df <- df.residual(.x)
      statistic <- if (is.finite(standard_error) && standard_error > 0) log_ratio/standard_error else NA_real_
      p_value <- if (is.finite(statistic)) 2 * pt(abs(statistic), df = residual_df, lower.tail = FALSE) else NA_real_
      critical_value <- qt(0.975, df = residual_df)

      tibble(
        adjusted_hadza_count = adjusted_hadza,
        adjusted_nonhadza_count = adjusted_nonhadza,
        absolute_count_difference = adjusted_hadza - adjusted_nonhadza,
        ratio_hadza_vs_nonhadza = adjusted_hadza/adjusted_nonhadza,
        log2_ratio_hadza_vs_nonhadza = log_ratio/log(2),
        log2_ratio_lo = (log_ratio - critical_value * standard_error)/log(2),
        log2_ratio_hi = (log_ratio + critical_value * standard_error)/log(2),
        std.error_log_ratio = standard_error,
        statistic = statistic,
        p_weighted = p_value,
        weight_North_America = nonhadza_weights[population_levels == "North America"],
        weight_Europe = nonhadza_weights[population_levels == "Europe"],
        weight_Asia = nonhadza_weights[population_levels == "Asia"]
      )
    })
  ) %>%
  ungroup() %>%
  mutate(q_population = p.adjust(p_population, method = "BH"))
audit_fits(cazyme_count_models, c("Species", "HMMER"), out("type_count_fits.csv"))

# Extract count-based Hadza-versus-non-Hadza results ----
cazyme_count_results <- cazyme_count_models %>%
  filter(converged) %>%
  select(Species, HMMER, n, dispersion, p_population, q_population, weighted_contrast) %>%
  unnest(weighted_contrast) %>%
  rename(cazyme = HMMER) %>%
  left_join(
    qc_cazyme_count %>%
      transmute(Species, cazyme = HMMER, n_positive, n_multicopy, n_levels, n_nonmodal),
    by = c("Species", "cazyme")
  ) %>%
  mutate(
    q_weighted = p.adjust(p_weighted, method = "BH"),
    direction = case_when(
      log2_ratio_hadza_vs_nonhadza > 0 ~ "Higher in Hadza",
      log2_ratio_hadza_vs_nonhadza < 0 ~ "Lower in Hadza",
      TRUE ~ "Tie"
    ),
    significance = case_when(
      q_weighted < 0.001 ~ "***",
      q_weighted < 0.01 ~ "**",
      q_weighted < 0.05 ~ "*",
      TRUE ~ ""
    ),
    is_sig = !is.na(q_weighted) & q_weighted < 0.05,
    count_information = if_else(n_multicopy > 0, "Copy-number informed", "Effectively presence/absence")
  )

write.csv(qc_cazyme_count, out("CAZyme_protein_type_count_QC.csv"), row.names = FALSE)
write.csv(cazyme_count_results, out("CAZyme_protein_type_count_Hadza_vs_weighted_nonHadza.csv"), row.names = FALSE)

# Recurrence across species ----
min_recurrent_species <- 3

cazyme_count_recurrence <- cazyme_count_results %>%
  group_by(cazyme) %>%
  summarise(
    n_species_tested = n_distinct(Species),
    n_species_significant = n_distinct(Species[is_sig]),
    n_species_higher_hadza = n_distinct(Species[is_sig & direction == "Higher in Hadza"]),
    n_species_lower_hadza = n_distinct(Species[is_sig & direction == "Lower in Hadza"]),
    fraction_significant = n_species_significant/n_species_tested,
    median_log2_ratio_significant = median(log2_ratio_hadza_vs_nonhadza[is_sig], na.rm = TRUE),
    median_absolute_difference_significant = median(absolute_count_difference[is_sig], na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    recurrence_score = n_species_higher_hadza - n_species_lower_hadza,
    recurrent_higher = n_species_higher_hadza >= min_recurrent_species,
    recurrent_lower = n_species_lower_hadza >= min_recurrent_species,
    keep = recurrent_higher | recurrent_lower
  ) %>%
  arrange(desc(n_species_significant), desc(abs(recurrence_score)), cazyme)

recurrent_cazymes <- cazyme_count_recurrence %>%
  filter(keep) %>%
  pull(cazyme)

write.csv(cazyme_count_recurrence, out("CAZyme_protein_type_count_recurrence.csv"), row.names = FALSE)

# Lollipop plot and heatmap ----
if (length(recurrent_cazymes) == 0) stop("No CAZyme types met the recurrence threshold.")

species_available <- sort(unique(as.character(cazyme_count_results$Species)))
species_order_cazyme <- c(intersect(species_order_substrate, species_available), setdiff(species_available, species_order_substrate))
cazyme_order <- cazyme_count_recurrence %>%
  filter(cazyme %in% recurrent_cazymes) %>%
  arrange(recurrence_score, n_species_significant, cazyme) %>%
  pull(cazyme)

# Signed recurrence plot ----
cazyme_lollipop_df <- cazyme_count_results %>%
  filter(cazyme %in% recurrent_cazymes, is_sig) %>%
  mutate(recurrence_direction = direction) %>%
  group_by(cazyme, recurrence_direction) %>%
  summarise(
    n_species = n_distinct(Species),
    median_absolute_count_difference = median(abs(absolute_count_difference), na.rm = TRUE),
    species_list = paste(sort(unique(Species)), collapse = ", "),
    .groups = "drop"
  ) %>%
  mutate(
    signed_n_species = if_else(recurrence_direction == "Higher in Hadza", n_species, -n_species),
    cazyme = factor(cazyme, levels = cazyme_order)
  )

recurrence_colors <- c("Higher in Hadza" = "#E69F00", "Lower in Hadza" = "#0072B2")
recurrence_limit <- max(abs(cazyme_lollipop_df$signed_n_species), na.rm = TRUE)

p_cazyme_recurrence <- ggplot(cazyme_lollipop_df, aes(y = cazyme)) +
  geom_vline(xintercept = 0, color = "grey50", linewidth = 0.4) +
  geom_segment(aes(x = 0, xend = signed_n_species, yend = cazyme, color = recurrence_direction), linewidth = 1, lineend = "round") +
  geom_point(aes(x = signed_n_species, fill = recurrence_direction), shape = 21, color = "black", size = 3, stroke = 0.35) +
  scale_color_manual(values = recurrence_colors, guide = "none") +
  scale_fill_manual(name = NULL, values = recurrence_colors) +
  scale_x_continuous(breaks = seq(-recurrence_limit, recurrence_limit, by = 2), labels = abs, limits = c(-recurrence_limit - 0.5, recurrence_limit + 0.5)) +
  scale_y_discrete(limits = cazyme_order, drop = FALSE) +
  labs(x = "Number of species\nLower in Hadza       Higher in Hadza", y = NULL, title = "Recurrent CAZyme protein-count differences") +
  theme_bw() +
  theme(
    axis.title.x = element_text(size = rel(1.2), color = "black"),
    axis.text.x = element_text(size = rel(1.2), color = "black"),
    axis.text.y = element_text(size = rel(1.2), color = "black"),
    panel.grid.minor = element_blank(),
    axis.ticks.y = element_blank(),
    legend.text = element_text(size = rel(1.05), color = "black"),
    plot.title = element_text(size = rel(1.15), hjust = 0.5, color = "black")
  )

# Species-by-CAZyme heatmap ----
cazyme_heat_df <- expand_grid(cazyme = cazyme_order, Species = species_order_cazyme) %>%
  left_join(
    cazyme_count_results %>%
      filter(cazyme %in% recurrent_cazymes) %>%
      select(Species, cazyme, log2_ratio_hadza_vs_nonhadza, q_weighted, is_sig),
    by = c("Species", "cazyme")
  ) %>%
  mutate(
    tested = !is.na(q_weighted),
    significant = tested & replace_na(is_sig, FALSE),
    plot_value = case_when(!tested ~ NA_real_, significant ~ log2_ratio_hadza_vs_nonhadza, TRUE ~ 0),
    significance = case_when(
      significant & q_weighted < 0.001 ~ "***",
      significant & q_weighted < 0.01 ~ "**",
      significant & q_weighted < 0.05 ~ "*",
      TRUE ~ ""
    ),
    Species = factor(Species, levels = species_order_cazyme),
    cazyme = factor(cazyme, levels = cazyme_order)
  )

significant_effects <- abs(cazyme_heat_df$plot_value[is.finite(cazyme_heat_df$plot_value) & cazyme_heat_df$plot_value != 0])
cazyme_heat_limit <- if (length(significant_effects) > 0) max(1, unname(quantile(significant_effects, 0.95))) else 1

p_cazyme_heatmap <- ggplot(cazyme_heat_df, aes(x = Species, y = cazyme)) +
  geom_tile(aes(fill = plot_value), color = "grey70", linewidth = 0.3) +
  geom_text(aes(label = significance), size = 3.2, color = "black", fontface = "bold") +
  scale_fill_gradient2(
    name = expression(log[2]*"(Hadza / weighted non-Hadza protein count)"),
    low = "#0072B2", mid = "#F7F7F7", high = "#E69F00",
    midpoint = 0, limits = c(-cazyme_heat_limit, cazyme_heat_limit),
    oob = scales::squish, na.value = "grey85"
  ) +
  scale_x_discrete(drop = FALSE) +
  scale_y_discrete(limits = cazyme_order, drop = FALSE) +
  labs(x = NULL, y = NULL, title = "Species-specific differences") +
  theme_void() +
  theme(
    panel.grid = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_text(size = rel(1.05), angle = 90, hjust = 1, vjust = 0.5, color = "black"),
    axis.text.y = element_blank(),
    legend.title = element_text(size = rel(1.05), color = "black"),
    legend.text = element_text(size = rel(1.05), color = "black"),
    plot.title = element_text(size = rel(1.15), hjust = 0.5, color = "black")
  )

# Predicted-substrate sidebar using the current assignment rules ----
cazyme_substrate_sidebar <- tibble(cazyme = cazyme_order) %>%
  left_join(
    architecture_substrate_map %>%
      filter(mapping_source == "Catalytic domain") %>%
      transmute(
        cazyme = CAZyme_architecture,
        substrate_class = as.character(substrate_class),
        mapping_source,
        mapping_status
      ),
    by = "cazyme"
  ) %>%
  mutate(
    substrate_display = case_when(
      substrate_class == "plant cell-wall glycan" ~ "Plant cell-wall",
      substrate_class == "fructan" ~ "Fructan",
      substrate_class == "starch-associated glycan" ~ "Starch",
      substrate_class == "fungal glycan" ~ "Fungal glycan",
      substrate_class == "host glycan" ~ "Host glycan",
      substrate_class == "algal glycan" ~ "Algal glycan",
      TRUE ~ "Unassigned"
    ),
    substrate_display = factor(
      substrate_display,
      levels = c("Plant cell-wall", "Fructan", "Starch", "Fungal glycan", "Host glycan", "Algal glycan", "Unassigned")
    ),
    cazyme = factor(cazyme, levels = cazyme_order)
  )

stopifnot(nrow(cazyme_substrate_sidebar) == length(cazyme_order))
stopifnot(!anyDuplicated(cazyme_substrate_sidebar$cazyme))
write.csv(cazyme_substrate_sidebar, out("CAZyme_recurrent_type_substrate_annotations.csv"), row.names = FALSE)

substrate_sidebar_colors <- c(
  "Plant cell-wall" = "#009E73",
  "Fructan" = "#E69F00",
  "Starch" = "#D55E00",
  "Fungal glycan" = "#56B4E9",
  "Host glycan" = "#0072B2",
  "Algal glycan" = "#F0E442",
  "Unassigned" = "grey90"
)

# One-column predicted-substrate annotation ----
p_cazyme_substrate <- ggplot(cazyme_substrate_sidebar, aes(x = 1, y = cazyme)) +
  geom_tile(aes(fill = substrate_display), color = "grey70", linewidth = 0.3, width = 0.95) +
  scale_fill_manual(name = "Predicted substrate", values = substrate_sidebar_colors, drop = FALSE) +
  scale_x_continuous(breaks = 1, labels = "Predicted substrate", expand = c(0, 0)) +
  scale_y_discrete(limits = cazyme_order, drop = FALSE) +
  labs(x = NULL, y = NULL) +
  theme_void() +
  theme(
    axis.text.x = element_text(size = rel(1), angle = 90, hjust = 1, vjust = 0.5, color = "black"),
    axis.text.y = element_blank(),
    legend.title = element_text(size = rel(1.05), color = "black"),
    legend.text = element_text(size = rel(1.05), color = "black"),
    plot.margin = margin(5.5, 0, 5.5, 0)
  )

# Combined figure ----
p_cazyme_count_combined <- (
  p_cazyme_recurrence +
    theme(legend.position = "none", plot.title = element_text(size = rel(1.15), hjust = 0.5))
) +
  (
    p_cazyme_heatmap +
      theme(plot.title = element_text(size = rel(1.15), hjust = 0.5))
  ) +
  p_cazyme_substrate +
  plot_layout(widths = c(1.5, 4, 0.2), guides = "collect") +
  plot_annotation(
    title = "Recurrent Hadza-associated CAZyme protein-count differences",
    caption = "* BH-adjusted P < 0.05; ** P < 0.01; *** P < 0.001; white, tested but nonsignificant; grey, not tested."
  ) &
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, color = "black"),
    plot.caption = element_text(hjust = 1, color = "black")
  )
pdf(out("CAZyme_protein_count_recurrence_heatmap_with_substrate.pdf"), width = 12, height = 10, useDingbats = FALSE)
print(p_cazyme_count_combined)
dev.off()

writeLines(capture.output(sessionInfo()), out("sessionInfo.txt"))
