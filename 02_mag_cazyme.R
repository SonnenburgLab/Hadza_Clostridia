# MAG CAZyme richness, type presence and population-centroid separation
source("R/common.R")
check_packages(c("brglm2", "ggrepel", "patchwork", "scales", "vegan"))
library(ggrepel)
library(patchwork)
out <- output_files("mag_cazyme")
source("R/mag_profiles.R")

# Each distinct intact annotation contributes once per MAG to richness.
panel_levels <- c("All CAZymes", "GH/PL/CE-containing", "GT-containing")

# One row per genome × distinct intact architecture ----
cazyme_architectures <- cazyme_proteins %>%
  distinct(id, HMMER) %>%
  mutate(
    has_gh_pl_ce = str_detect(HMMER, "(^|\\+)(GH|PL|CE)"),
    has_gt = str_detect(HMMER, "(^|\\+)GT"),
    architecture_class = case_when(
      has_gh_pl_ce ~ "GH/PL/CE-containing",
      has_gt ~ "GT-containing",
      TRUE ~ "Other CAZymes"
    )
  )

stopifnot(!anyDuplicated(cazyme_architectures[c("id", "HMMER")]))

# Summary statistics for overall CAZyme-architecture richness ----
cazyme_analysis_mags <- info_model %>%
  filter(population %in% population_levels) %>%
  distinct(id, population)

cazyme_architecture_richness <- cazyme_analysis_mags %>%
  left_join(cazyme_architectures %>% semi_join(cazyme_analysis_mags, by = "id") %>% count(id, name = "n_cazyme_architectures"), by = "id") %>%
  mutate(n_cazyme_architectures = replace_na(n_cazyme_architectures, 0L), population = factor(population, levels = population_levels))

cazyme_architecture_summary <- tibble(
  n_MAGs = nrow(cazyme_architecture_richness),
  total_distinct_architectures = cazyme_architectures %>% semi_join(cazyme_analysis_mags, by = "id") %>% summarise(n = n_distinct(HMMER)) %>% pull(n),
  mean_architectures_per_MAG = mean(cazyme_architecture_richness$n_cazyme_architectures),
  sd_architectures_per_MAG = sd(cazyme_architecture_richness$n_cazyme_architectures),
  median_architectures_per_MAG = median(cazyme_architecture_richness$n_cazyme_architectures),
  iqr_architectures_per_MAG = IQR(cazyme_architecture_richness$n_cazyme_architectures)
)

cazyme_architecture_population_summary <- cazyme_architecture_richness %>%
  group_by(population) %>%
  summarise(n_MAGs = n(), mean = mean(n_cazyme_architectures), sd = sd(n_cazyme_architectures), median = median(n_cazyme_architectures), iqr = IQR(n_cazyme_architectures), .groups = "drop")
write.csv(cazyme_architecture_summary, out("type_summary.csv"), row.names = FALSE)
write.csv(cazyme_architecture_population_summary, out("type_summary_by_population.csv"), row.names = FALSE)

# Count distinct architectures in each panel ----
panel_richness <- bind_rows(
  cazyme_architectures %>% count(id, name = "architecture_richness") %>% mutate(panel = "All CAZymes"),
  cazyme_architectures %>% filter(architecture_class == "GH/PL/CE-containing") %>% count(id, name = "architecture_richness") %>% mutate(panel = "GH/PL/CE-containing"),
  cazyme_architectures %>% filter(architecture_class == "GT-containing") %>% count(id, name = "architecture_richness") %>% mutate(panel = "GT-containing")
)

# Add genomes with zero architectures in a panel ----
cazyme_panel_df <- tidyr::expand_grid(info_model %>% select(id, Species, population, Completeness, Contamination), panel = panel_levels) %>%
  left_join(panel_richness, by = c("id", "panel")) %>%
  mutate(
    population = factor(population, levels = population_levels),
    panel = factor(panel, levels = panel_levels),
    architecture_richness = replace_na(architecture_richness, 0L)
  ) %>%
  filter(population %in% population_levels, !is.na(Species), is.finite(Completeness), is.finite(Contamination))

stopifnot(!anyDuplicated(cazyme_panel_df[c("id", "panel")]))

# QC ----
qc_cazyme_panel <- cazyme_panel_df %>%
  group_by(Species, panel) %>%
  summarise(
    n = n(),
    n_pop = n_distinct(population),
    min_n_pop = min(as.integer(table(factor(population, levels = population_levels)))),
    n_levels = n_distinct(architecture_richness),
    modal_count = max(table(architecture_richness)),
    n_nonmodal = n - modal_count,
    .groups = "drop"
  ) %>%
  mutate(
    keep_for_glm = n_pop == length(population_levels) & min_n_pop >= min_per_population & n_levels >= 2 & n_nonmodal >= min_nonmodal
  )

write.csv(qc_cazyme_panel, out("richness_qc.csv"), row.names = FALSE)
cazyme_panel_f <- cazyme_panel_df %>%
  semi_join(qc_cazyme_panel %>% filter(keep_for_glm), by = c("Species", "panel"))

# Four-population quasi-Poisson models ----
cazyme_panel_models <- cazyme_panel_f %>%
  group_by(Species, panel) %>%
  nest() %>%
  mutate(
    n = map_int(data, nrow),
    fit = map(data, ~tryCatch(glm(architecture_richness ~ population + Completeness + Contamination, family = quasipoisson(link = "log"), data = .x, control = glm.control(maxit = 100)), error = function(e) NULL)),
    converged = map_lgl(fit, ~!is.null(.x) && isTRUE(.x$converged)),
    dispersion = map_dbl(fit, ~if (is.null(.x) || !isTRUE(.x$converged)) NA_real_ else summary(.x)$dispersion),
    p_pop = map_dbl(fit, ~{
      if (is.null(.x) || !isTRUE(.x$converged)) return(NA_real_)
      test <- tryCatch(drop1(.x, test = "F"), error = function(e) NULL)
      if (is.null(test) || !"population" %in% rownames(test)) return(NA_real_)
      as.numeric(test["population", "Pr(>F)"])
    }),
    contrast = map2(fit, data, ~{
      if (is.null(.x) || !isTRUE(.x$converged)) return(tibble())

      newdata <- tibble(population = factor(population_levels, levels = population_levels), Completeness = median(.y$Completeness, na.rm = TRUE), Contamination = median(.y$Contamination, na.rm = TRUE))
      X <- model.matrix(delete.response(terms(.x)), newdata, contrasts.arg = .x$contrasts)
      beta <- coef(.x)
      eta <- as.numeric(X %*% beta)
      adjusted_richness <- exp(eta)

      population_n <- as.numeric(table(factor(.y$population, levels = population_levels)))
      nonhadza_weights <- population_n
      nonhadza_weights[population_levels == "Hadza"] <- 0
      nonhadza_weights <- nonhadza_weights/sum(nonhadza_weights)

      hadza_index <- which(population_levels == "Hadza")
      adjusted_hadza <- adjusted_richness[hadza_index]
      adjusted_nonhadza <- sum(nonhadza_weights * adjusted_richness)
      log_ratio <- log(adjusted_hadza/adjusted_nonhadza)

      nonhadza_gradient_weights <- nonhadza_weights * adjusted_richness/adjusted_nonhadza
      gradient <- as.numeric(X[hadza_index, ] - colSums(sweep(X, 1, nonhadza_gradient_weights, "*")))
      variance_log_ratio <- as.numeric(t(gradient) %*% vcov(.x) %*% gradient)
      se_log_ratio <- sqrt(max(variance_log_ratio, 0))
      df <- df.residual(.x)
      statistic <- log_ratio/se_log_ratio
      p_value <- 2 * pt(abs(statistic), df = df, lower.tail = FALSE)
      critical_value <- qt(0.975, df = df)

      tibble(
        adjusted_hadza_richness = adjusted_hadza,
        adjusted_nonhadza_richness = adjusted_nonhadza,
        difference_hadza_minus_nonhadza = adjusted_hadza - adjusted_nonhadza,
        ratio_hadza_vs_nonhadza = exp(log_ratio),
        log2_ratio_hadza_vs_nonhadza = log_ratio/log(2),
        log2_ratio_lo = (log_ratio - critical_value * se_log_ratio)/log(2),
        log2_ratio_hi = (log_ratio + critical_value * se_log_ratio)/log(2),
        std.error_log_ratio = se_log_ratio,
        statistic = statistic,
        df = df,
        p_weighted = p_value,
        weight_North_America = nonhadza_weights[population_levels == "North America"],
        weight_Europe = nonhadza_weights[population_levels == "Europe"],
        weight_Asia = nonhadza_weights[population_levels == "Asia"]
      )
    })
  ) %>%
  ungroup() %>%
  group_by(panel) %>%
  mutate(
    q_pop = p.adjust(p_pop, method = "BH")
  ) %>%
  ungroup()
audit_fits(cazyme_panel_models, c("Species", "panel"), out("richness_fits.csv"))

# Extract weighted Hadza-versus-non-Hadza results ----
cazyme_panel_results <- cazyme_panel_models %>%
  filter(converged) %>%
  select(Species, panel, n, dispersion, p_pop, q_pop, contrast) %>%
  unnest(contrast) %>%
  group_by(panel) %>%
  mutate(
    q_weighted = p.adjust(p_weighted, method = "BH")
  ) %>%
  ungroup() %>%
  mutate(
    direction = case_when(
      log2_ratio_hadza_vs_nonhadza > 0 ~ "Hadza higher",
      log2_ratio_hadza_vs_nonhadza < 0 ~ "Non-Hadza higher",
      TRUE ~ "Tie"
    ),
    is_sig = !is.na(q_weighted) & q_weighted < 0.05,
    fill_group = case_when(
      !is_sig ~ "Not significant",
      direction == "Hadza higher" ~ "Hadza higher",
      direction == "Non-Hadza higher" ~ "Non-Hadza higher",
      TRUE ~ "Tie"
    )
  )

write.csv(cazyme_panel_results, out("CAZyme_intact_architecture_richness_three_panels.csv"), row.names = FALSE)
panel_positions <- tibble(panel = factor(panel_levels, levels = panel_levels), x_panel = c(1, 2, 3))

plot_cazyme_1d <- cazyme_panel_results %>%
  left_join(panel_positions, by = "panel")

# 2. Bias-reduced presence/absence analysis of intact CAZyme architectures ----
min_minor <- 5
alpha <- 0.05

# Binary presence of each intact architecture ----
cazyme_presence <- cazyme_architectures %>%
  filter(id %in% cazyme_metadata$id, !is.na(HMMER), HMMER != "-") %>%
  transmute(id, cazyme = HMMER, presence = 1L) %>%
  distinct(id, cazyme, .keep_all = TRUE)

# Identify architectures observed within each species ----
cazyme_species_features <- cazyme_presence %>%
  inner_join(cazyme_metadata %>% select(id, Species), by = "id") %>%
  distinct(Species, cazyme)

# Create complete genome-by-architecture data within each species ----
caz1 <- cazyme_metadata %>%
  inner_join(cazyme_species_features, by = "Species", relationship = "many-to-many") %>%
  left_join(cazyme_presence, by = c("id", "cazyme")) %>%
  mutate(
    presence = replace_na(presence, 0L),
    presence = as.integer(presence)
  )

stopifnot(!anyDuplicated(caz1[c("id", "cazyme")]))
stopifnot(all(caz1$presence %in% c(0L, 1L)))

# Species-architecture QC ----
qc_caz <- caz1 %>%
  group_by(Species, cazyme) %>%
  summarise(
    n = n(),
    n_pop = n_distinct(population),
    min_n_pop = min(as.integer(table(factor(population, levels = population_levels)))),
    n_present = sum(presence == 1L),
    n_absent = sum(presence == 0L),
    n_levels = n_distinct(presence),
    modal_count = max(table(presence)),
    n_nonmodal = n - modal_count,
    .groups = "drop"
  ) %>%
  mutate(
    keep_for_glm = n_pop == length(population_levels) & min_n_pop >= min_per_population & n_levels == 2 & n_nonmodal >= min_minor
  )

caz1_f <- caz1 %>%
  semi_join(qc_caz %>% filter(keep_for_glm), by = c("Species", "cazyme"))

# Four-population bias-reduced logistic models ----
cazyme_architecture_models <- caz1_f %>%
  group_by(Species, cazyme) %>%
  nest() %>%
  mutate(
    n = map_int(data, nrow),
    fit = map(data, ~tryCatch(glm(presence ~ population + Completeness + Contamination, family = binomial(link = "logit"), data = .x, method = brglm2::brglmFit, type = "AS_mean", control = glm.control(maxit = 100)), error = function(e) NULL)),
    converged = map_lgl(fit, ~!is.null(.x) && isTRUE(.x$converged)),
    contrast = map2(fit, data, ~{
      if (is.null(.x) || !isTRUE(.x$converged)) return(tibble())

      newdata <- tibble(population = factor(population_levels, levels = population_levels), Completeness = median(.y$Completeness, na.rm = TRUE), Contamination = median(.y$Contamination, na.rm = TRUE))
      X <- model.matrix(delete.response(terms(.x)), newdata, contrasts.arg = .x$contrasts)
      beta <- coef(.x)
      eta <- as.numeric(X %*% beta)
      adjusted_prevalence <- plogis(eta)

      population_n <- as.numeric(table(factor(.y$population, levels = population_levels)))
      nonhadza_weights <- population_n
      nonhadza_weights[population_levels == "Hadza"] <- 0
      nonhadza_weights <- nonhadza_weights/sum(nonhadza_weights)

      hadza_index <- which(population_levels == "Hadza")
      contrast_vector <- as.numeric(X[hadza_index, ] - colSums(sweep(X, 1, nonhadza_weights, "*")))
      estimate <- as.numeric(contrast_vector %*% beta)
      variance <- as.numeric(t(contrast_vector) %*% vcov(.x) %*% contrast_vector)
      standard_error <- sqrt(max(variance, 0))
      z_statistic <- estimate/standard_error
      p_value <- 2 * pnorm(abs(z_statistic), lower.tail = FALSE)

      adjusted_hadza <- adjusted_prevalence[hadza_index]
      adjusted_nonhadza <- sum(nonhadza_weights * adjusted_prevalence)
      observed_hadza <- mean(.y$presence[.y$population == "Hadza"])
      observed_nonhadza <- mean(.y$presence[.y$population != "Hadza"])

      tibble(
        focal_population = "Hadza",
        estimate = estimate,
        std.error = standard_error,
        z = z_statistic,
        p_ovr = p_value,
        odds_ratio = exp(estimate),
        log2_odds_ratio = estimate/log(2),
        direction = case_when(
          estimate > 0 ~ "enriched",
          estimate < 0 ~ "depleted",
          TRUE ~ "no_change"
        ),
        n_focal = population_n[population_levels == "Hadza"],
        n_other = sum(population_n[population_levels != "Hadza"]),
        obs_prev_focal = observed_hadza,
        obs_prev_other = observed_nonhadza,
        p_hat_focal = adjusted_hadza,
        p_hat_other = adjusted_nonhadza,
        diff_pp_focal_minus_other = 100 * (adjusted_hadza - adjusted_nonhadza),
        weight_North_America = nonhadza_weights[population_levels == "North America"],
        weight_Europe = nonhadza_weights[population_levels == "Europe"],
        weight_Asia = nonhadza_weights[population_levels == "Asia"]
      )
    })
  ) %>%
  ungroup()
audit_fits(cazyme_architecture_models, c("Species", "cazyme"), out("presence_fits.csv"))

# Extract and adjust the Hadza-versus-non-Hadza contrasts ----
caz_ovr <- cazyme_architecture_models %>%
  filter(converged) %>%
  select(Species, cazyme, n, converged, contrast) %>%
  unnest(contrast) %>%
  mutate(
    q_ovr = p.adjust(p_ovr, method = "BH"),
    is_sig = !is.na(q_ovr) & q_ovr < alpha
  )
write.csv(qc_caz, out("CAZyme_intact_architecture_logistic_QC.csv"), row.names = FALSE)
write.csv(caz_ovr, out("CAZyme_intact_architecture_logistic_weighted_Hadza_vs_nonHadza.csv"), row.names = FALSE)

# Fraction of tested architectures significantly differing in the same direction ----
caz_ovr_panel <- caz_ovr %>%
  filter(focal_population == "Hadza") %>%
  mutate(
    has_gh_pl_ce = str_detect(cazyme, "(^|\\+)(GH|PL|CE)"),
    has_gt = str_detect(cazyme, "(^|\\+)GT"),
    architecture_class = case_when(
      has_gh_pl_ce ~ "GH/PL/CE-containing",
      has_gt & !has_gh_pl_ce ~ "GT-containing",
      TRUE ~ "Other CAZymes"
    )
  )

hadza_sig_size <- bind_rows(
  caz_ovr_panel %>% mutate(panel = "All CAZymes"),
  caz_ovr_panel %>% filter(architecture_class == "GH/PL/CE-containing") %>% mutate(panel = "GH/PL/CE-containing"),
  caz_ovr_panel %>% filter(architecture_class == "GT-containing") %>% mutate(panel = "GT-containing")
) %>%
  distinct(Species, panel, cazyme, is_sig, direction) %>%
  group_by(Species, panel) %>%
  summarise(
    n_tested = n_distinct(cazyme),
    n_sig = sum(is_sig, na.rm = TRUE),
    n_enriched = sum(is_sig & direction == "enriched", na.rm = TRUE),
    n_depleted = sum(is_sig & direction == "depleted", na.rm = TRUE),
    frac_sig = n_sig/n_tested,
    frac_enriched = n_enriched/n_tested,
    frac_depleted = n_depleted/n_tested,
    .groups = "drop"
  ) %>%
  mutate(panel = factor(panel, levels = panel_levels))

# Join with overall richness results ----
plot_cazyme_1d2 <- plot_cazyme_1d %>%
  left_join(hadza_sig_size, by = c("Species", "panel")) %>%
  mutate(
    n_tested = replace_na(n_tested, 0L),
    n_sig = replace_na(n_sig, 0L),
    n_enriched = replace_na(n_enriched, 0L),
    n_depleted = replace_na(n_depleted, 0L),
    frac_sig = replace_na(frac_sig, 0),
    frac_enriched = replace_na(frac_enriched, 0),
    frac_depleted = replace_na(frac_depleted, 0),
    frac_concordant = case_when(
      direction == "Hadza higher" ~ frac_enriched,
      direction == "Non-Hadza higher" ~ frac_depleted,
      TRUE ~ 0
    ),
    frac_discordant = case_when(
      direction == "Hadza higher" ~ frac_depleted,
      direction == "Non-Hadza higher" ~ frac_enriched,
      TRUE ~ 0
    )
  )
write.csv(plot_cazyme_1d2, out("richness_figure_data.csv"), row.names = FALSE)

# Label all significant All-CAZyme effects ----
label_df <- plot_cazyme_1d2 %>%
  filter(panel == "All CAZymes", is_sig)

# Plot ----
p_cazyme_1d2 <- ggplot(plot_cazyme_1d2, aes(x = x_panel, y = log2_ratio_hadza_vs_nonhadza, group = Species)) +
  geom_vline(xintercept = c(1, 2, 3), linewidth = 0.4, color = "grey70") +
  geom_hline(yintercept = 0, linewidth = 0.3, linetype = "dashed") +
  geom_line(color = "grey65", linewidth = 0.35, alpha = 0.65) +
  geom_point(aes(fill = fill_group, size = frac_concordant), shape = 21, color = "black", stroke = 0.3, alpha = 0.9) +
  geom_text_repel(data = label_df, aes(label = Species), nudge_x = -0.8, direction = "y", hjust = 1, seed = 1, size = 4.5, box.padding = 0.35, point.padding = 0.15, force = 4, force_pull = 2, max.time = 10, max.iter = 100000, max.overlaps = Inf, min.segment.length = 0, segment.color = "grey50", segment.alpha = 0.7, segment.size = 0.35) +
  scale_fill_manual(name = NULL, values = c("Hadza higher" = "steelblue", "Non-Hadza higher" = "firebrick", "Tie" = "grey80", "Not significant" = "white")) +
  scale_size_continuous(name = "Tested architectures with\nconcordant significant differences", range = c(0.5, 8), breaks = c(0, 0.05, 0.10, 0.20), labels = scales::label_percent(accuracy = 1)) +
  scale_x_continuous(breaks = c(1, 2, 3), labels = panel_levels, limits = c(-0.5, 3.2), expand = expansion(mult = c(0, 0.02))) +
  scale_y_continuous(position = "right", name = expression(log[2]*"(Hadza adjusted richness / weighted non-Hadza adjusted richness)")) +
  labs(x = NULL, title = "Species-level differences in CAZyme architecture richness") +
  coord_cartesian(clip = "off") +
  theme_classic() +
  theme(
    axis.title.y.right = element_text(size = rel(1.3), color = "black"),
    axis.text.y.right = element_text(size = rel(1.2), color = "black"),
    axis.text.x = element_text(size = rel(1.2), angle = 35, hjust = 1, vjust = 1, color = "black"),
    axis.ticks.x = element_blank(),
    legend.text = element_text(size = rel(1.1), color = "black"),
    legend.title = element_text(size = rel(1.1), color = "black"),
    plot.title = element_text(size = rel(1.3), hjust = 0.5, color = "black"),
    plot.margin = margin(10, 20, 10, 140)
  )
pdf(out("CAZyme_intact_architecture_richness_1D_three_panels_with_concordant_fraction.pdf"), width = 9, height = 6, useDingbats = FALSE)
print(p_cazyme_1d2)
dev.off()

# Population centroid distances use the full binary matrix, before type-specific QC.
cazyme_binary_wide <- cazyme_presence %>%
  pivot_wider(names_from = cazyme, values_from = presence, values_fill = 0) %>%
  right_join(cazyme_metadata, by = "id") %>%
  relocate(id, Species, population, Completeness, Contamination) %>%
  mutate(across(-c(id, Species, population, Completeness, Contamination), ~replace_na(as.integer(.x), 0L)))

meta_cols <- c("id", "Species", "population", "Completeness", "Contamination")
feat_cols <- setdiff(names(cazyme_binary_wide), meta_cols)

stopifnot(!anyDuplicated(cazyme_binary_wide$id))
stopifnot(all(as.matrix(cazyme_binary_wide[, feat_cols, drop = FALSE]) %in% c(0, 1)))

# Use species and ordering from the architecture-richness analysis ----
species_order_richness <- cazyme_panel_results %>%
  filter(panel == "All CAZymes") %>%
  arrange(log2_ratio_hadza_vs_nonhadza) %>%
  pull(Species) %>%
  as.character()

plot_df0 <- cazyme_binary_wide %>%
  filter(Species %in% species_order_richness) %>%
  mutate(
    Species = factor(Species, levels = species_order_richness),
    population = factor(population, levels = population_levels)
  )
stopifnot(setequal(as.character(plot_df0$Species), as.character(cazyme_metadata$Species)))

# Population-centroid analysis of binary CAZyme architecture profiles ----
population_centroids <- plot_df0 %>%
  group_by(Species, population) %>%
  summarise(
    across(all_of(feat_cols), ~mean(as.numeric(.x > 0), na.rm = TRUE)),
    n_genomes = n(),
    .groups = "drop"
  )

stopifnot(all(population_centroids$population %in% population_levels))

# Bray-Curtis distances between population prevalence centroids ----
centroid_dist_cz <- population_centroids %>%
  group_by(Species) %>%
  nest() %>%
  mutate(
    pair_tbl = map(data, ~{
      dat <- .x
      populations_present <- population_levels[population_levels %in% as.character(dat$population)]
      if (length(populations_present) < 2) return(tibble())

      dat <- dat %>%
        mutate(population = factor(population, levels = population_levels)) %>%
        arrange(population)

      X <- dat %>%
        select(all_of(feat_cols)) %>%
        mutate(across(everything(), ~replace_na(as.numeric(.x), 0))) %>%
        as.matrix()

      X <- X[, colSums(X) > 0, drop = FALSE]
      if (ncol(X) < 1) return(tibble())

      rownames(X) <- as.character(dat$population)

      # Do not specify binary = TRUE: the matrix contains prevalence values
      D <- vegan::vegdist(X, method = "bray") %>%
        as.matrix()

      population_pairs <- t(combn(rownames(X), 2))

      map_dfr(seq_len(nrow(population_pairs)), ~{
        pop1 <- population_pairs[.x, 1]
        pop2 <- population_pairs[.x, 2]

        tibble(
          pop1 = pop1,
          pop2 = pop2,
          centroid_bray = D[pop1, pop2],
          n1 = dat$n_genomes[match(pop1, as.character(dat$population))],
          n2 = dat$n_genomes[match(pop2, as.character(dat$population))]
        )
      })
    })
  ) %>%
  select(Species, pair_tbl) %>%
  unnest(pair_tbl) %>%
  mutate(
    pair = case_when(
      pop1 == "Hadza" ~ paste("Hadza vs", pop2),
      pop2 == "Hadza" ~ paste("Hadza vs", pop1),
      TRUE ~ paste(pop1, "vs", pop2)
    ),
    pair_group = if_else(pop1 == "Hadza" | pop2 == "Hadza", "Hadza vs others", "non-Hadza vs non-Hadza")
  )

write.csv(centroid_dist_cz, out("CAZyme_architecture_population_centroid_Bray_Curtis.csv"), row.names = FALSE)

# Prepare all six centroid comparisons for visualization ----
pair_levels_all <- c("Hadza vs North America", "Hadza vs Europe", "Hadza vs Asia", "North America vs Europe", "North America vs Asia", "Europe vs Asia")
pair_shapes_all <- c("Hadza vs North America" = 16, "Hadza vs Europe" = 17, "Hadza vs Asia" = 15, "North America vs Europe" = 18, "North America vs Asia" = 3, "Europe vs Asia" = 4)
comparison_group_colors <- c("Hadza vs non-Hadza" = "#E69F00", "Non-Hadza vs non-Hadza" = "#0072B2")

centroid_all <- centroid_dist_cz %>%
  group_by(Species) %>%
  mutate(nonhadza_reference = mean(centroid_bray[pair_group == "non-Hadza vs non-Hadza"], na.rm = TRUE), delta_centroid_bray = centroid_bray - nonhadza_reference) %>%
  ungroup() %>%
  mutate(
    comparison_group = if_else(pair_group == "Hadza vs others", "Hadza vs non-Hadza", "Non-Hadza vs non-Hadza"),
    comparison_group = factor(comparison_group, levels = c("Hadza vs non-Hadza", "Non-Hadza vs non-Hadza")),
    pair = factor(pair, levels = pair_levels_all)
  )

# Order by the mean of the three Hadza-specific excess distances ----
# The largest mean Hadza excess appears at the top.

species_order_centroid <- centroid_all %>%
  filter(comparison_group == "Hadza vs non-Hadza") %>%
  group_by(Species) %>%
  summarise(mean_hadza_excess = mean(delta_centroid_bray, na.rm = TRUE), .groups = "drop") %>%
  arrange(mean_hadza_excess) %>%
  pull(Species) %>%
  as.character()

centroid_all2 <- centroid_all %>%
  mutate(Species = factor(as.character(Species), levels = species_order_centroid)) %>%
  filter(!is.na(Species))

centroid_ranges_all <- centroid_all2 %>%
  group_by(Species, comparison_group) %>%
  summarise(range_min = min(delta_centroid_bray, na.rm = TRUE), range_max = max(delta_centroid_bray, na.rm = TRUE), .groups = "drop")

# Main plot containing all six comparisons ----
i_centroid_all <- ggplot() +
  geom_vline(xintercept = 0, linewidth = 0.35, color = "black") +
  geom_segment(data = filter(centroid_ranges_all, comparison_group == "Hadza vs non-Hadza"), aes(x = range_min, xend = range_max, y = Species, yend = Species, color = comparison_group), linewidth = 1.5, alpha = 0.7, lineend = "round", position = position_nudge(y = 0.14)) +
  geom_segment(data = filter(centroid_ranges_all, comparison_group == "Non-Hadza vs non-Hadza"), aes(x = range_min, xend = range_max, y = Species, yend = Species, color = comparison_group), linewidth = 1.5, alpha = 0.7, lineend = "round", position = position_nudge(y = -0.14)) +
  geom_point(data = filter(centroid_all2, comparison_group == "Hadza vs non-Hadza"), aes(x = delta_centroid_bray, y = Species, color = comparison_group, shape = pair), size = 2.7, stroke = 0.6, position = position_nudge(y = 0.14), alpha = 0.8) +
  geom_point(data = filter(centroid_all2, comparison_group == "Non-Hadza vs non-Hadza"), aes(x = delta_centroid_bray, y = Species, color = comparison_group, shape = pair), size = 2.7, stroke = 0.6, position = position_nudge(y = -0.14), alpha = 0.8) +
  scale_color_manual(name = "Comparison group", values = comparison_group_colors) +
  scale_shape_manual(name = "Population pair", values = pair_shapes_all, breaks = pair_levels_all, drop = FALSE) +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 6), expand = expansion(mult = c(0.05, 0.05))) +
  scale_y_discrete(limits = species_order_centroid, drop = FALSE) +
  labs(x = "Difference in centroid Bray–Curtis distance\n(pair distance − mean non-Hadza pair distance)", y = NULL, title = "Relative CAZyme architecture centroid distance") +
  theme_bw() +
  theme(
    axis.title.x = element_text(size = rel(1.3), color = "black"),
    axis.text = element_text(size = rel(1.2), color = "black"),
    axis.ticks.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    legend.title = element_text(size = rel(1.1), color = "black"),
    legend.text = element_text(size = rel(1.05), color = "black"),
    plot.title = element_text(size = rel(1.3), hjust = 0.5, color = "black")
  )

# Centroid-specific permutation test ----
n_permutations <- 9999
set.seed(1)

centroid_delta <- function(X, population_vector) {
  centroids <- t(vapply(population_levels, function(pop) colMeans(X[population_vector == pop, , drop = FALSE]), FUN.VALUE = numeric(ncol(X))))
  pair_index <- combn(seq_along(population_levels), 2)
  pair_distances <- apply(pair_index, 2, function(z) {
    denominator <- sum(centroids[z[1], ] + centroids[z[2], ])
    if (!is.finite(denominator) || denominator == 0) return(NA_real_)
    sum(abs(centroids[z[1], ] - centroids[z[2], ]))/denominator
  })
  hadza_pair <- population_levels[pair_index[1, ]] == "Hadza" | population_levels[pair_index[2, ]] == "Hadza"
  mean(pair_distances[hadza_pair], na.rm = TRUE) - mean(pair_distances[!hadza_pair], na.rm = TRUE)
}

# Permutation test

centroid_permutation_stats <- plot_df0 %>%
  mutate(Species = as.character(Species)) %>%
  group_by(Species) %>%
  nest() %>%
  mutate(
    test = map(data, ~{
      dat <- .x
      X <- dat %>% select(all_of(feat_cols)) %>% mutate(across(everything(), ~replace_na(as.numeric(.x), 0))) %>% as.matrix()
      X <- (X > 0) * 1
      X <- X[, colSums(X) > 0, drop = FALSE]
      population_vector <- as.character(dat$population)
      population_n <- table(factor(population_vector, levels = population_levels))

      if (ncol(X) < 1 || any(population_n == 0)) return(tibble())

      observed_delta <- centroid_delta(X, population_vector)
      null_delta <- replicate(n_permutations, centroid_delta(X, sample(population_vector, replace = FALSE)))
      null_delta <- null_delta[is.finite(null_delta)]

      if (!is.finite(observed_delta) || length(null_delta) != n_permutations) stop("Nonfinite centroid statistic.")

      null_center <- median(null_delta)
      p_two_sided <- (1 + sum(abs(null_delta - null_center) >= abs(observed_delta - null_center)))/(length(null_delta) + 1)

      tibble(
        n_genomes = nrow(dat),
        n_hadza = unname(population_n["Hadza"]),
        n_north_america = unname(population_n["North America"]),
        n_europe = unname(population_n["Europe"]),
        n_asia = unname(population_n["Asia"]),
        observed_delta = observed_delta,
        null_center = null_center,
        null_adjusted_delta = observed_delta - null_center,
        p_two_sided = p_two_sided
      )
    })
  ) %>%
  select(Species, test) %>%
  unnest(test) %>%
  ungroup() %>%
  mutate(
    q_two_sided = p.adjust(p_two_sided, method = "BH"),
    significance = case_when(
      q_two_sided < 0.001 ~ "***",
      q_two_sided < 0.01 ~ "**",
      q_two_sided < 0.05 ~ "*",
      TRUE ~ ""
    ),
    test_status = case_when(
      q_two_sided < 0.05 & null_adjusted_delta > 0 ~ "Hadza more separated",
      q_two_sided < 0.05 & null_adjusted_delta < 0 ~ "Hadza less separated",
      TRUE ~ "Not significant"
    )
  )
stopifnot(setequal(centroid_permutation_stats$Species, as.character(plot_df0$Species)))
write.csv(centroid_permutation_stats, out("CAZyme_centroid_Bray_Curtis_permutation_stats.csv"), row.names = FALSE)

# Prepare centroid permutation-statistics tile ----
centroid_stats_tile <- tibble(Species = species_order_centroid) %>%
  left_join(centroid_permutation_stats %>% mutate(Species = as.character(Species)) %>% select(Species, observed_delta, null_center, null_adjusted_delta, p_two_sided, q_two_sided), by = "Species") %>%
  mutate(
    Species = factor(Species, levels = species_order_centroid),
    significance_label = case_when(
      is.na(observed_delta) ~ "NT",
      q_two_sided < 0.001 ~ "***",
      q_two_sided < 0.01 ~ "**",
      q_two_sided < 0.05 ~ "*",
      TRUE ~ "NS"
    )
  )

centroid_delta_limit <- max(abs(centroid_stats_tile$observed_delta), na.rm = TRUE)
if (!is.finite(centroid_delta_limit) || centroid_delta_limit == 0) centroid_delta_limit <- 1

# One-column statistics heatmap ----
p_centroid_stats_tile <- ggplot(centroid_stats_tile, aes(x = "Centroid excess", y = Species)) +
  geom_tile(aes(fill = observed_delta), width = 0.9, height = 0.9, color = "grey40", linewidth = 0.4) +
  geom_text(aes(label = significance_label), size = 4, fontface = "bold", color = "black") +
  scale_fill_gradient2(name = "Mean centroid\nexcess distance", low = "#0072B2", mid = "#F7F7F7", high = "#E69F00", midpoint = 0, limits = c(-centroid_delta_limit, centroid_delta_limit), oob = scales::squish, na.value = "grey80") +
  scale_x_discrete(labels = "Mean\nexcess", expand = expansion(mult = c(0.05, 0.05))) +
  scale_y_discrete(limits = species_order_centroid, drop = FALSE) +
  labs(x = NULL, y = NULL, title = "Centroid\nsummary") +
  theme_void() +
  theme(
    panel.grid = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_text(size = rel(1.05), color = "black"),
    axis.text.y = element_blank(),
    legend.title = element_text(size = rel(1.05), color = "black"),
    legend.text = element_text(size = rel(1.0), color = "black"),
    plot.title = element_text(size = rel(1.1), hjust = 0.5, color = "black"),
    plot.margin = margin(5.5, 5.5, 5.5, 0)
  )
i_centroid_with_stats <- i_centroid_all + p_centroid_stats_tile +
  plot_layout(ncol = 2, widths = c(5, 0.6), guides = "collect")  &
  theme(legend.position = "right")
pdf(out("CAZyme_centroid_all_pairs_with_permutation_stats.pdf"), width = 8, height = 6, useDingbats = FALSE)
print(i_centroid_with_stats)
dev.off()

writeLines(capture.output(sessionInfo()), out("sessionInfo.txt"))
