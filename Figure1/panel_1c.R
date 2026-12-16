# Panel 1c: Top 20 genus trajectories
# Run from the package root: python3 run_panel.py --run 1c
# Source provenance and input mappings: manifest.json.

suppressPackageStartupMessages({
  library(rhdf5)
  library(Matrix)
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(lme4)
  library(lmerTest)
  library(tseries)
  library(vegan)
  library(patchwork)
})

set.seed(20260802)

base_dir <- "16s"
out_dir <- file.path(base_dir, "day1_day6_alpha_results")
table_dir <- file.path(out_dir, "tables")
fig_dir <- file.path(out_dir, "figures")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

write_csv <- function(x, filename) {
  write.csv(x, file.path(table_dir, filename), row.names = FALSE, na = "")
}

# Exact palette from ding_saliva_20220113.Rmd.
colors1 <- c(A = "#D73027", B = "#4575B4", C = "#91BFDB", D = "#FFFFBF",
             E = "#FEE090", F = "#FC8D59", G = "#4A1486")
time_levels <- LETTERS[1:7]
day_levels <- paste0("Day", 1:6)
time_hours <- c(A = 8, B = 8.5, C = 9.5, D = 12.5, E = 18.5, F = 21.5, G = 22.5)

theme_set(theme_bw(base_size = 12) +
            theme(panel.grid.minor = element_blank(),
                  axis.text = element_text(colour = "black"),
                  plot.title = element_text(face = "bold", hjust = 0.5)))

# ---- Read BIOM HDF5 --------------------------------------------------------
biom_file <- file.path(base_dir, "feature-table.10000.biom")
obs_ids <- as.character(h5read(biom_file, "observation/ids"))
sample_ids <- as.character(h5read(biom_file, "sample/ids"))
x <- as.numeric(h5read(biom_file, "sample/matrix/data"))
i <- as.integer(h5read(biom_file, "sample/matrix/indices"))
p <- as.integer(h5read(biom_file, "sample/matrix/indptr"))
otu <- sparseMatrix(i = i + 1L, p = p, x = x,
                    dims = c(length(obs_ids), length(sample_ids)), index1 = TRUE)
rownames(otu) <- obs_ids
colnames(otu) <- sample_ids

metadata_all <- read_excel(file.path(base_dir, "saliva_metadata.xlsx"))
if (grepl("^\\.\\.\\.", names(metadata_all)[1])) metadata_all <- metadata_all[, -1]
metadata_all <- as.data.frame(metadata_all, stringsAsFactors = FALSE)
metadata <- metadata_all[match(sample_ids, metadata_all$ID), , drop = FALSE]
stopifnot(!anyNA(metadata$ID))
rownames(metadata) <- metadata$ID

# ---- Reproduce the legacy filtering logic ---------------------------------
# 1) Across the full BIOM table, keep ASVs with total counts >100.
keep_asv_first <- Matrix::rowSums(otu) > 100
otu_first <- otu[keep_asv_first, , drop = FALSE]

# 2) Exclude LH and WW; retain long cohort and Day1-Day6 only.
candidate <- metadata$cohort == "long" &
  !metadata$index %in% c("LH", "WW") &
  metadata$Day %in% day_levels &
  metadata$Time %in% time_levels

# 3) Retain individuals represented on all six day labels. Missing A-G samples
#    within a retained day are not imputed and remain visible in the sampling list.
candidate_meta <- metadata[candidate, , drop = FALSE]
day_coverage <- candidate_meta %>% distinct(index, Day) %>% count(index, name = "n_days")
retained_individuals <- sort(day_coverage$index[day_coverage$n_days == 6])
keep_samples <- candidate & metadata$index %in% retained_individuals
meta <- metadata[keep_samples, , drop = FALSE]
counts_pre_second <- otu_first[, keep_samples, drop = FALSE]

# 4) Within selected samples, keep ASVs with total counts >1000.
keep_asv_second <- Matrix::rowSums(counts_pre_second) > 1000
counts <- counts_pre_second[keep_asv_second, , drop = FALSE]

meta$Day <- factor(meta$Day, levels = day_levels)
meta$Time <- factor(meta$Time, levels = time_levels)
meta$index <- factor(meta$index, levels = retained_individuals)
meta$Day_num <- as.integer(meta$Day)
meta$Time_num <- as.integer(meta$Time)
meta$Site <- (meta$Day_num - 1L) * 7L + meta$Time_num
meta$time_hour <- unname(time_hours[as.character(meta$Time)])
meta$elapsed_hour <- (meta$Day_num - 1L) * 24 + meta$time_hour
meta$subject_day <- interaction(meta$index, meta$Day, drop = TRUE, sep = "__")
rownames(meta) <- meta$ID
stopifnot(identical(colnames(counts), meta$ID))

filter_summary <- data.frame(
  Item = c("Original BIOM samples", "Original BIOM ASVs",
           "ASVs after full-table sum >100", "Retained individuals",
           "Retained Day1-Day6 samples", "ASVs after selected-sample sum >1000",
           "Minimum retained reads/sample", "Median retained reads/sample",
           "Maximum retained reads/sample"),
  Value = c(ncol(otu), nrow(otu), nrow(otu_first), length(retained_individuals),
            ncol(counts), nrow(counts), min(Matrix::colSums(counts)),
            median(Matrix::colSums(counts)), max(Matrix::colSums(counts)))
)
write_csv(filter_summary, "filter_summary.csv")
write_csv(data.frame(index = retained_individuals), "retained_individuals.csv")

# ---- Sampling list ---------------------------------------------------------
present <- meta %>%
  transmute(index = as.character(index), Day = as.character(Day),
            Time = as.character(Time), ID, Present = TRUE)

sampling_grid <- expand_grid(index = retained_individuals,
                             Day = day_levels,
                             Time = time_levels) %>%
  left_join(present, by = c("index", "Day", "Time")) %>%
  mutate(Present = ifelse(is.na(Present), FALSE, Present),
         index = factor(index, levels = rev(retained_individuals)),
         Day = factor(Day, levels = day_levels),
         Time = factor(Time, levels = time_levels),
         Site = (as.integer(Day) - 1L) * 7L + as.integer(Time))
write_csv(sampling_grid, "sampling_list_day1_day6.csv")

sampling_by_subject_day <- sampling_grid %>%
  group_by(index, Day) %>%
  summarise(n_observed = sum(Present), n_missing = sum(!Present), .groups = "drop")
write_csv(sampling_by_subject_day, "sampling_completeness_by_subject_day.csv")

p_sampling <- ggplot(sampling_grid, aes(x = Time, y = index)) +
  geom_point(data = subset(sampling_grid, !Present), shape = 4,
             colour = "grey65", size = 3.0, stroke = 0.85) +
  geom_point(data = subset(sampling_grid, Present), aes(colour = Time),
             size = 3.1, alpha = 0.95) +
  facet_wrap(~Day, nrow = 1) +
  scale_colour_manual(values = colors1, drop = FALSE, na.translate = FALSE) +
  labs(title = "Sampling list: Day1-Day6", subtitle = "Coloured point: present; grey ×: missing",
       x = "Timepoint", y = "Subject", colour = "Time") +
  theme_classic(base_size = 12) +
  theme(strip.text.x = element_text(size = 13, colour = "black", face = "bold"),
        strip.background.x = element_rect(fill = "#F4A460", colour = "#F4A460"),
        axis.text.x = element_text(colour = "black", size = 11),
        axis.text.y = element_text(family = "Times", size = 12),
        legend.position = "bottom")
ggsave(file.path(fig_dir, "sampling_list_day1_day6.png"), p_sampling,
       width = 13.5, height = 5.4, dpi = 300)
ggsave(file.path(fig_dir, "sampling_list_day1_day6.pdf"), p_sampling,
       width = 13.5, height = 5.4)

# ---- Alpha diversity after legacy ASV filtering ---------------------------
depth <- as.numeric(Matrix::colSums(counts))
prob_x <- counts@x / rep(depth, diff(counts@p))
entropy <- counts
entropy@x <- -prob_x * log(prob_x)
squared <- counts
squared@x <- prob_x^2

alpha <- cbind(meta,
               Observed = as.numeric(Matrix::colSums(counts > 0)),
               Shannon = as.numeric(Matrix::colSums(entropy)),
               Simpson = as.numeric(1 - Matrix::colSums(squared)))
write_csv(alpha %>%
            select(ID, index, Day, Time, Day_num, Time_num, Site, time_hour,
                   elapsed_hour, Observed, Shannon, Simpson),
          "alpha_diversity_per_sample.csv")

alpha_long <- alpha %>%
  select(ID, index, Day, Time, Day_num, Time_num, Site, time_hour,
         elapsed_hour, subject_day, Observed, Shannon, Simpson) %>%
  pivot_longer(c(Observed, Shannon, Simpson), names_to = "Metric", values_to = "Value")
alpha_long$Metric <- factor(alpha_long$Metric,
                            levels = c("Observed", "Shannon", "Simpson"))

site_summary <- alpha_long %>%
  group_by(Metric, Site, Day, Day_num, Time, Time_num, time_hour) %>%
  summarise(n = n(), mean = mean(Value), sd = sd(Value),
            se = sd(Value) / sqrt(n()), median = median(Value), .groups = "drop") %>%
  arrange(Metric, Site)
stopifnot(n_distinct(site_summary$Site) == 42)

# ---- ADF stationarity tests on the 42-point mean series --------------------
adf_results <- lapply(levels(alpha_long$Metric), function(metric) {
  dat <- site_summary %>% filter(Metric == metric) %>% arrange(Site)
  test <- suppressWarnings(adf.test(dat$mean, alternative = "stationary", k = 3))
  data.frame(Metric = metric, N_timepoints = nrow(dat), Lag_order = unname(test$parameter),
             Dickey_Fuller = unname(test$statistic), P_value = test$p.value,
             Interpretation = ifelse(test$p.value < 0.05,
                                     "Reject unit-root null: stationary",
                                     "Do not reject unit-root null"))
}) %>% bind_rows() %>%
  mutate(FDR = p.adjust(P_value, method = "BH"))
write_csv(adf_results, "alpha_adf_tests_42point_means.csv")

# ---- 24-hour cosinor tests -------------------------------------------------
cosinor_results <- list()
cosinor_predictions <- list()
site_cosinor_results <- list()

for (metric in levels(alpha_long$Metric)) {
  dat <- alpha_long %>% filter(Metric == metric) %>%
    mutate(DayF = factor(Day_num), index = factor(index), subject_day = factor(subject_day),
           sin24 = sin(2 * pi * time_hour / 24),
           cos24 = cos(2 * pi * time_hour / 24))

  null <- suppressMessages(lmer(Value ~ DayF + (1 | index) + (1 | subject_day),
                                data = dat, REML = FALSE,
                                control = lmerControl(optimizer = "bobyqa")))
  full <- suppressMessages(lmer(Value ~ DayF + sin24 + cos24 +
                                  (1 | index) + (1 | subject_day),
                                data = dat, REML = FALSE,
                                control = lmerControl(optimizer = "bobyqa")))
  cmp <- anova(null, full)
  b <- fixef(full)
  bsin <- unname(b["sin24"])
  bcos <- unname(b["cos24"])
  amplitude <- sqrt(bsin^2 + bcos^2)
  acrophase <- (atan2(bsin, bcos) * 24 / (2 * pi)) %% 24
  day_offsets <- c(0, unname(b[grep("^DayF", names(b))]))
  mesor <- unname(b["(Intercept)"]) + mean(day_offsets)
  cosinor_results[[metric]] <- data.frame(
    Method = "Sample-level mixed cosinor", Metric = metric, N_samples = nrow(dat),
    Period_hours = 24, Mesor = mesor, Amplitude = amplitude,
    Relative_amplitude = amplitude / abs(mesor), Acrophase_hour = acrophase,
    Chisq = cmp$Chisq[2], Df = 2L, P_value = cmp$`Pr(>Chisq)`[2],
    Singular_fit = isSingular(full)
  )

  newdat <- site_summary %>% filter(Metric == metric) %>%
    mutate(DayF = factor(Day_num, levels = levels(dat$DayF)),
           index = dat$index[1], subject_day = dat$subject_day[1],
           sin24 = sin(2 * pi * time_hour / 24),
           cos24 = cos(2 * pi * time_hour / 24))
  newdat$Cosinor_fitted <- as.numeric(predict(full, newdata = newdat, re.form = NA))
  cosinor_predictions[[metric]] <- newdat

  # Classical cosinor on the 42 site means, reported as a sensitivity analysis.
  site_dat <- site_summary %>% filter(Metric == metric) %>%
    mutate(DayF = factor(Day_num), sin24 = sin(2 * pi * time_hour / 24),
           cos24 = cos(2 * pi * time_hour / 24))
  lm_null <- lm(mean ~ DayF, data = site_dat)
  lm_full <- lm(mean ~ DayF + sin24 + cos24, data = site_dat)
  lm_cmp <- anova(lm_null, lm_full)
  lb <- coef(lm_full)
  lamp <- sqrt(unname(lb["sin24"])^2 + unname(lb["cos24"])^2)
  lphase <- (atan2(unname(lb["sin24"]), unname(lb["cos24"])) * 24 / (2 * pi)) %% 24
  lday_offsets <- c(0, unname(lb[grep("^DayF", names(lb))]))
  lmesor <- unname(lb["(Intercept)"]) + mean(lday_offsets)
  site_cosinor_results[[metric]] <- data.frame(
    Method = "42-point mean classical cosinor", Metric = metric, N_samples = nrow(site_dat),
    Period_hours = 24, Mesor = lmesor, Amplitude = lamp,
    Relative_amplitude = lamp / abs(lmesor), Acrophase_hour = lphase,
    Chisq = NA_real_, Df = 2L, P_value = lm_cmp$`Pr(>F)`[2], Singular_fit = FALSE
  )
}

cosinor_results <- bind_rows(cosinor_results) %>%
  mutate(FDR = p.adjust(P_value, method = "BH"))
site_cosinor_results <- bind_rows(site_cosinor_results) %>%
  mutate(FDR = p.adjust(P_value, method = "BH"))
cosinor_all <- bind_rows(cosinor_results, site_cosinor_results)
write_csv(cosinor_all, "alpha_24h_cosinor_tests.csv")

cosinor_predictions <- bind_rows(cosinor_predictions)
site_summary <- site_summary %>%
  left_join(cosinor_predictions %>% select(Metric, Site, Cosinor_fitted),
            by = c("Metric", "Site"))
write_csv(site_summary, "alpha_diversity_42point_summary.csv")

# ---- Curves ---------------------------------------------------------------
boundary_shades <- data.frame(xmin = c(6.5, 13.5, 20.5, 27.5, 34.5),
                              xmax = c(8.5, 15.5, 22.5, 29.5, 36.5))

p_alpha_all <- ggplot() +
  geom_rect(data = boundary_shades,
            aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
            inherit.aes = FALSE, fill = "grey75", alpha = 0.35) +
  geom_point(data = alpha_long, aes(Site, Value, colour = Time),
             size = 1.0, alpha = 0.18) +
  geom_ribbon(data = site_summary,
              aes(Site, ymin = mean - se, ymax = mean + se),
              fill = "darkgoldenrod1", alpha = 0.18) +
  geom_line(data = site_summary, aes(Site, mean),
            colour = "darkgoldenrod1", linewidth = 1.05) +
  geom_line(data = site_summary, aes(Site, Cosinor_fitted),
            colour = "black", linewidth = 0.75, linetype = 2) +
  geom_point(data = site_summary, aes(Site, mean, colour = Time), size = 2.15) +
  scale_colour_manual(values = colors1, drop = FALSE) +
  scale_x_continuous(breaks = seq(1, 42, 7), minor_breaks = 1:42,
                     labels = paste0("Day", 1:6, "-A"), limits = c(0.5, 42.5)) +
  facet_wrap(~Metric, ncol = 1, scales = "free_y") +
  labs(title = "Alpha diversity across 42 sampling points",
       subtitle = "Gold: observed mean ± SE; black dashed: 24-h mixed cosinor fit",
       x = "Sampling point", y = NULL, colour = "Time") +
  theme(legend.position = "bottom", axis.text.x = element_text(angle = 25, hjust = 1))
ggsave(file.path(fig_dir, "alpha_diversity_42_timepoints.png"), p_alpha_all,
       width = 11.5, height = 10.5, dpi = 300)
ggsave(file.path(fig_dir, "alpha_diversity_42_timepoints.pdf"), p_alpha_all,
       width = 11.5, height = 10.5)

shannon_raw <- alpha_long %>% filter(Metric == "Shannon")
shannon_summary <- site_summary %>% filter(Metric == "Shannon")
p_shannon <- ggplot() +
  geom_rect(data = boundary_shades,
            aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
            inherit.aes = FALSE, fill = "grey75", alpha = 0.40) +
  geom_point(data = shannon_raw, aes(Site, Value, colour = Time, fill = Time),
             size = 2, alpha = 0.40) +
  geom_smooth(data = shannon_raw, aes(Site, Value), method = "loess", span = 0.30,
              se = FALSE, linewidth = 1.4, colour = "darkgoldenrod1") +
  geom_line(data = shannon_summary, aes(Site, Cosinor_fitted),
            colour = "black", linewidth = 0.8, linetype = 2) +
  scale_colour_manual(values = colors1, drop = FALSE) +
  scale_fill_manual(values = colors1, drop = FALSE) +
  scale_x_continuous(breaks = seq(0, 42, 7), minor_breaks = 1:42,
                     limits = c(0.5, 42.5)) +
  labs(title = "Shannon Index", subtitle = "Legacy-style LOESS with 24-h cosinor fit (black dashed)",
       x = "Sampling Point", y = "Shannon Index") +
  theme_bw(base_size = 12) +
  theme(legend.position = "none", panel.grid.minor = element_blank())
ggsave(file.path(fig_dir, "shannon_42_timepoints_legacy_palette.png"), p_shannon,
       width = 10.5, height = 5.8, dpi = 300)
ggsave(file.path(fig_dir, "shannon_42_timepoints_legacy_palette.pdf"), p_shannon,
       width = 10.5, height = 5.8)

individual_grid <- expand_grid(index = factor(retained_individuals, levels = retained_individuals),
                               Site = 1:42) %>%
  left_join(alpha %>% transmute(index, Site, Time, Shannon),
            by = c("index", "Site")) %>%
  mutate(Time = factor(Time, levels = time_levels))

p_individual <- ggplot(individual_grid, aes(Site, Shannon, group = index)) +
  geom_rect(data = boundary_shades,
            aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
            inherit.aes = FALSE, fill = "grey80", alpha = 0.28) +
  geom_line(colour = "darkgoldenrod1", linewidth = 0.65, na.rm = FALSE) +
  geom_point(aes(colour = Time), size = 1.65, alpha = 0.85, na.rm = TRUE) +
  scale_colour_manual(values = colors1, drop = FALSE, na.translate = FALSE) +
  scale_x_continuous(breaks = seq(0, 42, 7), limits = c(0.5, 42.5)) +
  facet_wrap(~index, ncol = 2, scales = "free_y") +
  labs(title = "Individual Shannon trajectories: Day1-Day6",
       x = "Sampling Point", y = "Shannon Index", colour = "Time") +
  theme_light(base_size = 11) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())
ggsave(file.path(fig_dir, "shannon_42_timepoints_by_individual.png"), p_individual,
       width = 11.5, height = 12.5, dpi = 300)

# ---- Genus-level sample PCoA (Bray-Curtis) --------------------------------
# Aggregate all retained ASVs at genus level. ASVs lacking a named genus are
# retained as family-level unclassified groups rather than being discarded.
taxonomy_pcoa <- read.delim(file.path(base_dir, "silva.taxonomy.txt"), sep = "\t",
                            check.names = FALSE, stringsAsFactors = FALSE)
tax_idx_pcoa <- match(rownames(counts), taxonomy_pcoa$OTU_ID)
stopifnot(!anyNA(tax_idx_pcoa))
tax_pcoa <- taxonomy_pcoa[tax_idx_pcoa, , drop = FALSE]
genus_name_pcoa <- trimws(as.character(tax_pcoa$Genus))
family_name_pcoa <- trimws(as.character(tax_pcoa$Family))
phylum_name_pcoa <- trimws(as.character(tax_pcoa$Phylum))
bad_genus_pcoa <- is.na(genus_name_pcoa) | genus_name_pcoa == "" |
  genus_name_pcoa %in% c("Unclassified", "uncultured", "unknown", "NA")
bad_family_pcoa <- is.na(family_name_pcoa) | family_name_pcoa == ""
family_fallback_pcoa <- ifelse(bad_family_pcoa, phylum_name_pcoa, family_name_pcoa)
family_fallback_pcoa[is.na(family_fallback_pcoa) | family_fallback_pcoa == ""] <- "unknown"
genus_name_pcoa[bad_genus_pcoa] <- paste0("Unclassified_", family_fallback_pcoa[bad_genus_pcoa])
phylum_name_pcoa[is.na(phylum_name_pcoa) | phylum_name_pcoa == ""] <- "Unclassified"
genus_key_pcoa <- paste(phylum_name_pcoa, genus_name_pcoa, sep = "|||")
genus_factor_pcoa <- factor(genus_key_pcoa, levels = unique(genus_key_pcoa))
genus_map_pcoa <- sparseMatrix(i = seq_along(genus_factor_pcoa),
                               j = as.integer(genus_factor_pcoa), x = 1,
                               dims = c(length(genus_factor_pcoa), nlevels(genus_factor_pcoa)))
genus_counts_pcoa <- t(genus_map_pcoa) %*% counts
rownames(genus_counts_pcoa) <- levels(genus_factor_pcoa)
colnames(genus_counts_pcoa) <- colnames(counts)
genus_ra_pcoa <- sweep(as.matrix(genus_counts_pcoa), 2,
                       Matrix::colSums(genus_counts_pcoa), "/")
bray <- vegan::vegdist(t(genus_ra_pcoa), method = "bray")
pcoa <- cmdscale(bray, k = 2, eig = TRUE, add = TRUE)
positive_eigenvalues <- pcoa$eig[pcoa$eig > 0]
pcoa_variance <- 100 * pcoa$eig[1:2] / sum(positive_eigenvalues)

pcoa_df <- data.frame(
  ID = rownames(pcoa$points),
  PCoA1 = pcoa$points[, 1],
  PCoA2 = pcoa$points[, 2],
  stringsAsFactors = FALSE
) %>%
  left_join(meta %>% transmute(ID, index = as.character(index),
                               Day = as.character(Day), Time = as.character(Time),
                               Site), by = "ID") %>%
  mutate(Day = factor(Day, levels = day_levels),
         Time = factor(Time, levels = time_levels))
write_csv(pcoa_df, "sample_pcoa_bray_genus_coordinates.csv")

pcoa_axis <- data.frame(
  Axis = c("PCoA1", "PCoA2"),
  Eigenvalue = pcoa$eig[1:2],
  Explained_variance_percent = pcoa_variance
)
write_csv(pcoa_axis, "sample_pcoa_bray_genus_axis_variance.csv")

p_pcoa <- ggplot(pcoa_df, aes(PCoA1, PCoA2)) +
  stat_ellipse(aes(colour = Time, group = Time), level = 0.68,
               linewidth = 0.75, alpha = 0.80, show.legend = FALSE) +
  geom_point(aes(fill = Time), shape = 21, colour = "black", stroke = 0.45,
             size = 3.0, alpha = 0.88) +
  geom_hline(yintercept = 0, linewidth = 0.35, linetype = 3, colour = "grey60") +
  geom_vline(xintercept = 0, linewidth = 0.35, linetype = 3, colour = "grey60") +
  scale_colour_manual(values = colors1, drop = FALSE) +
  scale_fill_manual(values = colors1, drop = FALSE) +
  labs(title = "Genus-level Bray-Curtis PCoA",
       subtitle = "Day1-Day6 samples; colour marks A-G timepoints",
       x = sprintf("PCoA1 (%.1f%%)", pcoa_variance[1]),
       y = sprintf("PCoA2 (%.1f%%)", pcoa_variance[2]),
       colour = "Time", fill = "Time") +
  theme_classic(base_size = 12) +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.7),
        legend.position = "right", plot.title = element_text(face = "bold", hjust = 0.5))
ggsave(file.path(fig_dir, "sample_pcoa_bray_genus_day1_day6.png"), p_pcoa,
       width = 9.2, height = 7.2, dpi = 300)
ggsave(file.path(fig_dir, "sample_pcoa_bray_genus_day1_day6.pdf"), p_pcoa,
       width = 9.2, height = 7.2)

p_pcoa_facet <- ggplot(pcoa_df, aes(PCoA1, PCoA2)) +
  geom_point(aes(fill = Time), shape = 21, colour = "black", stroke = 0.4,
             size = 2.8, alpha = 0.90) +
  geom_hline(yintercept = 0, linewidth = 0.3, linetype = 3, colour = "grey65") +
  geom_vline(xintercept = 0, linewidth = 0.3, linetype = 3, colour = "grey65") +
  facet_wrap(~Day, ncol = 3) +
  scale_fill_manual(values = colors1, drop = FALSE) +
  labs(title = "Genus-level Bray-Curtis PCoA by sampling day",
       x = sprintf("PCoA1 (%.1f%%)", pcoa_variance[1]),
       y = sprintf("PCoA2 (%.1f%%)", pcoa_variance[2]), fill = "Time") +
  theme_classic(base_size = 11) +
  theme(strip.background = element_rect(fill = "#F4A460", colour = "#F4A460"),
        strip.text = element_text(face = "bold"), legend.position = "bottom",
        plot.title = element_text(face = "bold", hjust = 0.5))
ggsave(file.path(fig_dir, "sample_pcoa_bray_genus_faceted_by_day.png"), p_pcoa_facet,
       width = 10.5, height = 8.2, dpi = 300)
ggsave(file.path(fig_dir, "sample_pcoa_bray_genus_faceted_by_day.pdf"), p_pcoa_facet,
       width = 10.5, height = 8.2)

# ---- Paired A-B distances and identification of distant B samples ---------
bray_matrix <- as.matrix(bray)
ab_meta <- meta %>%
  filter(as.character(Time) %in% c("A", "B")) %>%
  transmute(ID, index = as.character(index), Day = as.character(Day),
            Time = as.character(Time), Site)
a_meta <- ab_meta %>% filter(Time == "A") %>%
  transmute(index, Day, A_ID = ID, A_Site = Site)
b_meta <- ab_meta %>% filter(Time == "B") %>%
  transmute(index, Day, B_ID = ID, B_Site = Site)
ab_pairs <- inner_join(a_meta, b_meta, by = c("index", "Day")) %>%
  rowwise() %>%
  mutate(Bray_Curtis = bray_matrix[A_ID, B_ID],
         PCoA_2D_distance = sqrt(
           (pcoa_df$PCoA1[match(A_ID, pcoa_df$ID)] - pcoa_df$PCoA1[match(B_ID, pcoa_df$ID)])^2 +
             (pcoa_df$PCoA2[match(A_ID, pcoa_df$ID)] - pcoa_df$PCoA2[match(B_ID, pcoa_df$ID)])^2
         )) %>%
  ungroup() %>%
  arrange(desc(Bray_Curtis))

q1_ab <- quantile(ab_pairs$Bray_Curtis, 0.25, names = FALSE)
q3_ab <- quantile(ab_pairs$Bray_Curtis, 0.75, names = FALSE)
iqr_ab <- IQR(ab_pairs$Bray_Curtis)
far_threshold_ab <- q3_ab + 1.5 * iqr_ab
ab_pairs <- ab_pairs %>%
  mutate(Rank = row_number(),
         Tukey_far_outlier = Bray_Curtis > far_threshold_ab,
         Top10 = Rank <= min(10, n()),
         B_label = paste0(index, "-", Day, "\n", B_ID)) %>%
  select(Rank, index, Day, A_ID, B_ID, A_Site, B_Site,
         Bray_Curtis, PCoA_2D_distance, Tukey_far_outlier, Top10, B_label)
write_csv(ab_pairs, "paired_A_B_genus_bray_distances.csv")

ab_summary <- data.frame(
  Metric = c("Number of complete A-B pairs", "Minimum Bray-Curtis",
             "Median Bray-Curtis", "Mean Bray-Curtis", "Q1", "Q3", "IQR",
             "Tukey far threshold (Q3 + 1.5*IQR)", "Number above Tukey threshold"),
  Value = c(nrow(ab_pairs), min(ab_pairs$Bray_Curtis), median(ab_pairs$Bray_Curtis),
            mean(ab_pairs$Bray_Curtis), q1_ab, q3_ab, iqr_ab, far_threshold_ab,
            sum(ab_pairs$Tukey_far_outlier))
)
write_csv(ab_summary, "paired_A_B_genus_bray_distance_summary.csv")

ab_plot_df <- ab_pairs %>%
  select(index, Day, A_ID, B_ID, Bray_Curtis, Tukey_far_outlier, Top10, B_label) %>%
  pivot_longer(c(A_ID, B_ID), names_to = "Point", values_to = "ID") %>%
  left_join(pcoa_df %>% select(ID, PCoA1, PCoA2), by = "ID") %>%
  mutate(Time = ifelse(Point == "A_ID", "A", "B"),
         Pair = paste(index, Day, sep = "_"),
         Label = ifelse(Point == "B_ID" & (Tukey_far_outlier | Top10), B_label, NA_character_))

p_ab <- ggplot(ab_plot_df, aes(PCoA1, PCoA2)) +
  geom_line(aes(group = Pair, colour = Bray_Curtis), linewidth = 0.65, alpha = 0.55) +
  geom_point(aes(fill = Time), shape = 21, colour = "black", stroke = 0.45,
             size = 3.0, alpha = 0.92) +
  ggrepel::geom_text_repel(aes(label = Label), size = 3.0, colour = "black",
                           box.padding = 0.35, point.padding = 0.25,
                           min.segment.length = 0, max.overlaps = Inf,
                           seed = 20260802, show.legend = FALSE) +
  scale_fill_manual(values = colors1[c("A", "B")], limits = c("A", "B")) +
  scale_colour_gradient(low = "grey75", high = "#7F0000") +
  labs(title = "Paired A-B positions in genus-level PCoA",
       subtitle = "Labels identify the 10 pairs with the largest full Bray-Curtis distance",
       x = sprintf("PCoA1 (%.1f%%)", pcoa_variance[1]),
       y = sprintf("PCoA2 (%.1f%%)", pcoa_variance[2]),
       fill = "Time", colour = "Full Bray-Curtis") +
  theme_classic(base_size = 12) +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.7),
        plot.title = element_text(face = "bold", hjust = 0.5))
ggsave(file.path(fig_dir, "paired_A_B_distant_samples_genus_pcoa.png"), p_ab,
       width = 11.5, height = 8.2, dpi = 300)
ggsave(file.path(fig_dir, "paired_A_B_distant_samples_genus_pcoa.pdf"), p_ab,
       width = 11.5, height = 8.2)

top10_ab <- ab_pairs %>% filter(Top10) %>%
  mutate(Display_label = paste0(B_ID, "  (", index, ", metadata ", Day, ")"),
         Display_label = factor(Display_label, levels = rev(Display_label)))
p_ab_rank <- ggplot(top10_ab, aes(Bray_Curtis, Display_label)) +
  geom_segment(aes(x = 0, xend = Bray_Curtis, yend = Display_label),
               colour = "#B8CCE4", linewidth = 1.1) +
  geom_point(shape = 21, fill = colors1[["B"]], colour = "black",
             stroke = 0.5, size = 3.6) +
  geom_text(aes(label = sprintf("%.3f", Bray_Curtis)), hjust = -0.25, size = 3.5) +
  scale_x_continuous(limits = c(0, max(top10_ab$Bray_Curtis) * 1.12),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(title = "Ten largest paired A-B genus-level Bray-Curtis distances",
       subtitle = "B sample ID, participant and metadata Day are shown",
       x = "Paired A-B Bray-Curtis distance", y = NULL) +
  theme_classic(base_size = 12) +
  theme(axis.text.y = element_text(colour = "black"),
        plot.title = element_text(face = "bold", hjust = 0.5))
ggsave(file.path(fig_dir, "paired_A_B_top10_genus_bray_distances.png"), p_ab_rank,
       width = 9.8, height = 6.7, dpi = 300)
ggsave(file.path(fig_dir, "paired_A_B_top10_genus_bray_distances.pdf"), p_ab_rank,
       width = 9.8, height = 6.7)

# ---- Genus-level PCoA after removing the original Top-10 A-B pairs --------
excluded_ab <- ab_pairs %>%
  filter(Top10) %>%
  select(Rank, index, Day, A_ID, B_ID, Bray_Curtis) %>%
  pivot_longer(c(A_ID, B_ID), names_to = "Removed_point", values_to = "ID") %>%
  mutate(Time = ifelse(Removed_point == "A_ID", "A", "B")) %>%
  arrange(Rank, Time)
write_csv(excluded_ab, "pcoa_excluded_top10_A_B_samples.csv")

excluded_ids <- unique(excluded_ab$ID)
keep_after_ab <- !colnames(genus_ra_pcoa) %in% excluded_ids
stopifnot(length(excluded_ids) == 20, sum(keep_after_ab) == ncol(genus_ra_pcoa) - 20)

bray_after_ab <- vegan::vegdist(t(genus_ra_pcoa[, keep_after_ab, drop = FALSE]),
                                method = "bray")
pcoa_after_ab <- cmdscale(bray_after_ab, k = 2, eig = TRUE, add = TRUE)
positive_eigenvalues_after_ab <- pcoa_after_ab$eig[pcoa_after_ab$eig > 0]
pcoa_variance_after_ab <- 100 * pcoa_after_ab$eig[1:2] /
  sum(positive_eigenvalues_after_ab)

pcoa_after_ab_df <- data.frame(
  ID = rownames(pcoa_after_ab$points),
  PCoA1 = pcoa_after_ab$points[, 1],
  PCoA2 = pcoa_after_ab$points[, 2],
  stringsAsFactors = FALSE
) %>%
  left_join(meta %>% transmute(ID, index = as.character(index),
                               Day = as.character(Day), Time = as.character(Time),
                               Site), by = "ID") %>%
  mutate(Day = factor(Day, levels = day_levels),
         Time = factor(Time, levels = time_levels))
write_csv(pcoa_after_ab_df,
          "sample_pcoa_bray_genus_after_removing_top10_AB_coordinates.csv")

pcoa_after_ab_axis <- data.frame(
  Axis = c("PCoA1", "PCoA2"),
  Eigenvalue = pcoa_after_ab$eig[1:2],
  Explained_variance_percent = pcoa_variance_after_ab
)
write_csv(pcoa_after_ab_axis,
          "sample_pcoa_bray_genus_after_removing_top10_AB_axis_variance.csv")

p_pcoa_after_ab <- ggplot(pcoa_after_ab_df, aes(PCoA1, PCoA2)) +
  stat_ellipse(aes(colour = Time, group = Time), level = 0.68,
               linewidth = 0.75, alpha = 0.80, show.legend = FALSE) +
  geom_point(aes(fill = Time), shape = 21, colour = "black", stroke = 0.45,
             size = 3.0, alpha = 0.88) +
  geom_hline(yintercept = 0, linewidth = 0.35, linetype = 3, colour = "grey60") +
  geom_vline(xintercept = 0, linewidth = 0.35, linetype = 3, colour = "grey60") +
  scale_colour_manual(values = colors1, drop = FALSE) +
  scale_fill_manual(values = colors1, drop = FALSE) +
  labs(title = "Genus-level Bray-Curtis PCoA",
       subtitle = "After removing both A and B samples from the 10 most distant original pairs (n = 285)",
       x = sprintf("PCoA1 (%.1f%%)", pcoa_variance_after_ab[1]),
       y = sprintf("PCoA2 (%.1f%%)", pcoa_variance_after_ab[2]),
       colour = "Time", fill = "Time") +
  theme_classic(base_size = 12) +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.7),
        legend.position = "right", plot.title = element_text(face = "bold", hjust = 0.5))
ggsave(file.path(fig_dir, "sample_pcoa_bray_genus_after_removing_top10_AB.png"),
       p_pcoa_after_ab, width = 9.2, height = 7.2, dpi = 300)
ggsave(file.path(fig_dir, "sample_pcoa_bray_genus_after_removing_top10_AB.pdf"),
       p_pcoa_after_ab, width = 9.2, height = 7.2)

# ---- Genus-level PCoA after removing all CRZ, DSL and CY samples -----------
excluded_subjects <- c("CRZ", "DSL", "CY")
excluded_subject_samples <- meta %>%
  filter(as.character(index) %in% excluded_subjects) %>%
  transmute(ID, index = as.character(index), Day = as.character(Day),
            Time = as.character(Time), Site) %>%
  arrange(index, Day, Time)
write_csv(excluded_subject_samples,
          "pcoa_excluded_all_CRZ_DSL_CY_samples.csv")

keep_after_subjects <- !colnames(genus_ra_pcoa) %in% excluded_subject_samples$ID
stopifnot(sum(keep_after_subjects) == ncol(genus_ra_pcoa) - nrow(excluded_subject_samples))
bray_after_subjects <- vegan::vegdist(
  t(genus_ra_pcoa[, keep_after_subjects, drop = FALSE]), method = "bray"
)
pcoa_after_subjects <- cmdscale(bray_after_subjects, k = 2, eig = TRUE, add = TRUE)
positive_eigenvalues_after_subjects <-
  pcoa_after_subjects$eig[pcoa_after_subjects$eig > 0]
pcoa_variance_after_subjects <- 100 * pcoa_after_subjects$eig[1:2] /
  sum(positive_eigenvalues_after_subjects)

pcoa_after_subjects_df <- data.frame(
  ID = rownames(pcoa_after_subjects$points),
  PCoA1 = pcoa_after_subjects$points[, 1],
  PCoA2 = pcoa_after_subjects$points[, 2],
  stringsAsFactors = FALSE
) %>%
  left_join(meta %>% transmute(ID, index = as.character(index),
                               Day = as.character(Day), Time = as.character(Time),
                               Site), by = "ID") %>%
  mutate(Day = factor(Day, levels = day_levels),
         Time = factor(Time, levels = time_levels))
write_csv(pcoa_after_subjects_df,
          "sample_pcoa_bray_genus_after_removing_CRZ_DSL_CY_coordinates.csv")

pcoa_after_subjects_axis <- data.frame(
  Axis = c("PCoA1", "PCoA2"),
  Eigenvalue = pcoa_after_subjects$eig[1:2],
  Explained_variance_percent = pcoa_variance_after_subjects
)
write_csv(pcoa_after_subjects_axis,
          "sample_pcoa_bray_genus_after_removing_CRZ_DSL_CY_axis_variance.csv")

p_pcoa_after_subjects <- ggplot(pcoa_after_subjects_df, aes(PCoA1, PCoA2)) +
  stat_ellipse(aes(colour = Time, group = Time), level = 0.68,
               linewidth = 0.75, alpha = 0.80, show.legend = FALSE) +
  geom_point(aes(fill = Time), shape = 21, colour = "black", stroke = 0.45,
             size = 3.0, alpha = 0.88) +
  geom_hline(yintercept = 0, linewidth = 0.35, linetype = 3, colour = "grey60") +
  geom_vline(xintercept = 0, linewidth = 0.35, linetype = 3, colour = "grey60") +
  scale_colour_manual(values = colors1, drop = FALSE) +
  scale_fill_manual(values = colors1, drop = FALSE) +
  labs(title = "Genus-level Bray-Curtis PCoA",
       subtitle = sprintf("After removing all CRZ, DSL and CY samples (n = %d)",
                          nrow(pcoa_after_subjects_df)),
       x = sprintf("PCoA1 (%.1f%%)", pcoa_variance_after_subjects[1]),
       y = sprintf("PCoA2 (%.1f%%)", pcoa_variance_after_subjects[2]),
       colour = "Time", fill = "Time") +
  theme_classic(base_size = 12) +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.7),
        legend.position = "right", plot.title = element_text(face = "bold", hjust = 0.5))
ggsave(file.path(fig_dir,
                 "sample_pcoa_bray_genus_after_removing_CRZ_DSL_CY.png"),
       p_pcoa_after_subjects, width = 9.2, height = 7.2, dpi = 300)
ggsave(file.path(fig_dir,
                 "sample_pcoa_bray_genus_after_removing_CRZ_DSL_CY.pdf"),
       p_pcoa_after_subjects, width = 9.2, height = 7.2)

# ---- Top-20 genus composition across 42 sampling points --------------------
taxonomy <- read.delim(file.path(base_dir, "silva.taxonomy.txt"), sep = "\t",
                       check.names = FALSE, stringsAsFactors = FALSE)
tax_idx <- match(rownames(counts), taxonomy$OTU_ID)
stopifnot(!anyNA(tax_idx))
tax_selected <- taxonomy[tax_idx, , drop = FALSE]

# Match the legacy composition style by ranking named/annotated genera only.
# Relative abundance denominators still include every retained ASV, so the Top
# 20 area is not renormalized to 100%.
valid_genus <- !is.na(tax_selected$Genus) & trimws(tax_selected$Genus) != "" &
  !trimws(tax_selected$Genus) %in% c("Unclassified", "uncultured", "unknown", "NA")
tax_named <- tax_selected[valid_genus, , drop = FALSE]
counts_named <- counts[valid_genus, , drop = FALSE]
tax_named$Phylum_label <- ifelse(is.na(tax_named$Phylum) | trimws(tax_named$Phylum) == "",
                                 "Unclassified", trimws(tax_named$Phylum))
tax_named$Genus_label <- trimws(tax_named$Genus)
tax_named$Taxon_key <- paste(tax_named$Phylum_label, tax_named$Genus_label, sep = "|||" )

taxon_factor <- factor(tax_named$Taxon_key, levels = unique(tax_named$Taxon_key))
taxon_map <- sparseMatrix(i = seq_along(taxon_factor), j = as.integer(taxon_factor), x = 1,
                          dims = c(length(taxon_factor), nlevels(taxon_factor)))
genus_counts <- t(taxon_map) %*% counts_named
rownames(genus_counts) <- levels(taxon_factor)
colnames(genus_counts) <- colnames(counts_named)
genus_ra <- sweep(as.matrix(genus_counts), 2, Matrix::colSums(counts), "/") * 100

key_parts <- strsplit(rownames(genus_ra), "\\|\\|\\|")
genus_stats <- data.frame(
  Taxon_key = rownames(genus_ra),
  Phylum = vapply(key_parts, `[`, character(1), 1),
  Genus = vapply(key_parts, `[`, character(1), 2),
  Mean_RA_percent = rowMeans(genus_ra),
  Median_RA_percent = apply(genus_ra, 1, median),
  Prevalence = rowMeans(genus_ra > 0),
  stringsAsFactors = FALSE
) %>% arrange(desc(Mean_RA_percent))

top20_stats <- genus_stats %>% slice_head(n = 20) %>% mutate(Rank = row_number()) %>%
  select(Rank, Genus, Phylum, Mean_RA_percent, Median_RA_percent, Prevalence, Taxon_key)
write_csv(top20_stats, "top20_genera_overall.csv")

top_keys <- top20_stats$Taxon_key
top_ra_long <- as.data.frame(as.table(genus_ra[top_keys, , drop = FALSE]),
                             responseName = "RA_percent", stringsAsFactors = FALSE)
names(top_ra_long)[1:2] <- c("Taxon_key", "ID")
top_ra_long <- top_ra_long %>%
  mutate(Taxon_key = as.character(Taxon_key), ID = as.character(ID)) %>%
  left_join(meta %>% transmute(ID, Site, Day, Time), by = "ID") %>%
  left_join(top20_stats %>% select(Taxon_key, Rank, Genus, Phylum), by = "Taxon_key")

top20_site <- top_ra_long %>%
  group_by(Site, Day, Time, Taxon_key, Rank, Genus, Phylum) %>%
  summarise(n = n(), Mean_RA_percent = mean(RA_percent),
            SE_RA_percent = sd(RA_percent) / sqrt(n()), .groups = "drop") %>%
  arrange(Site, desc(Rank))
write_csv(top20_site, "top20_genera_42point_mean_RA.csv")

# Fixed genus colours matched to the colour blocks in the user-provided figure.
# The two genera present in the current Top 20 but absent from the reference
# figure receive supplementary colours from their corresponding phylum family.
reference_genus_colors <- c(
  "Actinomyces" = "#82D67C",
  "Rothia" = "#00A65A",
  "Capnocytophaga" = "#FFF3A1",
  "Porphyromonas" = "#FFC766",
  "Prevotella" = "#FF9700",
  "Prevotella 7" = "#E64A00",
  "Campylobacter" = "#8299C2",
  "[Eubacterium] nodatum group" = "#D4A6D6",
  "Gemella" = "#C77DC7",
  "Granulicatella" = "#E449A8",
  "Oribacterium" = "#F0008A",
  "Peptostreptococcus" = "#D0006F",
  "Streptococcus" = "#B5004B",
  "Veillonella" = "#790018",
  "Fusobacterium" = "#4CC3B0",
  "Leptotrichia" = "#00A875",
  "SR1 bacterium oral taxon 875" = "#F3B500",
  "Lautropia" = "#F05A10",
  "Neisseria" = "#B73800",
  "Treponema 2" = "#666666",
  "Atopobium" = "#47B96F",
  "Lachnoanaerobaculum" = "#91003F"
)

top20_colors <- setNames(unname(reference_genus_colors[top20_stats$Genus]),
                         top20_stats$Taxon_key)
if (anyNA(top20_colors)) {
  fallback <- grDevices::hcl.colors(sum(is.na(top20_colors)), palette = "Dark 3")
  top20_colors[is.na(top20_colors)] <- fallback
}

# Reproduce the vertical stacking order in the reference figure: grey/brown at
# the bottom, then Proteobacteria/Fusobacteria/Firmicutes/Bacteroidetes, and
# green Actinobacteria at the top.
reference_stack_bottom_to_top <- c(
  "Treponema 2", "Neisseria", "Lautropia", "SR1 bacterium oral taxon 875",
  "Leptotrichia", "Fusobacterium", "Veillonella", "Streptococcus",
  "Peptostreptococcus", "Oribacterium", "Lachnoanaerobaculum",
  "Granulicatella", "Gemella", "[Eubacterium] nodatum group", "Campylobacter",
  "Prevotella 7", "Prevotella", "Porphyromonas", "Capnocytophaga",
  "Atopobium", "Rothia", "Actinomyces"
)
stack_genera <- c(reference_stack_bottom_to_top[reference_stack_bottom_to_top %in% top20_stats$Genus],
                  setdiff(top20_stats$Genus, reference_stack_bottom_to_top))
stack_keys <- top20_stats$Taxon_key[match(stack_genera, top20_stats$Genus)]

reference_legend_order <- c(
  "Actinomyces", "Rothia", "Capnocytophaga", "Porphyromonas", "Prevotella",
  "Prevotella 7", "Campylobacter", "[Eubacterium] nodatum group", "Gemella",
  "Granulicatella", "Oribacterium", "Peptostreptococcus", "Streptococcus",
  "Veillonella", "Fusobacterium", "Leptotrichia", "SR1 bacterium oral taxon 875",
  "Lautropia", "Neisseria", "Treponema 2", "Atopobium", "Lachnoanaerobaculum"
)
legend_genera <- c(reference_legend_order[reference_legend_order %in% top20_stats$Genus],
                   setdiff(top20_stats$Genus, reference_legend_order))
legend_keys <- top20_stats$Taxon_key[match(legend_genera, top20_stats$Genus)]

top20_stats$Color_hex <- unname(top20_colors[top20_stats$Taxon_key])
write_csv(top20_stats, "top20_genera_overall.csv")

legend_labels <- setNames(paste0(top20_stats$Genus, "  [", top20_stats$Phylum, "]"),
                          top20_stats$Taxon_key)
top20_site$Taxon_key <- factor(top20_site$Taxon_key, levels = rev(stack_keys))

p_top20 <- ggplot(top20_site,
                  aes(x = Site, y = Mean_RA_percent, fill = Taxon_key,
                      group = Taxon_key)) +
  geom_area(position = "stack", alpha = 0.97, colour = "white", linewidth = 0.18) +
  geom_vline(xintercept = c(7.5, 14.5, 21.5, 28.5, 35.5),
             colour = "grey75", linewidth = 0.45, linetype = 2) +
  scale_fill_manual(values = top20_colors, labels = legend_labels,
                    breaks = legend_keys, drop = FALSE,
                    guide = guide_legend(ncol = 2, byrow = FALSE,
                                         override.aes = list(colour = NA))) +
  scale_x_continuous(breaks = c(1, 7, 14, 21, 28, 35, 42),
                     minor_breaks = 1:42, limits = c(0.5, 42.5)) +
  scale_y_continuous(labels = function(z) paste0(z, "%"),
                     expand = expansion(mult = c(0, 0.04))) +
  labs(title = "Top 20 genus composition across 42 sampling points",
       subtitle = "Mean relative abundance; Top 20 are not renormalized to 100%",
       x = "Sampling point (Site)", y = "Relative abundance (%)", fill = NULL) +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_line(colour = "grey90"),
        legend.position = "right", legend.text = element_text(size = 8.5),
        legend.key.height = grid::unit(0.42, "cm"),
        legend.key.width = grid::unit(0.42, "cm"),
        plot.title = element_text(face = "bold", hjust = 0.5))
ggsave(file.path(fig_dir, "top20_genus_composition_42_timepoints.png"), p_top20,
       width = 15.5, height = 7.1, dpi = 300)
ggsave(file.path(fig_dir, "top20_genus_composition_42_timepoints.pdf"), p_top20,
       width = 15.5, height = 7.1)

capture.output(sessionInfo(), file = file.path(out_dir, "sessionInfo.txt"))
cat("Day1-Day6 alpha analysis complete. Results written to", out_dir, "\n")
