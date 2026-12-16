# Panel 1b: Bray-Curtis PCoA coordinates
# Run from the package root: python3 run_panel.py --run 1b
# Source provenance and input mappings: manifest.json.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(vegan)
})

set.seed(20260906)

base_dir <- "Metagenomic"
out_dir <- file.path(base_dir, "pcoa_results")
table_dir <- file.path(out_dir, "tables")
fig_dir <- file.path(out_dir, "figures")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

write_csv <- function(x, filename) {
  write.csv(x, file.path(table_dir, filename), row.names = FALSE, na = "")
}

colors1 <- c(A = "#D73027", B = "#4575B4", C = "#91BFDB", D = "#FFFFBF",
             E = "#FEE090", F = "#FC8D59", G = "#4A1486")
time_levels <- LETTERS[1:7]
day_levels <- paste0("Day", 1:6)

# ---- Input and validation --------------------------------------------------
metadata <- read.delim(file.path(base_dir, "metatable.txt"), check.names = FALSE,
                       stringsAsFactors = FALSE, row.names = 1)
species_table <- read.delim(file.path(base_dir, "Species_table.txt"),
                            check.names = FALSE, stringsAsFactors = FALSE)
taxonomy <- read.delim(file.path(base_dir, "Tax_table.txt"),
                       check.names = FALSE, stringsAsFactors = FALSE)

sample_ids <- names(species_table)[names(species_table) %in% rownames(metadata)]
stopifnot(length(sample_ids) == nrow(metadata), !anyDuplicated(sample_ids),
          all(species_table$Species %in% taxonomy$OTU_ID))

species_abundance <- as.matrix(species_table[, sample_ids, drop = FALSE])
storage.mode(species_abundance) <- "double"
rownames(species_abundance) <- species_table$Species
metadata <- metadata[sample_ids, , drop = FALSE]
metadata$ID <- sample_ids
metadata$Time <- factor(metadata$Time, levels = time_levels)
metadata$Day <- factor(metadata$Day, levels = day_levels)
metadata$index <- factor(metadata$index)
stopifnot(all(is.finite(species_abundance)), all(species_abundance >= 0),
          all(abs(colSums(species_abundance) - 100) < 0.01))

tax_idx <- match(rownames(species_abundance), taxonomy$OTU_ID)
tax_selected <- taxonomy[tax_idx, , drop = FALSE]
genus_label <- trimws(as.character(tax_selected$Genus))
family_label <- trimws(as.character(tax_selected$Family))
phylum_label <- trimws(as.character(tax_selected$Phylum))
bad_genus <- is.na(genus_label) | genus_label == "" |
  genus_label %in% c("Unclassified", "uncultured", "unknown", "NA")
bad_family <- is.na(family_label) | family_label == ""
family_label[bad_family] <- phylum_label[bad_family]
family_label[is.na(family_label) | family_label == ""] <- "unknown"
genus_label[bad_genus] <- paste0("Unclassified_", family_label[bad_genus])
phylum_label[is.na(phylum_label) | phylum_label == ""] <- "Unclassified"
genus_key <- paste(phylum_label, genus_label, sep = "|||")

genus_abundance <- rowsum(species_abundance, group = genus_key, reorder = FALSE)

# Normalize both levels to fractions to absorb the small rounding error in the
# input percentages. This leaves Bray-Curtis invariant to the original percent
# scale and makes the processing explicit.
species_ra <- sweep(species_abundance, 2, colSums(species_abundance), "/")
genus_ra <- sweep(genus_abundance, 2, colSums(genus_abundance), "/")

qc <- data.frame(
  Metric = c("Samples", "Participants", "Days", "Timepoints",
             "Species", "Genus-level groups", "Minimum sample total (%)",
             "Median sample total (%)", "Maximum sample total (%)"),
  Value = c(ncol(species_abundance), nlevels(metadata$index), nlevels(metadata$Day),
            nlevels(metadata$Time), nrow(species_ra), nrow(genus_ra),
            min(colSums(species_abundance)), median(colSums(species_abundance)),
            max(colSums(species_abundance)))
)
write_csv(qc, "metagenomic_pcoa_qc.csv")

sample_inventory <- metadata %>%
  count(index, Day, Time, name = "n_samples") %>%
  arrange(index, Day, Time)
write_csv(sample_inventory, "metagenomic_sample_inventory.csv")

# ---- PCoA helper -----------------------------------------------------------
run_pcoa <- function(abundance, level_name, file_stem) {
  bray <- vegdist(t(abundance), method = "bray")
  ord <- cmdscale(bray, k = 2, eig = TRUE, add = TRUE)
  positive_eigenvalues <- ord$eig[ord$eig > 0]
  variance <- 100 * ord$eig[1:2] / sum(positive_eigenvalues)

  coords <- data.frame(
    ID = rownames(ord$points),
    PCoA1 = ord$points[, 1],
    PCoA2 = ord$points[, 2],
    stringsAsFactors = FALSE
  ) %>%
    left_join(metadata %>%
                transmute(ID, index = as.character(index), Day = as.character(Day),
                          Time = as.character(Time), Site, Stage, Brushing),
              by = "ID") %>%
    mutate(Day = factor(Day, levels = day_levels),
           Time = factor(Time, levels = time_levels))

  axis_table <- data.frame(
    Level = level_name,
    Axis = c("PCoA1", "PCoA2"),
    Eigenvalue = ord$eig[1:2],
    Explained_variance_percent = variance
  )
  write_csv(coords, paste0(file_stem, "_coordinates.csv"))
  write_csv(axis_table, paste0(file_stem, "_axis_variance.csv"))

  legend_frame_data <- data.frame(
    PCoA1 = NA_real_, PCoA2 = NA_real_,
    Time = factor(time_levels, levels = time_levels)
  )

  p <- ggplot(coords, aes(PCoA1, PCoA2)) +
    stat_ellipse(aes(colour = Time, group = Time), level = 0.68,
                 linewidth = 1.15, alpha = 0.95, show.legend = FALSE) +
    geom_point(aes(colour = Time), size = 2.05, alpha = 0.68) +
    # Legend-only hollow squares reproduce the framed keys in the reference.
    geom_point(data = legend_frame_data,
               aes(PCoA1, PCoA2, colour = Time), inherit.aes = FALSE,
               shape = 0, size = 8.5, stroke = 1.15, show.legend = TRUE) +
    geom_hline(yintercept = 0, linewidth = 0.42, linetype = 3, colour = "grey65") +
    geom_vline(xintercept = 0, linewidth = 0.42, linetype = 3, colour = "grey65") +
    scale_colour_manual(values = colors1, drop = FALSE) +
    labs(tag = "b",
         x = sprintf("PCoA1 (%.1f%%)", variance[1]),
         y = sprintf("PCoA2 (%.1f%%)", variance[2]),
         colour = NULL) +
    coord_fixed() +
    theme_classic(base_size = 11) +
    theme(
      panel.border = element_rect(colour = "grey25", fill = NA, linewidth = 0.75),
      axis.line = element_blank(),
      axis.text = element_text(colour = "grey25", size = 9.5),
      axis.title = element_text(colour = "grey20", size = 11),
      axis.ticks = element_line(colour = "grey35", linewidth = 0.45),
      legend.position = "right",
      legend.background = element_rect(fill = "white", colour = "grey35", linewidth = 0.65),
      legend.margin = margin(7, 8, 7, 8),
      legend.key.height = grid::unit(0.65, "cm"),
      legend.key.width = grid::unit(0.48, "cm"),
      legend.text = element_text(size = 10),
      plot.tag = element_text(face = "bold", size = 20),
      plot.tag.position = c(0.015, 0.985),
      plot.margin = margin(14, 10, 8, 18)
    )
  ggsave(file.path(fig_dir, paste0(file_stem, ".png")), p,
         width = 7.2, height = 6.2, dpi = 300)
  ggsave(file.path(fig_dir, paste0(file_stem, ".pdf")), p,
         width = 7.2, height = 6.2)

  p_facet <- ggplot(coords, aes(PCoA1, PCoA2)) +
    geom_point(aes(fill = Time), shape = 21, colour = "black", stroke = 0.45,
               size = 2.9, alpha = 0.92) +
    geom_hline(yintercept = 0, linewidth = 0.30, linetype = 3, colour = "grey65") +
    geom_vline(xintercept = 0, linewidth = 0.30, linetype = 3, colour = "grey65") +
    facet_wrap(~index, nrow = 1) +
    scale_fill_manual(values = colors1, drop = FALSE) +
    labs(title = paste0("Metagenomic ", level_name, " PCoA by participant"),
         x = sprintf("PCoA1 (%.1f%%)", variance[1]),
         y = sprintf("PCoA2 (%.1f%%)", variance[2]), fill = "Time") +
    theme_classic(base_size = 11) +
    theme(strip.background = element_rect(fill = "#F4A460", colour = "#F4A460"),
          strip.text = element_text(face = "bold"), legend.position = "bottom",
          plot.title = element_text(face = "bold", hjust = 0.5))
  ggsave(file.path(fig_dir, paste0(file_stem, "_faceted_by_participant.png")),
         p_facet, width = 12.0, height = 4.8, dpi = 300)
  ggsave(file.path(fig_dir, paste0(file_stem, "_faceted_by_participant.pdf")),
         p_facet, width = 12.0, height = 4.8)

  invisible(list(coords = coords, axis = axis_table))
}

genus_result <- run_pcoa(genus_ra, "genus-level", "metagenomic_genus_bray_pcoa")
species_result <- run_pcoa(species_ra, "species-level", "metagenomic_species_bray_pcoa")

capture.output(sessionInfo(), file = file.path(out_dir, "sessionInfo.txt"))
cat("Metagenomic PCoA complete. Results written to", out_dir, "\n")
