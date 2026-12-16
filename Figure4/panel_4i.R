# Panel 4i: SPR binding analysis
# Run from the package root: python3 run_panel.py --run 4i
# Source provenance and input mappings: manifest.json.

# =========================
# SPR plotting code
# =========================

library(tidyverse)
# The runner sets the staged SPR/LZL working directory.
# Input exports are staged alongside this script.
file_sensor <- "0625.txt"
file_dose   <- "0625 NIHE.txt"

# -------------------------
# 1. Sensorgram: TIME vs RU
# -------------------------

raw_ru <- readr::read_tsv(
  file_sensor,
  show_col_types = FALSE,
  trim_ws = TRUE
) %>%
  # Remove trailing empty columns.
  select(where(~ !all(is.na(.x))))

sensor_df <- raw_ru %>%
  mutate(row_id = row_number()) %>%
  pivot_longer(
    cols = -row_id,
    names_to = "name",
    values_to = "value"
  ) %>%
  mutate(
    name = str_squish(name),
    type = str_extract(name, "[XY]$"),
    curve = str_remove(name, "_[XY]$"),
    conc_nM = as.numeric(str_match(curve, "Conc\\s+([0-9.]+)\\s*nM")[, 2])
  ) %>%
  filter(!is.na(type), !is.na(conc_nM)) %>%
  select(row_id, curve, conc_nM, type, value) %>%
  pivot_wider(
    names_from = type,
    values_from = value
  ) %>%
  rename(
    TIME = X,
    RU = Y
  ) %>%
  filter(!is.na(TIME), !is.na(RU)) %>%
  mutate(
    conc_label = factor(
      paste0(conc_nM, " nM"),
      levels = paste0(c(5000, 2500, 1250, 625, 312.5), " nM")
    )
  )

# Use the same concentration order and colors as the sensorgram.
spr_levels <- c("5000 nM", "2500 nM", "1250 nM", "625 nM", "312.5 nM")
spr_colors <- scales::hue_pal()(length(spr_levels))
names(spr_colors) <- spr_levels

# Optional baseline correction:
# FALSE: plot raw RU. TRUE: subtract each trace mean from -5 to 0 seconds.
baseline_correct <- FALSE

if (baseline_correct) {
  sensor_df <- sensor_df %>%
    group_by(conc_label) %>%
    mutate(
      baseline = mean(RU[TIME >= -5 & TIME <= 0], na.rm = TRUE),
      RU_plot = RU - baseline
    ) %>%
    ungroup()
} else {
  sensor_df <- sensor_df %>%
    mutate(RU_plot = RU)
}
p_sensor <- ggplot(sensor_df, aes(x = TIME, y = RU_plot, color = conc_label)) +
  geom_line(linewidth = 0.65) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.35) +
  labs(
    x = "Time (s)",
    y = "Response (RU)",
    color = "Histatin5",
    title = "Histatin5 interacted with rPorU"
  ) +
  coord_cartesian(xlim = c(-30, 310)) +
  scale_color_manual(values = spr_colors) +
  guides(
    color = guide_legend(
      title.hjust = 0.5,
      override.aes = list(linewidth = 1.2)
    )
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(face = "bold"),

    legend.position = c(0.98, 0.98),
    legend.justification = c(1, 1),

    legend.title = element_text(face = "bold", size = 11),
    legend.text = element_text(size = 10),

    legend.background = element_rect(
      fill = "white",
      color = "black",
      linewidth = 0.5
    ),

    legend.key = element_rect(fill = "white", color = NA)
  )

p_sensor

ggsave("SPR_sensorgram_TIME_RU.pdf", p_sensor, width = 6.5, height = 4.5)
ggsave("SPR_sensorgram_TIME_RU.tiff", p_sensor, width = 6.5, height = 4.5, dpi = 600)


# ----------------------------------------
# 2. Dose response: Req vs concentration
# ----------------------------------------

dose_lines <- readr::read_lines(file_dose)
dose_lines <- stringr::str_replace_all(dose_lines, "^\ufeff", "")

# Locate the measured-point section beginning with Curve X Y.
curve_line <- which(str_detect(dose_lines, "^\\s*Curve\\s*\\t"))[1]

# First section: Biacore-exported fitted Req-versus-concentration curve.
fit_text <- paste(dose_lines[1:(curve_line - 2)], collapse = "\n")

fit_df <- readr::read_tsv(
  I(fit_text),
  show_col_types = FALSE,
  trim_ws = TRUE
) %>%
  select(1:2)

names(fit_df) <- c("Conc_M", "RU")

fit_df <- fit_df %>%
  filter(!is.na(Conc_M), !is.na(RU)) %>%
  mutate(
    Conc_nM = Conc_M * 1e9,
    Conc_uM = Conc_M * 1e6
  )

# Second section: five measured points.
point_text <- paste(dose_lines[curve_line:length(dose_lines)], collapse = "\n")

point_df <- readr::read_tsv(
  I(point_text),
  show_col_types = FALSE,
  trim_ws = TRUE
) %>%
  select(1:3)

names(point_df) <- c("Curve", "Conc_M", "RU")

point_df <- point_df %>%
  filter(!is.na(Conc_M), !is.na(RU)) %>%
  mutate(
    Conc_nM = Conc_M * 1e9,
    Conc_uM = Conc_M * 1e6,
    conc_label = factor(
      paste0(Conc_nM, " nM"),
      levels = spr_levels
    )
  )

# Set KD from the fitted experiment; use NA to omit the annotation.
KD_M <- 6.6e-5

# Format the KD value for display.
# KD annotation text.
KD_label <- "Steady-state fit\nKD = 6.61e-5 (M)"

# Place the KD annotation in the upper-left plot area.
x_pos <- min(fit_df$Conc_nM) + 0.03 * diff(range(fit_df$Conc_nM))
y_pos <- max(fit_df$RU) - 0.03 * diff(range(fit_df$RU))

p_dose <- ggplot() +
  geom_line(
    data = fit_df,
    aes(x = Conc_nM, y = RU),
    linewidth = 0.8,
    color = "black"
  ) +
  geom_point(
    data = point_df,
    aes(x = Conc_nM, y = RU, color = conc_label),
    size = 3.2
  ) +
  scale_color_manual(values = spr_colors) +
  annotate(
    "label",
    x = x_pos,
    y = y_pos,
    label = KD_label,
    hjust = 0,
    vjust = 1,
    fontface = "bold",
    size = 4,
    fill = "white",
    color = "black",
    label.size = 0.7
  ) +
  labs(
    x = "Histatin5 concentration (nM)",
    y = "Equilibrium response (RU)",
    title = "Histatin5 interacted with rPorU"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(face = "bold"),
    legend.position = "none"
  )

p_dose

ggsave("SPR_dose_response.pdf", p_dose, width = 5.5, height = 4.5)
ggsave("SPR_dose_response.tiff", p_dose, width = 5.5, height = 4.5, dpi = 600)


# ----------------------------------------
# 3. Optional dose-response plot with a log10 concentration axis.
# This alternative displays dose-response points on a log concentration scale.
# ----------------------------------------

p_dose_log <- ggplot() +
  geom_line(
    data = fit_df %>% filter(Conc_nM > 0),
    aes(x = Conc_nM, y = RU),
    linewidth = 0.8
  ) +
  geom_point(
    data = point_df,
    aes(x = Conc_nM, y = RU),
    size = 3
  ) +
  scale_x_log10(
    breaks = c(312.5, 625, 1250, 2500, 5000),
    labels = c("312.5", "625", "1250", "2500", "5000")
  ) +
  labs(
    x = "Histatin 5 concentration (nM, log10 scale)",
    y = expression(R[eq]~"(RU)"),
    title = "Dose response plot"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(face = "bold")
  )

p_dose_log

ggsave("SPR_dose_response_logX.pdf", p_dose_log, width = 5.5, height = 4.5)
ggsave("SPR_dose_response_logX.tiff", p_dose_log, width = 5.5, height = 4.5, dpi = 600)

ggsave("SPR_dose_response.jpg", p_dose, width = 5.5, height = 4.5, dpi = 600)
ggsave("SPR_sensorgram_TIME_RU.jpg", p_sensor, width = 6.5, height = 4.5, dpi = 600)