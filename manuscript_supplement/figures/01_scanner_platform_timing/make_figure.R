#!/usr/bin/env Rscript
# Generate Supplementary Figure 1 directly from dataset.csv.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

args <- commandArgs(FALSE)
script <- sub("^--file=", "", args[grep("^--file=", args)])
here <- if (length(script)) normalizePath(dirname(script)) else normalizePath(getwd())
root <- normalizePath(file.path(here, "../../.."))

font_dir <- "/Applications/Microsoft Word.app/Contents/Resources/DFonts"
if (file.exists(file.path(font_dir, "Calibri.ttf"))) {
  systemfonts::register_font("Calibri",
    plain = file.path(font_dir, "Calibri.ttf"),
    bold = file.path(font_dir, "Calibrib.ttf")
  )
}

data <- read.csv(file.path(root, "updated_analyses/dataset.csv"), stringsAsFactors = FALSE)
data$limb_id <- paste(data$subject, data$limb, sep = "_")
data$scanner <- factor(paste("Scanner", data$mri_site), paste("Scanner", 1:4))
data$platform <- data$scanner_platform
baseline <- data %>%
  filter(time_since_baseline == 0) %>%
  transmute(limb_id, entry = timepoint)
data <- data %>% left_join(baseline, by = "limb_id")

stopifnot(
  nrow(data) == 20843,
  n_distinct(data$limb_id) == 5930,
  n_distinct(data$subject) == 3191
)

entry_levels <- c("V01", "V03", "V05", "V06")
data$entry <- factor(data$entry, entry_levels)
entry_counts <- baseline %>% count(entry, name = "limbs")

timeline <- data %>%
  group_by(entry, months = time_since_baseline, timepoint) %>%
  summarise(
    limbs = n_distinct(limb_id),
    post_pct = 100 * mean(platform == "TrioTim"),
    .groups = "drop"
  )

labels <- setNames(
  sprintf(
    "Study baseline: %s\n(n = %s limbs)",
    entry_levels,
    format(
      entry_counts$limbs[match(entry_levels, entry_counts$entry)],
      big.mark = ",",
      trim = TRUE
    )
  ),
  entry_levels
)
timeline$entry_label <- factor(
  unname(labels[as.character(timeline$entry)]),
  levels = unname(labels[rev(entry_levels)])
)

transitions <- data.frame(
  entry_label = factor(unname(labels[entry_levels]), levels = levels(timeline$entry_label)),
  months = c(48, 36, 24, 12)
)

theme_publication <- theme_minimal(base_size = 18, base_family = "Calibri") +
  theme(
    text = element_text(color = "black"),
    plot.title = element_text(face = "bold", size = 21, margin = margin(b = 14)),
    plot.subtitle = element_text(size = 15, margin = margin(b = 12)),
    axis.text = element_text(color = "black", size = 16),
    axis.title.x = element_text(margin = margin(t = 10)),
    panel.grid.major.x = element_line(color = "grey92", linewidth = 0.4),
    panel.grid.minor = element_blank(),
    plot.margin = margin(10, 14, 14, 10),
    legend.position = "none"
  )

panel_a <- ggplot(timeline, aes(months, entry_label)) +
  geom_line(aes(group = entry_label), color = "grey75", linewidth = 0.8) +
  geom_segment(
    data = transitions,
    aes(
      x = months, xend = months,
      y = as.numeric(entry_label) - 0.34,
      yend = as.numeric(entry_label) + 0.34
    ),
    inherit.aes = FALSE,
    color = "grey40", linetype = "dashed",
    linewidth = 1.2
  ) +
  geom_point(shape = 21, size = 18, stroke = 1.0, fill = "white", color = "#343e48") +
  geom_text(aes(label = timepoint), family = "Calibri", fontface = "bold", size = 6.0) +
  geom_text(
    aes(
      label = sprintf("%.0f%% pre", 100 - post_pct),
      color = "Pre-upgrade (Trio)"
    ),
    nudge_y = -0.36, vjust = 0.5, family = "Calibri",
    fontface = "bold", size = 5.0, key_glyph = "point"
  ) +
  geom_text(
    aes(
      label = sprintf("%.0f%% post", post_pct),
      color = "Post-upgrade (TrioTim)"
    ),
    nudge_y = -0.51, vjust = 0.5, family = "Calibri",
    fontface = "bold", size = 5.0, key_glyph = "point"
  ) +
  scale_color_manual(
    name = NULL,
    values = c("Pre-upgrade (Trio)" = "#1a55a3", "Post-upgrade (TrioTim)" = "#b53a2b"),
    breaks = c("Pre-upgrade (Trio)", "Post-upgrade (TrioTim)")
  ) +
  guides(color = guide_legend(override.aes = list(shape = 16, size = 5))) +
  scale_x_continuous(
    breaks = sort(unique(data$time_since_baseline)),
    limits = c(-5, 65)
  ) +
  labs(
    title = "A. Platform upgrade by entry cohort",
    subtitle = paste("Study baseline: first eligible visit with Hip–Knee–Ankle angle measurement, covariates and MRI available.",
      "Percentages include all four scanners; dashed markers show the V06–V08 interval for Scanners 1, 3 and 4.",
      sep = "\n"
    ),
    x = "Months since study baseline",
    y = NULL
  ) +
  theme_publication +
  theme(axis.text.y = element_text(face = "bold"), panel.grid.major.y = element_blank())

scanner_grid <- data %>%
  group_by(scanner, timepoint) %>%
  summarise(examinations = n(), post_pct = 100 * mean(platform == "TrioTim"), .groups = "drop")

panel_b <- ggplot(scanner_grid, aes(timepoint, scanner)) +
  scale_y_discrete(limits = rev(paste("Scanner", 1:4))) +
  geom_tile(fill = "white", color = "grey55", linewidth = 0.5) +
  geom_text(
    aes(label = sprintf("%.0f%% pre", 100 - post_pct)),
    vjust = -1.05, family = "Calibri", fontface = "bold",
    size = 5.2, color = "#1a55a3"
  ) +
  geom_text(
    aes(label = sprintf("%.0f%% post", post_pct)),
    vjust = 0.20, family = "Calibri", fontface = "bold",
    size = 5.2, color = "#b53a2b"
  ) +
  geom_text(
    aes(label = paste0(
      "n = ", format(examinations, big.mark = ",", trim = TRUE)
    )),
    vjust = 1.60, family = "Calibri", size = 4.7, color = "grey25"
  ) +
  labs(
    title = "B. Platform exposure by scanner and OAI visit",
    x = "OAI visit",
    y = NULL
  ) +
  theme_publication +
  theme(panel.grid = element_blank())

figure <- (panel_a / panel_b + plot_layout(heights = c(1.35, 1), guides = "collect")) &
  theme(
    legend.position = "top", legend.text = element_text(size = 17),
    legend.margin = margin(2, 0, 5, 0)
  )

ggsave(
  file.path(here, "supplementary_figure_1_scanner_platform_timing.png"),
  figure,
  width = 14,
  height = 12,
  dpi = 600,
  device = ragg::agg_png,
  bg = "white"
)
