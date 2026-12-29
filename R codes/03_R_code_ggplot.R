# Run setup once, then run each section with its matching files.
# Different panels use different files named data.csv.
library(tidyverse)
library(readxl)
library(scales)
library(ggrepel)
library(pROC)

font_family <- if (nzchar(suppressWarnings(systemfonts::match_font("Arial"))$path)) {
  "Arial"
} else {
  "sans"
}

# Flow cytometry ----
bal_data <- read_excel(
  "bal.xlsx",
  sheet = 2
)

fecal_data <- read_excel(
  "fecal.xlsx",
  sheet = 2
)

sal_data <- read_excel(
  "sal.xlsx",
  sheet = 2
)

plot_cells <- function(data, site, legend = "none") {
  data <- data %>% select(1, 5, 6) %>% arrange(`dead cell %`)
  data$sample <- factor(data$sample, levels = data$sample)
  data %>%
    pivot_longer(2:3, names_to = "type", values_to = "value") %>%
  ggplot(aes(x = sample, y = value,fill = type)) +
  geom_col(position = "fill",width = 0.9)+
  scale_fill_manual(
    values = c(
      "dead cell %" = "#75abd7",
      "live cell %" = "#f5a1a4"),
    labels = c(
      "dead cell %" = "Dead cells",
      "live cell %" = "Live cells")) +
  labs(x = NULL,y = paste(site, "Viable /dead cell fraction (%)"),fill = NULL)+
  scale_y_continuous(
    labels = scales::label_percent(),
    breaks = seq(0, 1, 0.25)
  )+theme_bw(base_size = 8,base_family = "Arial")+
theme(axis.text.x  = element_blank(),
      axis.text.y = element_text(size = 6,colour = "black"),
      axis.title = element_text(size = 7,colour = "black"),
      axis.ticks = element_blank(),
      legend.position  = legend,
      panel.grid = element_blank(),
      panel.border = element_blank(),
      axis.line.x.bottom = element_line(colour = "black", linewidth = 0.3),
      axis.line.y.left = element_line(colour = "black", linewidth = 0.3))
}

bal <- plot_cells(bal_data, "BAL", "right")
fecal <- plot_cells(fecal_data, "Fecal")
saliva <- plot_cells(sal_data, "Saliva")
print(bal)
print(fecal)
print(saliva)

# Sequencing versus qPCR ----
seq_qpcr <- read.csv("data.csv", check.names = FALSE)
seq_qpcr$Pair <- factor(seq_qpcr$Pair, levels = seq_qpcr$Pair)
seq_qpcr$Significant <- factor(
  seq_qpcr$Significant,
  levels = c("Holm-adjusted P < 0.05", "Holm-adjusted P \u2265 0.05")
)

p_seq <- ggplot(seq_qpcr, aes(x = Seq_log2_mean, y = qPCR_log2_mean, fill = Significant)) +
  geom_abline(
    intercept = 0, slope = 1, linetype = "dashed",
    colour = "#7A7A7A", linewidth = 0.40
  ) +
  geom_point(shape = 21, size = 2.2, colour = "black", stroke = 0.40) +
  geom_text_repel(
    aes(label = Pair),
    size = 2.8, family = font_family, colour = "black",
    seed = 2026, min.segment.length = 0,
    box.padding = 0.35, point.padding = 0.22,
    segment.size = 0.28, segment.colour = "#7A7A7A",
    bg.color = "white", bg.r = 0.12,
    max.overlaps = Inf
  ) +
  scale_fill_manual(
    values = c(
      "Holm-adjusted P < 0.05" = "#f5a1a4",
      "Holm-adjusted P ≥ 0.05" = "white"
    ),
    breaks = c("Holm-adjusted P < 0.05", "Holm-adjusted P ≥ 0.05"),
    name = NULL,
    guide = guide_legend(ncol = 1)
  ) +
  scale_x_continuous(
    limits = c(0, 6.2),
    breaks = 0:6,
    labels = function(x) 2^x,
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  scale_y_continuous(
    limits = c(0, 6.2),
    breaks = 0:6,
    labels = function(x) 2^x,
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  coord_fixed(ratio = 1) +
  labs(
    x = "Sequencing abundance ratio (fold)",
    y = "qPCR copy-number ratio (fold)"
  ) +
  theme_classic(base_family = font_family, base_size = 8) +
  theme(
    plot.background = element_rect(fill = "white", colour = NA),
    panel.background = element_rect(fill = "white", colour = NA),
    panel.grid = element_blank(),
    axis.line = element_line(colour = "black", linewidth = 0.35),
    axis.ticks = element_line(colour = "black", linewidth = 0.35),
    axis.ticks.length = unit(1.6, "pt"),
    axis.text = element_text(size = 7, colour = "black"),
    axis.title.x = element_text(size = 7, colour = "black", margin = margin(t = 4)),
    axis.title.y = element_text(size = 7, colour = "black", margin = margin(r = 4)),
    legend.position = "top",
    legend.direction = "vertical",
    legend.justification = "left",
    legend.key.size = unit(8, "pt"),
    legend.key.width = unit(8, "pt"),
    legend.text = element_text(size = 5, colour = "black"),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.spacing = unit(2, "pt"),
    plot.margin = margin(4, 4, 4, 4, unit = "pt")
  )

print(p_seq)

# PMA differences ----
pma_differences <- read.csv("data.csv", check.names = FALSE)
pma_differences$Load <- factor(pma_differences$Load, levels = c("10^6", "10^7", "10^8", "10^9"))
pma_differences$PMA <- factor(pma_differences$PMA, levels = c("1", "5", "10", "25", "50"))
pma_differences$sig <- factor(
  ifelse(pma_differences$p_BH < 0.05, "BH-adjusted P < 0.05", "BH-adjusted P \u2265 0.05"),
  levels = c("BH-adjusted P < 0.05", "BH-adjusted P \u2265 0.05")
)

p_diff <- ggplot(pma_differences, aes(x = diff_pp, y = PMA, fill = sig)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey45", linewidth = 0.45) +
  geom_errorbar(
    aes(xmin = diff_CI_low, xmax = diff_CI_high),
    orientation = "y", width = 0.16, linewidth = 0.45, colour = "#333333"
  ) +
  geom_point(shape = 21, size = 2.0, colour = "#222222", stroke = 0.35) +
  geom_blank(aes(x = 0)) +
  facet_wrap(
    ~ Load,
    nrow = 1,
    scales = "free_x",
    strip.position = "top",
    labeller = label_parsed
  ) +
  scale_y_discrete(limits = rev(c("1", "5", "10", "25", "50"))) +
  scale_x_continuous(
    breaks = scales::breaks_extended(n = 4),
    expand = expansion(mult = 0.05)
  ) +
  scale_fill_manual(
    values = c("BH-adjusted P < 0.05" = "#B2182B", "BH-adjusted P \u2265 0.05" = "white"),
    name = NULL
  ) +
  labs(x = "Difference vs 100 \u00b5M (percentage points)",
       y = "PMA concentration (\u00b5M)") +
  theme_classic(base_family = font_family, base_size = 8) +
  theme(
    axis.text = element_text(size = 7.4, colour = "black"),
    axis.title = element_text(size = 8.2, colour = "black"),
    axis.line = element_line(linewidth = 0.45),
    axis.ticks = element_line(linewidth = 0.45),
    strip.background = element_blank(),
    strip.text = element_text(size = 8, face = "bold"),
    panel.spacing.x = grid::unit(3, "mm"),
    legend.position = "top",
    legend.justification = "left",
    legend.key.size = unit(4, "mm"),
    legend.text = element_text(size = 7.4),
    plot.margin = margin(4, 4, 4, 4, unit = "pt")
  )

print(p_diff)

# PMA status ----
pma_status <- read.csv("data.csv", check.names = FALSE)
pma_status$Load <- factor(pma_status$Load, levels = c("10^6", "10^7", "10^8", "10^9"))
pma_status$PMA <- factor(pma_status$PMA, levels = c("1", "5", "10", "25", "50", "100"))
pma_status$status <- factor(
  ifelse(pma_status$mean_pct >= 99, "\u226599%", "<99%"),
  levels = c("\u226599%", "<99%")
)

pma_status$txtcol <- ifelse(pma_status$status == "\u226599%", "white", "grey15")

p_status <- ggplot(pma_status, aes(x = PMA, y = Load, fill = status)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.1f", mean_pct), colour = txtcol),
            size = 2.55, family = font_family) +
  scale_colour_identity() +
  scale_fill_manual(
    values = c(
      "\u226599%" = "#7F0000",
      "<99%"     = "#FC8F5B"
    ),
    drop = FALSE,
    name = NULL
  ) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0), limits = rev(c("10^6", "10^7", "10^8", "10^9")),
                   labels = label_parse()) +
  labs(x = expression(PMA~(mu*M)), y = "Bacterial load (CFU)") +
  theme_classic(base_family = font_family, base_size = 8) +
  theme(
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.4),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_text(size = 7.2, colour = "black"),
    axis.title = element_text(size = 8.2, colour = "black"),
    legend.position = "top",
    legend.direction = "horizontal",
    legend.key.size = unit(3.2, "mm"),
    legend.text = element_text(size = 7),
    legend.margin = margin(0, 0, 2, 0),
    plot.margin = margin(4, 4, 4, 4, unit = "pt")
  )

print(p_status)

# Adjusted P values ----
pma_adjusted_p <- read.csv("data.csv", check.names = FALSE)
pma_adjusted_p$Load <- factor(pma_adjusted_p$Load, levels = c("10^6", "10^7", "10^8", "10^9"))
pma_adjusted_p$PMA <- factor(pma_adjusted_p$PMA, levels = c("1", "5", "10", "25", "50"))
pma_adjusted_p$neglog_BH <- pmin(pma_adjusted_p$neglog_BH, 5)
pma_adjusted_p$stars <- as.character(pma_adjusted_p$stars)

p_bh <- ggplot(pma_adjusted_p, aes(x = PMA, y = Load, fill = neglog_BH)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(
    aes(label = stars, colour = ifelse(stars == "ns", "grey25", "white")),
    size = 3.0, family = font_family
  ) +
  scale_colour_identity() +
  scale_fill_gradientn(
    colours = c("#F7F7F7", "#FDD49E", "#FC8D59", "#D7301F", "#7F0000"),
    limits = c(0, 5), oob = squish,
    name = expression(-log[10](BH~P)),
    guide = guide_colorbar(
      barheight = unit(15, "mm"),
      barwidth = unit(2.2, "mm"),
      ticks.linewidth = 0.35,
      frame.colour = NA
    ))+
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0), limits = rev(c("10^6", "10^7", "10^8", "10^9")),
                   labels = label_parse()) +
  labs(x = expression(PMA~(mu*M)), y = "Bacterial load (CFU)") +
  theme_classic(base_family = font_family, base_size = 8) +
  theme(
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.4),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_text(size = 7.2, colour = "black"),
    axis.title = element_text(size = 8.2, colour = "black"),
    legend.position = "right",
    legend.title = element_text(size = 6.8),
    legend.text = element_text(size = 6.4),
    plot.margin = margin(4, 4, 4, 4, unit = "pt")
  )

print(p_bh)

# Spike-in dose response ----
spike_dose <- read.csv("data.csv", check.names = FALSE)
spike_dose$background <- factor(spike_dose$background, levels = c(1e6, 1e8),
                       labels = c("10^6", "10^8"))
spike_dose$log10_input <- log10(spike_dose$input)
spike_dose$log10_seq <- ifelse(spike_dose$sequencing > 0, log10(spike_dose$sequencing), NA_real_)
fit_data <- spike_dose[!is.na(spike_dose$log10_seq), ]

fit_line <- function(bg, lo, hi, segment) {
  z <- fit_data[fit_data$background == bg & fit_data$input >= lo & fit_data$input <= hi, ]
  m <- lm(log10_seq ~ log10_input, data = z)
  x <- seq(log10(lo), log10(hi), length.out = 60)
  data.frame(
    background = bg, segment = segment, x = x,
    y = predict(m, newdata = data.frame(input = 10^x, log10_input = x))
  )
}

lines <- rbind(
  fit_line("10^6", 100, 10000, "Linear"),
  fit_line("10^6", 10000, 100000, "Saturation"),
  fit_line("10^8", 1000, 100000, "Linear")
)

cols <- c("10^6" = "#4E79A7", "10^8" = "#D97757")

p_dose <- ggplot() +
  geom_vline(
    xintercept = 4, linetype = "dotted",
    colour = "grey65", linewidth = 0.4
  ) +
  geom_line(
    data = lines,
    aes(
      x = x, y = y,
      colour = background,
      linetype = segment,
      group = interaction(background, segment)
    ),
    linewidth = 0.7,
    show.legend = FALSE
  ) +
  geom_point(
    data = fit_data,
    aes(x = log10_input, y = log10_seq, colour = background),
    position = position_jitter(width = 0.03, height = 0, seed = 4),
    size = 1.6, alpha = 0.85
  ) +
  annotate(
    "text", x = 2, y = -4.1, label = "ND",
    colour = "#D97757", size = 2.4, hjust = 0.2
  ) +
  scale_linetype_manual(
    values = c(Linear = "solid", Saturation = "dashed")
  ) +
  scale_colour_manual(values = cols, name = NULL) +
  scale_x_continuous(
    breaks = 2:5,
    labels = scales::label_math(10^.x)
  ) +
  scale_y_continuous(
    breaks = -4:2,
    labels = scales::label_math(10^.x)
  ) +
  coord_cartesian(
    xlim = c(1.75, 5.10),
    ylim = c(-4.35, 2.15),
    expand = FALSE
  ) +
  labs(
    x = "Spike-in input (copies)",
    y = "Spike-in sequencing reads (%)"
  ) +
  theme_classic(base_family = "Arial", base_size = 8) +
  theme(
    axis.text = element_text(size = 6, colour = "black"),
    axis.title = element_text(size = 6, colour = "black"),
    axis.line = element_line(linewidth = 0.45),
    axis.ticks = element_line(linewidth = 0.45),
    legend.position = "inside",
    legend.position.inside = c(0.97, 0.03),
    legend.justification.inside = c(1, 0),
    legend.direction = "vertical",
    legend.key.size = grid::unit(4, "mm"),
    legend.text = element_text(size = 6),
    plot.margin = margin(4, 4, 4, 4, unit = "pt")
  )
print(p_dose)

# Species composition ----
species_composition <- read.csv("composition.csv", check.names = FALSE, stringsAsFactors = FALSE)

species_levels <- c(
  "Prevotella melaninogenica",
  "Klebsiella pneumoniae",
  "Staphylococcus aureus",
  "Porphyromonas gingivalis"
)

species_composition$Species <- factor(species_composition$Species, levels = species_levels)
species_composition$Group <- factor(species_composition$Group, levels = c("Raw", "Spike-added"))
species_composition$Pair_label <- factor(species_composition$Pair_label, levels = paste("Pair", 1:5))
species_composition$Pair_strip <- factor(
  paste0(species_composition$Pair_label),
  levels = paste0("Pair ", 1:5)
)

species_cols <- c(
  `Prevotella melaninogenica` = "#4DBBD5",
  `Klebsiella pneumoniae` = "#3C5488",
  `Staphylococcus aureus` = "#00A087",
  `Porphyromonas gingivalis` = "#E64B35"
)
species_levels <- species_composition %>%
  group_by(Species) %>%
  summarise(mean_abundance = mean(Abundance), .groups = "drop") %>%
  arrange(desc(mean_abundance)) %>%
  pull(Species)

species_composition$Species <- factor(species_composition$Species, levels = species_levels)

p_comp <- ggplot(species_composition, aes(x = Group, y = Abundance, fill = Species)) +
  geom_col(
    width = 0.78,
    colour = NA,
    linewidth = 0.28,
    position = position_stack(reverse = TRUE)
  ) +
  facet_wrap(~ Pair_strip, nrow = 1, strip.position = "bottom") +
  scale_y_continuous(
    limits = c(0, 1.001),
    expand = c(0, 0),
    labels = percent_format(accuracy = 1),
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  ) +
  scale_x_discrete(labels = c("Raw", "Spike")) +
  scale_fill_manual(values = species_cols) +
  labs(
    x = NULL,
    y = "Relative abundance",
    fill =  NULL) +
  theme_classic(base_family = "Arial", base_size = 8) +
  theme(
    axis.line = element_line(linewidth = 0.4, colour = "black"),
    axis.ticks = element_line(linewidth = 0.4, colour = "black"),
    axis.ticks.length = unit(1.6, "pt"),
    axis.text.x = element_text(size = 5, colour = "black"),
    axis.text.y = element_text(size = 6, colour = "black"),
    axis.title.y = element_text(size = 8, colour = "black"),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 6,
                              lineheight = 0.9),
    panel.spacing.x = unit(0.4, "lines"),
    legend.position = "none",
    legend.key.width = grid::unit(2, "mm"),
    legend.key.height = grid::unit(2, "mm"),
    legend.text = element_text(size = 4, face = "italic"),
    legend.box.spacing = grid::unit(1, "mm")
  ) +
  guides(fill = guide_legend(order = 1, nrow = 2,ncol = 2,byrow = TRUE))
print(p_comp)

# Raw versus spike-added ----
spike_pairs <- read.csv("points.csv", check.names = FALSE, stringsAsFactors = FALSE)
spike_pair_stats <- read.csv("stats.csv", check.names = FALSE, stringsAsFactors = FALSE)

get_stat <- function(k) spike_pair_stats$value[spike_pair_stats$metric == k][1]
pearson_r <- get_stat("pearson_r")
mean_bc   <- get_stat("mean_bc")
upper_bc  <- get_stat("bc_upper_95")

species_levels <- c(
  "Prevotella melaninogenica",
  "Klebsiella pneumoniae",
  "Staphylococcus aureus",
  "Porphyromonas gingivalis"
)

spike_pairs$Species <- factor(spike_pairs$Species, levels = species_levels)
spike_pairs$Pair_label <- factor(spike_pairs$Pair_label, levels = paste("Pair", 1:5))

species_cols <- c(
  `Prevotella melaninogenica` = "#4DBBD5",
  `Klebsiella pneumoniae` = "#3C5488",
  `Staphylococcus aureus` = "#00A087",
  `Porphyromonas gingivalis` = "#E64B35"
)

ann <- sprintf(
  "Pearson r = %.3f\nMean Bray–Curtis = %.3f\n95%% upper BC = %.3f",
  pearson_r, mean_bc, upper_bc
)

p_pairs <- ggplot(spike_pairs, aes(x = Raw, y = Spike)) +
  geom_abline(intercept = 0, slope = 1,
              linetype = "dashed", colour = "grey50", linewidth = 0.45) +
  geom_point(
    aes(fill = Species, shape = Pair_label),
    size = 1.5, colour = "grey20", stroke = 0.35
  ) +
  annotate(
    "text", x = 0.0055, y = 0.78, label = ann,
    hjust = 0, vjust = 1, size = 1.6, lineheight = 0.95, colour = "black"
  ) +
  scale_x_log10(
    limits = c(0.005, 1),
    breaks = c(0.01, 0.1, 1),
    labels = c("0.01", "0.1", "1")
  ) +
  scale_y_log10(
    limits = c(0.005, 1),
    breaks = c(0.01, 0.1, 1),
    labels = c("0.01", "0.1", "1")
  ) +
  scale_fill_manual(values = species_cols) +
  scale_shape_manual(values = c(21, 22, 24, 23, 25)) +
  labs(
    x = "Relative abundance(RAW)",
    y = "Relative abundance(Spikein)",
    fill = "Species",
    shape = "Pair"
  ) +
  theme_bw(base_family = "Arial", base_size = 8) +
  theme(
    panel.grid = element_blank(),
    axis.ticks = element_line(colour = "black", linewidth = 0.35),
    axis.text = element_text(size = 6, colour = "black"),
    axis.title = element_text(size = 6, colour = "black"),
    legend.position = "inside",
    legend.position.inside = c(0.98, 0.02),
    legend.justification.inside = c(1, 0),
    legend.title = element_text(size = 4),
    legend.text = element_text(size = 4),
    legend.key.size = grid::unit(1.8, "mm"),
    legend.box.spacing = grid::unit(1, "mm")
  ) +guides(
    fill = guide_legend(
      position = "top",
      title = NULL,
      nrow = 2,
      ncol = 2,
      byrow = TRUE,
      override.aes = list(shape = 22, size = 2, colour = NA, stroke = 0),
      theme = theme(
        legend.text = element_text(size = 3.6, face = "italic"),
        legend.key.size = grid::unit(2, "mm"),
        legend.key.spacing.x = grid::unit(2, "mm"),
        legend.key.spacing.y = grid::unit(0, "mm")
      )
    ),
    shape = guide_legend(
      position = "inside",
      override.aes = list(size = 1.6, stroke = 0.25)
    )
  )
print(p_pairs)

# Spike-in recovery ----
spike_recovery <- read.csv("data.csv", check.names = FALSE)
matrix_levels <- c("Mix", "BAL", "Fecal")
expected_levels <- c("1", "5", "10", "20")

spike_recovery <- spike_recovery %>%
  mutate(
    Matrix = factor(Matrix, levels = matrix_levels),
    Expected = factor(Expected, levels = expected_levels),
    sig = ifelse(significant_BH, "BH-adjusted P < 0.05", "BH-adjusted P \u2265 0.05"),
    sig = factor(sig, levels = c("BH-adjusted P < 0.05", "BH-adjusted P \u2265 0.05"))
  )

colors <- c("Mix" = "#4E79A7", "BAL" = "#3B9A9A", "Fecal" = "#D97757")

p_recovery <- ggplot(spike_recovery, aes(x = mean_log2, y = Expected)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey45", linewidth = 0.45) +
  geom_errorbar(
    aes(xmin = CI_low_log2, xmax = CI_high_log2),
    orientation = "y", width = 0.13, linewidth = 0.5, colour = "#333333"
  ) +
  geom_point(
    aes(colour = Matrix, shape = sig),
    size = 2.8, stroke = 0.5
  ) +
  facet_wrap(
    ~ Matrix,
    nrow = 1,
    scales = "free_x",
    strip.position = "top"
  ) +
  scale_y_discrete(
    limits = c("20", "10", "5", "1"),
    labels = c("20%", "10%", "5%", "1%")
  ) +
  scale_shape_manual(
    values = c(
      "BH-adjusted P < 0.05" = 16,
      "BH-adjusted P \u2265 0.05" = 1
    ),
    labels = function(x) sub("^BH-adjusted ", "", x),
    name = NULL
  ) +
  scale_colour_manual(values = colors, name = NULL) +
  scale_x_continuous(
    limits = function(x) range(c(x, 0)),
    breaks = scales::breaks_extended(n = 4),
    expand = expansion(mult = 0.05)
  ) +
  labs(
    x = expression(log[2]("observed / expected")),
    y = "Expected spike-in"
  ) +
  theme_classic(base_family = "Arial", base_size = 8) +
  theme(
    axis.text = element_text(size = 6, colour = "black"),
    axis.title = element_text(size = 6, colour = "black"),
    axis.line = element_line(linewidth = 0.45),
    axis.ticks = element_line(linewidth = 0.45),
    strip.background = element_blank(),
    strip.text = element_text(size = 6, face = "bold"),
    panel.spacing.y = unit(3, "mm"),
    legend.position = "right",
    legend.direction = "vertical",
    legend.box = "vertical",
    legend.justification = "left",
    legend.key.size = unit(1.6, "mm"),
    legend.text = element_text(size = 4.6),
    legend.margin = margin(0, 0, 0, 0),
    plot.margin = margin(4, 4, 4, 4, unit = "pt")
  )

print(p_recovery)

# Community composition ----
community_composition <- read.csv("data.csv")
method_order <- c("qPCR","PMA+SPIKE", "SPIKE", "PMA", "RAW")
taxon_order <- c("PG", "SA", "KP", "PM")

community_composition$Method <- factor(trimws(community_composition$Method), levels = method_order)
community_composition$Taxon  <- factor(trimws(community_composition$Taxon), levels = taxon_order)

p_composition <- ggplot(community_composition, aes(x = Method, y = mean_prop * 100, fill = Taxon)) +
  geom_col(width = 0.72, colour = "white", linewidth = 0.3) +
  scale_fill_manual(
    values = c(
      SA = "#e15759",
      KP = "#4e9fd1",
      PM = "#2e8b8b",
      PG = "#2b3a67"
    ),
    name = NULL
  ) +
  scale_x_discrete(
    labels = c(
      "PMA+SPIKE" = "PMA+SPIKE",
      "SPIKE"     = "SPIKE",
      "PMA"       = "PMA",
      "RAW"       = "RAW",
      "qPCR"      = "qPCR"
    )
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Relative abundance (%)") +
  theme_classic(base_size = 8,base_family = "Arial") +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1),
    legend.position = "top",
    legend.key.size = grid::unit(2.4, "mm")
  )
print(p_composition)

# Quantitative agreement ----
agreement_data <- read.csv("data.csv")
agreement_metrics <- read.csv("metrics.csv")
ord <- c("PMA+SPIKE", "SPIKE", "PMA", "RAW")
agreement_data$Method <- factor(agreement_data$Method, levels = ord)
agreement_summary <- agreement_data %>% group_by(Method) %>%
  summarise(R2 = cor(log10(qPCR), log10(calibrated))^2, .groups = "drop") %>%
  left_join(agreement_metrics %>% select(Method, BC, RMSE), by = "Method") %>%
  mutate(txt = sprintf("R² = %.3f\nBC = %.3f", R2, BC),
         Method = factor(Method, levels = ord))
lab <- agreement_summary %>% group_by(Method) %>%
  summarise(x = min(agreement_data$qPCR[agreement_data$Method == Method]), y = max(agreement_data$calibrated[agreement_data$Method == Method]),
            txt = dplyr::first(txt), .groups = "drop")
p_agreement <- ggplot(agreement_data, aes(x = qPCR, y = calibrated)) +
  geom_ribbon(
    aes(ymin = qPCR / 1.5, ymax = qPCR * 1.5),
    fill = "grey85", alpha = 0.5
  ) +
  geom_abline(
    slope = 1, intercept = 0,
    colour = "grey25", linewidth = 0.45
  ) +
  geom_point(aes(colour = Taxon), size = 1.5, alpha = 0.85) +
  geom_text(
    data = lab,
    aes(x = x, y = y, label = txt),
    hjust = 0, vjust = 1, size = 2,
    inherit.aes = FALSE
  ) +
  facet_wrap(~Method, nrow = 1, scales = "fixed") +
  scale_x_log10() +
  scale_y_log10() +
  scale_x_log10(
    breaks = scales::breaks_log(n = 4),
    labels = scales::label_log(base = 10)
  ) +
  scale_y_log10(
    breaks = scales::breaks_log(n = 4),
    labels = scales::label_log(base = 10)
  ) +
  scale_colour_manual(
    values = c(SA = "#e15759", KP = "#4e9fd1",
               PM = "#2e8b8b", PG = "#2b3a67"),
    name = NULL
  ) +
  labs(
    x = "qPCR (copies/µL)",
    y = "Calibrated sequencing estimate"
  ) +
  theme_bw(base_size = 8,base_family = "Arial") +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    axis.line.y.left = element_line(colour = "black", linewidth = 0.45),
    axis.line.x.bottom = element_line(colour = "black", linewidth = 0.45),
    axis.ticks = element_line(colour = "black", linewidth = 0.3),
    axis.text = element_text(size = 6, colour = "black"),
    axis.title = element_text(size = 7, colour = "black"),
    strip.background = element_rect(fill = "white", colour = "black",
                                    linewidth = 0.45),
    strip.text = element_text(face = "bold", size = 7.2),
    plot.title = element_text(face = "bold", size = 10, hjust = 0),
    legend.position = "none",
    strip.text.x.top = element_text(
      face = "bold",
      size = 5,
      margin = margin(t = 1, b = 1, unit = "pt")
    )
  )
print(p_agreement)

# Fold differences ----
fold_differences <- read.csv("data.csv")

fold_differences <- fold_differences %>%
  mutate(
    log2fc = log2(fold),
    Method = factor(Method, levels = c("PMA+SPIKE", "SPIKE", "PMA", "RAW")),
    Taxon = factor(Taxon, levels = c("SA", "KP", "PM", "PG"))
  )

L_summary <- fold_differences %>%
  group_by(Taxon, Method) %>%
  summarise(
    mean_log2fc = mean(log2fc),
    sd_log2fc = sd(log2fc),
    .groups = "drop"
  )

dodge_width <- 0.7
dodge <- position_dodge(width = dodge_width)

p_fold <- ggplot(fold_differences, aes(x = Taxon, colour = Method, group = Method)) +
  annotate(
    "rect", xmin = -Inf, xmax = Inf,
    ymin = log2(0.71), ymax = log2(1.41),
    fill = "grey90", alpha = 0.6
  ) +
  geom_hline(yintercept = 0, colour = "grey15", linewidth = 0.3) +
  geom_hline(
    yintercept = log2(c(0.71, 1.41)),
    linetype = "dashed", colour = "grey50", linewidth = 0.3
  ) +

  geom_point(
    aes(y = log2fc),
    position = position_jitterdodge(
      jitter.width = 0.12, jitter.height = 0,
      dodge.width = dodge_width, seed = 123
    ),
    size = 1.36, alpha = 0.8, show.legend = TRUE
  ) +

  geom_errorbar(
    data = L_summary,
    aes(
      ymin = mean_log2fc - sd_log2fc,
      ymax = mean_log2fc + sd_log2fc
    ),
    position = dodge,
    width = 0.4, linewidth = 0.4,show.legend = FALSE
  ) +

  geom_errorbar(
    data = L_summary,
    aes(ymin = mean_log2fc, ymax = mean_log2fc),
    position = dodge,
    width = 0.4, linewidth = 0.4,
    show.legend = FALSE
  ) +
  scale_colour_manual(
    values = c(
      "PMA+SPIKE" = "#e08214",
      "SPIKE"     = "#4c9a52",
      "PMA"       = "#d6604d",
      "RAW"       = "#2166ac"
    ),
    name = NULL
  ) +
  guides(
    colour = guide_legend(
      override.aes = list(shape = 16, size = 2.2, alpha = 1)
    )
  ) +
  scale_y_continuous(
    breaks = log2(c(0.5, 0.71, 1, 1.41, 2)),
    labels = c("0.50", "0.71", "1", "1.41", "2")
  ) +
  labs(x = NULL, y = "Calibrated estimate / qPCR (fold)") +
  theme_classic(base_size = 8, base_family = "Arial") +
  theme(
    legend.position = "bottom",
    legend.key.size = grid::unit(2.2, "mm")
  )
print(p_fold)

# Performance metrics ----
performance_metrics <- read.csv("data.csv")
performance_metrics <- performance_metrics[order(performance_metrics$Score, decreasing = TRUE), ]
tile <- do.call(rbind, lapply(seq_len(nrow(performance_metrics)), function(i) {
  s <- performance_metrics[i, ]
  data.frame(Method = s$Method,
             Metric = c("BC", "Aitchison", "RMSE", "Max fold", "CCC", "≤1.5×", "Slope dev.", "Score"),
             Value = c(sprintf("%.3f", s$BC), sprintf("%.2f", s$Aitchison),
                       sprintf("%.3f", s$RMSE), paste0(sprintf("%.2f", s$Max_fold), "×"),
                       sprintf("%.3f", s$CCC), paste0(s$n15, "/", s$n),
                       sprintf("%.3f", s$Slope_dev), sprintf("%.1f", s$Score)),
             Rank = c(s$r_BC, s$r_Ait, s$r_RMSE, s$r_Max, s$r_CCC, s$r_15, s$r_Slope, NA))
}))
tile$Metric <- factor(tile$Metric,
                      levels = c("BC", "Aitchison", "RMSE", "Max fold", "CCC", "≤1.5×", "Slope dev.", "Score"))
tile$Method <- factor(tile$Method, levels = rev(performance_metrics$Method))
tile$fill_rank <- ifelse(is.na(tile$Rank), "score", as.character(tile$Rank))
tile$txt_col <- ifelse(tile$fill_rank %in% c("1", "4"), "white", "grey10")
plot_tile <- tile
plot_tile$Metric <- as.character(plot_tile$Metric)
plot_tile$Method <- trimws(as.character(plot_tile$Method))
plot_tile$Method[plot_tile$Method == "PMA+SPIKE"] <- "PMA + SPIKE"

metric_order <- if (is.factor(tile$Metric)) {
  levels(droplevels(tile$Metric))
} else {
  sort(unique(plot_tile$Metric))
}

score_rows <- as.character(plot_tile$fill_rank) == "score"
score_metric <- unique(plot_tile$Metric[which(score_rows)])
stopifnot(length(score_metric) == 1L)

metric_order <- c(setdiff(metric_order, score_metric), score_metric)
stopifnot(length(metric_order) == 8L)

metric_labels <- setNames(
  c(
    "BC\n↓", "Aitchison\n↓", "RMSE\n↓", "Max fold\n↓",
    "CCC\n↑", "≤1.5×\n↑", "Slope dev.\n↓", "Score\n(0–100)"
  ),
  metric_order
)

method_order <- c("PMA + SPIKE", "SPIKE", "PMA", "RAW")

p_metrics <- ggplot(plot_tile, aes(x = Metric, y = Method)) +

  geom_tile(
    data = plot_tile[!score_rows, ],
    aes(fill = fill_rank),
    width = 0.85, height = 0.97
  ) +

  geom_tile(
    data = plot_tile[score_rows, ],
    width = 0.87, height = 1,
    fill = "#F0F0F0", colour = "#404040", linewidth = 0.55
  ) +
  geom_text(
    aes(label = Value, colour = txt_col),
    family = "Arial", fontface = "bold", size = 2.7
  ) +
  scale_fill_manual(
    values = c(
      `1` = "#1B7138", `2` = "#ADC9B0",
      `3` = "#E8B1AE", `4` = "#B0162B"
    ),
    guide = "none"
  ) +
  scale_colour_manual(
    values = c(white = "white", grey10 = "#171717"),
    guide = "none"
  ) +
  scale_x_discrete(
    position = "top",
    limits = metric_order,
    labels = metric_labels,
    expand = expansion(add = 0.55)
  ) +
  scale_y_discrete(
    limits = rev(method_order),
    expand = expansion(add = 0.54)
  ) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 8, base_family = "Arial") +
  theme(
    panel.grid = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x.top = element_text(
      size = 7.4, face = "bold", colour = "#404040",
      lineheight = 1.05, margin = margin(b = 4)
    ),
    axis.text.y = element_text(
      size = 8.5, colour = "#171717",
      margin = margin(r = 6)
    ),
    plot.margin = margin(5, 5, 5, 5)
  )

print(p_metrics)

# Bland-Altman plots ----
bland_altman <- read.csv("data.csv")
bland_altman$mean_log <- (log10(bland_altman$qPCR) + log10(bland_altman$calibrated)) / 2
bland_altman$diff_log <- log10(bland_altman$calibrated) - log10(bland_altman$qPCR)
agreement_limits <- bland_altman %>% group_by(Method) %>%
  summarise(bias = mean(diff_log), lo = bias - 1.96 * sd(diff_log),
            hi = bias + 1.96 * sd(diff_log), .groups = "drop")
bland_altman$Method <- factor(bland_altman$Method, levels = c("PMA+SPIKE", "SPIKE", "PMA", "RAW"))
agreement_limits$Method <- factor(agreement_limits$Method, levels = levels(bland_altman$Method))
p_ba <- ggplot(bland_altman, aes(mean_log, diff_log)) +
  geom_hline(yintercept = 0, colour = "grey20") +
  geom_hline(data = agreement_limits, aes(yintercept = bias), linetype = "dashed", colour = "#2166ac") +
  geom_hline(data = agreement_limits, aes(yintercept = lo), linetype = "dotted", colour = "grey45") +
  geom_hline(data = agreement_limits, aes(yintercept = hi), linetype = "dotted", colour = "grey45") +
  geom_point(aes(colour = Taxon), size = 1.3, alpha = 0.85) +
  facet_wrap(~Method, nrow = 1) +
  scale_colour_manual(values = c(SA = "#e15759", KP = "#4e9fd1", PM =  "#2e8b8b",
                                 PG =  "#2b3a67"),
                      name = NULL) +
  labs(x = expression("mean of log"[10]*"(qPCR, estimate)"),
       y = expression(log[10]*"(estimate / qPCR)")) +
  theme_bw(base_size = 8,base_family = "Arial") +
  theme(strip.background = element_rect(fill = "white", colour = "black"),
        strip.text = element_text(size = 6.5),
        legend.position = "right", legend.key.size = unit(2, "mm"),
        legend.text = element_text(size = 6),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.title = element_text(size = 7,colour = "black"),
        axis.text  = element_text(size = 6,colour = "black"))
print(p_ba)

# Genus changes ----
genus_changes <- read.csv("A_genus.csv")

genus_changes$oral <- as.logical(genus_changes$oral)
genus_changes$genus <- factor(genus_changes$genus, levels = genus_changes$genus[order(genus_changes$log2fc)])
genus_changes$lab <- ifelse(genus_changes$fdr < 0.01, "**", ifelse(genus_changes$fdr < 0.05, "*", ""))
genus_changes$tip <- paste0(genus_changes$genus, ifelse(genus_changes$lab == "", "", paste0(" ", genus_changes$lab)))

pA <- ggplot(genus_changes, aes(x = log2fc, y = genus, fill = oral)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = 0, colour = "grey55", linetype = "dashed") +
  geom_text(aes(label = tip, hjust = ifelse(log2fc < 0, 1.06, -0.06)),
            size = 2, fontface = "italic", colour = "grey15") +
  scale_fill_manual(values = c(`TRUE` = "#f5a1a4", `FALSE` = "grey72"),
                    labels = c("Other", "Oral reference"), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0.46, 0.46))) +
  labs(x = "log2 fold change (PMA / RAW)", y = NULL) +
  theme_bw(base_size = 8,base_family = "Arial") +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "inside",
        legend.position.inside = c(0.98, 0.03),
        legend.justification = c(1, 0),
        legend.direction = "vertical",
        legend.key.size = grid::unit(2.6, "mm"),
        legend.text = element_text(size = 5),
        axis.text.x  = element_text(size = 7))
print(pA)

# Paired shares ----
paired_shares <- read.csv("B_share.csv")
stopifnot(all(c("sample", "raw", "pma") %in% names(paired_shares)))
stopifnot(!anyNA(paired_shares$sample), !anyDuplicated(paired_shares$sample))
paired_shares <- paired_shares[is.finite(paired_shares$raw) & is.finite(paired_shares$pma), ]

test <- t.test(paired_shares$pma, paired_shares$raw, paired = TRUE)
print(test)
print(wilcox.test(paired_shares$pma, paired_shares$raw, paired = TRUE, exact = FALSE))

share_plot_data <- pivot_longer(
  paired_shares, cols = c(raw, pma),
  names_to = "group", values_to = "share"
)
share_plot_data$group <- factor(share_plot_data$group,
                         levels = c("raw", "pma"),
                         labels = c("RAW", "PMA"))

p_parts <- strsplit(sprintf("%.2e", test$p.value), "e", fixed = TRUE)[[1]]
p_label <- sprintf(
  'italic(p) == %s ~ "\u00D7" ~ 10^{%d}',
  p_parts[1], as.integer(p_parts[2])
)

y_bracket <- max(share_plot_data$share) + 4

pB <- ggplot(share_plot_data, aes(x = group, y = share)) +
  geom_boxplot(
    aes(fill = group),
    width = 0.35, linewidth = 0.35, outlier.shape = NA
  ) +
  geom_line(
    aes(group = sample),
    colour = "grey65", linetype = "dashed",
    linewidth = 0.35, alpha = 0.65
  ) +
  geom_point(colour = "black", size = 1, alpha = 0.8) +
  annotate(
    "segment",
    x = c(1, 1, 2), xend = c(1, 2, 2),
    y = y_bracket + c(-1.5, 0, 0),
    yend = y_bracket + c(0, 0, -1.5),
    linewidth = 0.2
  ) +
  annotate(
    "text", x = 1.5, y = y_bracket + 1,
    label = p_label, parse = TRUE, vjust = 0, size = 2,family = "Arial"
  ) +
  scale_fill_manual(values = c(RAW = "#75abd7", PMA = "#f5a1a4")) +
  scale_y_continuous(
    breaks = seq(0, 100, 20),
    expand = expansion(mult = c(0.02, 0.08))
  ) +
  labs(x = NULL, y = "Relative abundance of\noral-associated genera (%)") +
  theme_classic(base_size = 8,base_family = "Arial") +
  theme(
    legend.position = "none",
    axis.title.y = element_text(size = 7),
    axis.text = element_text(colour = "black", size = 6)
  )

print(pB)

# Genus-specific paired changes ----
paired_genera <- read.csv("C_genus_paired.csv")

genus_order <- c(
  "Streptococcus", "Prevotella", "Porphyromonas",
  "Veillonella", "Fusobacterium", "Neisseria"
)

genus_plot_data <- paired_genera %>%
  mutate(genus = trimws(genus)) %>%
  filter(genus %in% genus_order, is.finite(log2fc)) %>%
  mutate(genus = factor(genus, levels = genus_order))

stopifnot(!anyDuplicated(genus_plot_data[c("genus", "sample")]))

counts <- genus_plot_data %>%
  group_by(genus) %>%
  summarise(
    n_up    = sum(log2fc > 0),
    n_down  = sum(log2fc < 0),
    n_equal = sum(log2fc == 0),
    n_total = n(),
    .groups = "drop"
  )

yr <- range(genus_plot_data$log2fc)
gap <- 0.06 * max(diff(yr), 1)
y_top <- yr[2] + gap
y_bottom <- yr[1] - gap

pC <- ggplot(genus_plot_data, aes(x = genus, y = log2fc)) +
  geom_hline(
    yintercept = 0, colour = "grey45",
    linetype = "dashed", linewidth = 0.45
  ) +
  geom_boxplot(
    fill = "white", alpha = 0.35,
    width = 0.45, linewidth = 0.45,
    outlier.shape = NA, colour = "grey30"
  ) +
  geom_point(
    aes(colour = log2fc < 0),
    position = position_jitter(width = 0.12, height = 0, seed = 123),
    size = 1, alpha = 0.75
  ) +
  scale_colour_manual(
    values = c("TRUE" = "#f5a1a4", "FALSE" = "#75abd7"),
    guide = "none"
  ) +
  geom_text(
    data = counts,
    aes(x = genus, label = paste0("n = ", n_up)),
    y = y_top, inherit.aes = FALSE,
    colour = "#75abd7", size = 2
  ) +
  geom_text(
    data = counts,
    aes(x = genus, label = paste0("n = ", n_down)),
    y = y_bottom, inherit.aes = FALSE,
    colour = "#D73027", size = 2
  ) +
  scale_x_discrete(
    expand = expansion(add = c(0.55, 0.45))
  ) +
  scale_y_continuous(
    breaks = seq(-15, 15, by = 5),
    expand = expansion(mult = 0)
  ) +
  coord_cartesian(
    ylim = c(y_bottom - 1, y_top + 1),
    expand = TRUE
  ) +
  labs(
    x = NULL,
    y = expression(log[2]~"fold change (PMA / RAW)")
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(
      angle = 20, hjust = 1, face = "italic", colour = "black"
    ),
    axis.text = element_text(size = 7,colour = "black"),
    axis.title = element_text(size = 7,colour = "black")
  )

print(pC)

# Reduction versus baseline ----
baseline_reduction <- read.csv("D_reduction.csv")
baseline_reduction <- subset(baseline_reduction, is.finite(raw) & is.finite(pma) & is.finite(red))
stopifnot(all(abs(baseline_reduction$red - (baseline_reduction$raw - baseline_reduction$pma)) < 1e-6))

fit <- lm(red ~ raw, data = baseline_reduction)
sm  <- summary(fit)

intercept <- unname(coef(fit)["(Intercept)"])
slope     <- unname(coef(fit)["raw"])
r2        <- sm$r.squared
p_value   <- sm$coefficients["raw", "Pr(>|t|)"]
n_samples <- nobs(fit)

print(sm)
print(confint(fit, "raw", level = 0.95))

p_parts <- strsplit(sprintf("%.2e", p_value), "e", fixed = TRUE)[[1]]

fit_labels <- c(
  sprintf(
    "italic(y) == %.3f * italic(x) %s %.2f",
    slope, if (intercept < 0) "-" else "+", abs(intercept)
  ),
  sprintf("italic(R)^2 == %.3f", r2),
  sprintf(
    'italic(p) == %s ~ "\u00D7" ~ 10^{%d}',
    p_parts[1], as.integer(p_parts[2])
  ),
  sprintf("italic(n) == %d", n_samples)
)

xr <- range(baseline_reduction$raw)
yr <- range(baseline_reduction$red)
label_x <- xr[1] + 0.025 * diff(xr)
label_y <- yr[2] - c(0.01, 0.075, 0.14, 0.205) * diff(yr)

pt <- ggplot(baseline_reduction, aes(x = raw, y = red)) +
  geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.4) +
  geom_smooth(
    method = "lm", formula = y ~ x,
    se = TRUE, level = 0.95,
    colour = "#df8088", fill = "grey80",
    alpha = 0.45, linewidth = 0.8
  ) +
  geom_point(colour = "#75abd7", size = 1.5, alpha = 0.8) +
  annotate(
    "text", x = rep(label_x, 4), y = label_y,
    label = fit_labels, parse = TRUE,
    hjust = 0, vjust = 1, size = 1.6
  ) +
  labs(
    x = "Relative abundance of oral-associated genera in RAW (%)",
    y = "Reduction (RAW − PMA  percentage points)"
  ) +
  theme_bw(base_size = 8,base_family = "Arial") +
  theme(
    panel.grid.minor = element_blank(),
    axis.text = element_text(colour = "black",size = 5),
    axis.title = element_text(size = 5)
  )

print(pt)

# Sensitivity analysis ----
sensitivity_data <- read.csv("E_sensitivity.csv")

definition_order <- c(
  "Strict (6)",
  "Broad (38)",
  "Anaerobic (20)",
  "eHOMD oral-major (61)",
  "eHOMD any (72)"
)

sensitivity_data$definition <- factor(sensitivity_data$definition, levels = definition_order)

stopifnot(all(c("definition", "share_raw", "share_pma", "pct") %in% names(sensitivity_data)))

sensitivity_data$definition <- trimws(sensitivity_data$definition)
stopifnot(
  !anyDuplicated(sensitivity_data$definition),
  setequal(sensitivity_data$definition, definition_order),
  all(is.finite(sensitivity_data$pct)),
  all(sensitivity_data$share_raw > 0)
)

pct_check <- 100 * (sensitivity_data$share_raw - sensitivity_data$share_pma) / sensitivity_data$share_raw
stopifnot(all(abs(sensitivity_data$pct - pct_check) < 0.01))

sensitivity_data$definition <- factor(sensitivity_data$definition, levels = definition_order)
sensitivity_data$label <- sprintf("%.0f%%", sensitivity_data$pct)

fill_values <- c(
  "Strict (6)"              = "#C9DFEF",
  "Broad (38)"              = "#99C4DF",
  "Anaerobic (20)"          = "#75ABD7",
  "eHOMD any (72)"          = "#BDBDBD",
  "eHOMD oral-major (61)"   = "#F5A1A4"
)

x_labels <- c(
  "Strict (6)"              = "Strict\n(6)",
  "Broad (38)"              = "Broad\n(38)",
  "Anaerobic (20)"          = "Anaerobic\n(20)",
  "eHOMD any (72)"          = "eHOMD any\n(72)",
  "eHOMD oral-major (61)"   = "eHOMD oral-major\n(61)"
)

y_top <- ceiling((max(sensitivity_data$pct) + 5) / 10) * 10

pe <- ggplot(sensitivity_data, aes(x = definition, y = pct)) +
  geom_col(aes(fill = definition), width = 0.64) +
  geom_text(
    aes(label = label),
    vjust = -0.45, size = 2, colour = "black"
  ) +
  scale_fill_manual(values = fill_values, guide = "none") +
  scale_x_discrete(labels = x_labels) +
  scale_y_continuous(
    breaks = seq(0, y_top, by = 10),
    expand = expansion(mult = c(0, 0))
  ) +
  coord_cartesian(ylim = c(0, y_top)) +
  labs(
    x = NULL,
    y = "Relative reduction in oral-associated share (%)"
  ) +
  theme_classic(base_size = 8,base_family = "Arial") +
  theme(
    axis.text.x  = element_text(size = 6, colour = "black", lineheight = 0.95),
    axis.text.y  = element_text(size = 7, colour = "black"),
    axis.title.y = element_text(size = 7, margin = margin(r = 8)),
    axis.ticks.x = element_blank()
  )

print(pe)

# Paired RAW versus PMA ----
input_file <- "D_reduction.csv"
font_family <- "Arial"

raw_pma_pairs <- read.csv(
  input_file,
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)

stopifnot(all(c("sample", "raw", "pma") %in% names(raw_pma_pairs)))

raw_pma_pairs <- raw_pma_pairs[is.finite(raw_pma_pairs$raw) & is.finite(raw_pma_pairs$pma), , drop = FALSE]

stopifnot(
  nrow(raw_pma_pairs) > 0,
  !anyNA(raw_pma_pairs$sample),
  !anyDuplicated(raw_pma_pairs$sample),
  all(raw_pma_pairs$raw >= 0 & raw_pma_pairs$raw <= 100),
  all(raw_pma_pairs$pma >= 0 & raw_pma_pairs$pma <= 100)
)

raw_pma_pairs$reduction_pp <- raw_pma_pairs$raw - raw_pma_pairs$pma

direction_levels <- c("Lower after PMA", "Higher after PMA", "Unchanged")
raw_pma_pairs$direction <- factor(
  ifelse(
    raw_pma_pairs$reduction_pp > 0, "Lower after PMA",
    ifelse(raw_pma_pairs$reduction_pp < 0, "Higher after PMA", "Unchanged")
  ),
  levels = direction_levels
)

n_pairs <- nrow(raw_pma_pairs)
n_lower <- sum(raw_pma_pairs$reduction_pp > 0)
n_higher <- sum(raw_pma_pairs$reduction_pp < 0)
n_unchanged <- sum(raw_pma_pairs$reduction_pp == 0)

lower_fraction <- n_lower / n_pairs
lower_ci <- binom.test(n_lower, n_pairs)$conf.int

n_changed <- n_lower + n_higher
sign_p <- if (n_changed > 0) {
  binom.test(n_lower, n_changed, p = 0.5, alternative = "two.sided")$p.value
} else {
  NA_real_
}

set.seed(2026)
n_boot <- 20000
boot_medians <- replicate(
  n_boot,
  median(sample(raw_pma_pairs$reduction_pp, size = n_pairs, replace = TRUE))
)

reduction_iqr <- quantile(raw_pma_pairs$reduction_pp, c(0.25, 0.75))
reduction_ci <- quantile(boot_medians, c(0.025, 0.975))

raw_pma_stats <- data.frame(
  n_pairs = n_pairs,
  n_lower = n_lower,
  n_higher = n_higher,
  n_unchanged = n_unchanged,
  percent_lower = 100 * lower_fraction,
  percent_lower_ci_low = 100 * lower_ci[1],
  percent_lower_ci_high = 100 * lower_ci[2],
  sign_test_p = sign_p,
  median_reduction_pp = median(raw_pma_pairs$reduction_pp),
  reduction_q1_pp = unname(reduction_iqr[1]),
  reduction_q3_pp = unname(reduction_iqr[2]),
  median_reduction_ci_low_pp = unname(reduction_ci[1]),
  median_reduction_ci_high_pp = unname(reduction_ci[2])
)

print(raw_pma_stats, row.names = FALSE, digits = 4)

plot_label <- sprintf(
  "Lower after PMA\n%d/%d (%.1f%%)",
  n_lower, n_pairs, 100 * lower_fraction
)

direction_colors <- c(
  "Lower after PMA" = "#75ABD7",
  "Higher after PMA" = "#F5A1A4",
  "Unchanged" = "#BDBDBD"
)

p_paired <- ggplot(raw_pma_pairs, aes(x = raw, y = pma, fill = direction)) +
  geom_abline(
    intercept = 0, slope = 1,
    linetype = "dashed", colour = "grey50", linewidth = 0.45
  ) +
  geom_point(
    shape = 21, size = 1.9, stroke = 0.18,
    colour = "grey35", alpha = 0.78
  ) +
  annotate(
    "text",
    x = 1.8, y = 100,
    label = plot_label,
    hjust = 0, vjust = 1,
    size = 1.8, family = font_family,
    lineheight = 0.95
  ) +
  scale_fill_manual(values = direction_colors, name = NULL) +
  scale_x_continuous(breaks = seq(0, 100, 25)) +
  scale_y_continuous(breaks = seq(0, 100, 25)) +
  coord_fixed(ratio = 1, xlim = c(0, 100), ylim = c(0, 100)) +
  labs(
    x = "Oral-associated genera in RAW (%)",
    y = "Oral-associated genera after PMA (%)"
  ) +
  theme_bw(base_size = 8, base_family = font_family) +
  theme(
    legend.position = "top",
    legend.justification = "left",
    legend.box.spacing = grid::unit(1, "pt"),
    legend.margin = margin(t = 0, r = 0, b = 0, l = 0, unit = "pt"),
    legend.key.width = grid::unit(5, "pt"),
    legend.text = element_text(size = 5),
    axis.text = element_text(size = 6, colour = "black"),
    axis.title = element_text(size = 6, colour = "black"),
    plot.margin = margin(4, 6, 4, 4, unit = "pt"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

print(p_paired)

# LEfSe results ----
lefse <- read.csv("plot_data.csv")
plot_lda <- function(dataset, target, title, limits, key_size, right_margin) {
  lda_data <- dataset %>% filter(method == target) %>% arrange(signed)
  lda_data$enrich <- factor(lda_data$enrich, levels = c("HC", "LRTI"))
  labels <- as.character(lda_data$taxon)
  if (target == "RAW") {
    labels <- sub("Burkholderia-Caballeronia-Paraburkholderia",
                  "Burkholderia-Caballeronia-P.", labels, fixed = TRUE)
  }
  lda_data$lab <- factor(labels, levels = labels)
  ggplot(lda_data, aes(x = signed, y = lab, fill = enrich)) +
    geom_col(width = 0.70) +
    geom_vline(xintercept = 0, linetype = "solid", colour = "grey35", linewidth = 0.3) +
    geom_vline(xintercept = c(-2, 2), linetype = "dashed", colour = "grey60", linewidth = 0.35) +
    geom_text(aes(x = signed, label = lab,
                  hjust = ifelse(signed > 0, -0.05, 1.05)),
              size = 1.5, fontface = "italic", colour = "grey15") +
    scale_fill_manual(values = c(HC = "#3b6ea5", LRTI = "#d1495b"), name = NULL) +
    coord_cartesian(xlim = limits, clip = "off") +
    labs(title = title,
         x = "LDA score", y = NULL) +
    theme_bw(base_size = 8,base_family = "Arial") +
    theme(
      axis.text.y        = element_blank(),
      axis.ticks.y       = element_blank(),
      axis.text.x        = element_text(size = 7),
      panel.grid.major.y = element_blank(),
      panel.grid.minor   = element_blank(),
      panel.grid.major.x = element_blank(),
      plot.title = element_text(hjust = 0.5,size = 7),
      legend.position = "inside",
      legend.position.inside = c(0.01, 0.98),
      legend.justification = c(0, 1),
      legend.direction = "horizontal",
      legend.key.size    = unit(key_size, "mm"),
      legend.text        = element_text(size = 5),
      axis.title.x = element_text(size = 7),
      plot.margin = margin(t = 5, r = right_margin, b = 5, l = 26, unit = "pt")
    )
}
print(plot_lda(lefse, "RAW", "RAW", c(-5, 4), 1.5, 5))
print(plot_lda(lefse, "PMA+spike", "PMA", c(-4.1, 4.2), 2.4, 26))

# ROC curves ----
roc_predictions <- read.csv(
  "predictions.csv",
  fileEncoding = "UTF-8-BOM"
)

roc_stats <- read.csv(
  "stats.csv",
  fileEncoding = "UTF-8-BOM"
)

y <- factor(roc_predictions$group, levels = c("HC", "LRTI"))

r1 <- roc(
  y, roc_predictions$pred_a,
  quiet = TRUE,
  direction = "<"
)

r2 <- roc(
  y, roc_predictions$pred_b,
  quiet = TRUE,
  direction = "<"
)

a1 <- as.numeric(auc(r1))
a2 <- as.numeric(auc(r2))

ci1 <- as.numeric(ci.auc(r1, method = "delong"))
ci2 <- as.numeric(ci.auc(r2, method = "delong"))

roc_curves <- rbind(
  data.frame(
    fpr = 1 - r1$specificities,
    tpr = r1$sensitivities,
    set = "RAW"
  ),
  data.frame(
    fpr = 1 - r2$specificities,
    tpr = r2$sensitivities,
    set = "PMA+SPIKE"
  )
)

col_raw <- "#3B6EA5"
col_pma <- "#C64B64"

raw_label <- sprintf(
  "AUC %.3f (95%% CI %.3f–%.3f)",
  a1, ci1[1], ci1[3]
)

pma_label <- sprintf(
  "AUC %.3f (95%% CI %.3f–%.3f)",
  a2, ci2[1], ci2[3]
)

delta_label <- sprintf(
  "ΔAUC = %.3f (95%% CI %.3f–%.3f)",
  roc_stats$delta_AUC[1],
  roc_stats$CI_low[1],
  roc_stats$CI_high[1]
)

p_value <- roc_stats$p_value[1]

if (p_value == 0) {

  p_label <- "italic(P) < 2.2 %*% 10^{-16}"

} else if (p_value < 0.001) {

  exponent <- floor(log10(p_value))
  coefficient <- p_value / 10^exponent

  p_label <- sprintf(
    "italic(P) == %.2f %%*%% 10^{%d}",
    coefficient, exponent
  )

} else {

  p_label <- sprintf(
    "italic(P) == %.4f",
    p_value
  )
}

x_start <- 0.43
x_auc   <- 0.6

y_title <- 0.330
y_pma   <- 0.265
y_raw   <- 0.205
y_delta <- 0.140
y_p     <- 0.075

text_size <- 2.15

p <- ggplot(
  roc_curves,
  aes(
    x = fpr,
    y = tpr,
    colour = set,
    group = set
  )
) +

  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    colour = "grey70",
    linewidth = 0.55
  ) +
  geom_path(
    linewidth = 0.85,
    lineend = "round",
    linejoin = "round"
  ) +
annotate(
  "text",
  x = x_start,
  y = y_title,
  label = "HC vs LRTI",
  hjust = 0,
  size = 2,
  fontface = "bold",
  family = "Arial",
  colour = "black"
) +

  annotate(
    "text",
    x = x_start,
    y = y_pma,
    label = "PMA+SPIKE",
    hjust = 0,
    size = 1.7,
    family = "Arial",
    colour = col_pma
  ) +

  annotate(
    "text",
    x = x_auc,
    y = y_pma,
    label = pma_label,
    hjust = 0,
    size = 1.7,
    family = "Arial",
    colour = col_pma
  ) +

  # RAW

  annotate(
    "text",
    x = x_start,
    y = y_raw,
    label = "RAW",
    hjust = 0,
    size = 1.7,
    family = "Arial",
    colour = col_raw
  ) +

  annotate(
    "text",
    x = x_auc,
    y = y_raw,
    label = raw_label,
    hjust = 0,
    size = 1.7,
    family = "Arial",
    colour = col_raw
  ) +

  # ΔAUC

  annotate(
    "text",
    x = x_start,
    y = y_delta,
    label = delta_label,
    hjust = 0,
    size = 1.7,
    family = "Arial",
    colour = "black"
  ) +

  annotate(
    "text",
    x = x_start,
    y = y_p,
    label = p_label,
    parse = TRUE,
    hjust = 0,
    size = 1.7,
    family = "Arial",
    colour = "black"
  ) +

  # ----------------------------------------------------------

scale_colour_manual(
  values = c(
    "RAW" = col_raw,
    "PMA+SPIKE" = col_pma
  ),
  guide = "none"
) +

  scale_x_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.25),
    labels = scales::label_number(accuracy = 0.01),
    expand = expansion(mult = 0.005)
  ) +

  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.25),
    labels = scales::label_number(accuracy = 0.01),
    expand = expansion(mult = 0.005)
  ) +

  coord_fixed(ratio = 1) +

  labs(
    x = "False positive rate (1 − specificity)",
    y = "Sensitivity"
  ) +

  # ----------------------------------------------------------

theme_classic(
  base_size = 7,
  base_family = "Arial"
) +

  theme(
    panel.border = element_rect(
      colour = "grey20",
      fill = NA,
      linewidth = 0.5
    ),

    axis.line = element_blank(),

    axis.text = element_text(
      size = 7,
      colour = "black"
    ),

    axis.title = element_text(
      size = 8,
      colour = "black"
    ),

    axis.ticks = element_line(
      colour = "black",
      linewidth = 0.4
    ),

    axis.ticks.length = grid::unit(1.2, "mm"),

    panel.grid = element_blank(),

    legend.position = "none"

  )

print(p)
