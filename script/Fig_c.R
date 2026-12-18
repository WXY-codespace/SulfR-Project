# Fig_c.R — Gene functional abundance comparison (CKD vs CON)
set.seed(42)
source("script/utils/load_data.R")
source("script/utils/abundance_stats.R")

# 1. Setup
dir_data <- "data/"
dir_plot <- "plot/"
my_color <- c(CON = "#99AFC9", CKD = "#DD797C")
GENES <- c("AssT", "SulfR_H")

# 2. Load data
df <- load_uniref_data(dir_data, GENES) %>%
  mutate(
    Age = as.numeric(Age),
    Gender = as.factor(Gender),
    BMI = as.numeric(BMI),
    group = factor(group, levels = c("CON", "CKD")),
  ) 

# 3. Statistical test
diff_stats <- df %>%
  group_by(GeneID) %>%
  summarise(
    p.value = group_p_value(pick(everything())),
    top = max(log_abundance, na.rm = TRUE),
    span = diff(range(log_abundance, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  mutate(
    label = format_p_label(p.value),
    bracket_y = top + 0.08 * span,
    tip_y = top + 0.04 * span,
    label_y = top + 0.14 * span
  )

# 4. Visualization
plot_c <- ggplot(df, aes(x = group, y = log_abundance, fill = group)) +
  geom_violin(width = 0.8, linewidth = 0.25) +
  geom_boxplot(
    outlier.shape = NA, width = 0.25,
    color = "black", fill = "white",
    linewidth = 0.25
  ) +
  geom_jitter(
    shape = 16, width = 0.2, alpha = 0.7,
    size = 0.5, color = "black"
  ) +
  facet_wrap(~GeneID, scales = "free_y", ncol = 2) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.06))) +
  scale_fill_manual(values = my_color) +
  geom_text(
    data = diff_stats,
    aes(x = 1.5, y = label_y, label = label),
    inherit.aes = FALSE,
    size = 3,
    linewidth = 0.25
  ) +
  geom_segment(
    data = diff_stats,
    aes(x = 1, xend = 2, y = bracket_y, yend = bracket_y),
    inherit.aes = FALSE,
    linewidth = 0.25
  ) +
  geom_segment(
    data = diff_stats,
    aes(x = 1, xend = 1, y = bracket_y, yend = tip_y),
    inherit.aes = FALSE,
    linewidth = 0.25
  ) +
  geom_segment(
    data = diff_stats,
    aes(x = 2, xend = 2, y = bracket_y, yend = tip_y),
    inherit.aes = FALSE,
    linewidth = 0.25
  ) +
  labs(x = "", y = expression(Log[10]~Abundance)) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(colour = "black", linewidth = 0.25, fill = NA)
  )

ggsave(paste0(dir_plot, "Figure c.pdf"), plot_c, width = 6, height = 4)
