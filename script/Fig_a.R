# Fig_a.R — Species abundance comparison (CKD vs CON)
set.seed(42)
source("script/utils/load_data.R")
source("script/utils/abundance_stats.R")

# 1. Setup
dir_data <- "data/"
dir_plot <- "plot/"
my_color <- c(CON = "#99AFC9", CKD = "#DD797C")
SPECIES <- c("E. coli", "B. wadsworthia")

# 2. Load data
df <- load_species_data(dir_data, c("Escherichia_coli", "Bilophila_wadsworthia")) %>%
  mutate(species = case_when(
    species == "Escherichia_coli" ~ "E. coli",
    species == "Bilophila_wadsworthia" ~ "B. wadsworthia"
  )) %>%
  mutate(species = factor(species, levels = SPECIES),
         group = factor(group, levels = c("CON", "CKD")))

# 3. Statistical test
diff_stats <- df %>%
  group_by(species) %>%
  summarise(
    p.value = group_p_value(pick(everything())),
    .groups = "drop"
  ) %>%
  mutate(
    label = format_p_label(p.value),
    xnum = as.numeric(factor(species, levels = SPECIES))
  ) 

# 4. Visualization
plot_a <- ggplot(df, aes(x = species, y = log_abundance)) +
  geom_boxplot(
    aes(fill = group),
    outlier.shape = NA,
    position = position_dodge(width = 0.8)
  ) +
  geom_point(
    aes(fill = group, group = group),
    shape = 21,
    size = 1,
    alpha = 0.6,
    position = position_jitterdodge(jitter.width = 0.4, dodge.width = 0.8)
  ) +
  geom_text(
    data = diff_stats,
    aes(x = species, y = 2.25, label = label),
    size = 3,
    vjust = 0.5,
    color = "black"
  ) +
  geom_segment(
    data = diff_stats,
    aes(x = xnum - 0.2, xend = xnum + 0.2, y = 2, yend = 2),
    linewidth = 0.25,
    inherit.aes = FALSE
  ) +
  geom_segment(
    data = diff_stats,
    aes(x = xnum - 0.2, xend = xnum - 0.2, y = 2, yend = 1.8),
    linewidth = 0.25,
    inherit.aes = FALSE
  ) +
  geom_segment(
    data = diff_stats,
    aes(x = xnum + 0.2, xend = xnum + 0.2, y = 2, yend = 1.8),
    linewidth = 0.25,
    inherit.aes = FALSE
  ) +
  scale_fill_manual(values = my_color) +
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.15))) +
  labs(x = "", y = expression(Log[10]~Abundance)) +
  theme_bw() +
  theme(
    axis.text.x = element_text(face = "italic", color = "black", angle = 0),
    axis.text.y = element_text(color = "black"),
    panel.grid = element_blank(),
  )

ggsave(
  plot = plot_a,
  filename = paste0(dir_plot, "Figure a.pdf"),
  width = 4,
  height = 4
)
