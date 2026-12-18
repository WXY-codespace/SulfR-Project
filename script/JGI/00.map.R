suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(maps)
})

source("script/utils/load_jgi.R")
data_dir <- "data/JGI/"

plot_dir <- file.path("plot/JGI/00.map/")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

eco_shapes <- c("Environmental" = 21, "Host-associated" = 22, "Engineered" = 23)

quality_mags <- load_mag_screening(data_dir) %>%
    filter(bin_quality %in% c("HQ", "MQ")) %>%
    select(MAG_ID)

pos <- load_positive_hits(data_dir) %>%
    distinct(MAG_ID, cluster) %>%
    semi_join(quality_mags, by = "MAG_ID") %>%
    transmute(MAG_ID, cluster, metagenome_id = sub("_.*$", "", MAG_ID))

metadata <- load_ecology(data_dir)

df <- pos %>%
    left_join(metadata, by = "metagenome_id") %>%
    mutate(
        coord_ok = is.finite(latitude) &
            is.finite(longitude) &
            latitude >= -90 &
            latitude <= 90 &
            longitude >= -180 &
            longitude <= 180
    )

world <- map_data("world")
map_df <- df %>%
       filter(coord_ok) %>%
       mutate(lat = round(latitude, 2), lon = round(longitude, 2)) %>%
       group_by(lat, lon, ecosystem, cluster) %>%
       summarise(
              n_mags = n_distinct(MAG_ID),
              .groups = "drop"
       )

# Legend n = positive MAGs with valid coordinates, not number of map points.
cluster_counts <- map_df %>%
     group_by(cluster) %>%
     summarise(n = sum(n_mags), .groups = "drop")
ecosystem_counts <- df %>%
     filter(coord_ok) %>%
     group_by(ecosystem) %>%
     summarise(n = n_distinct(MAG_ID), .groups = "drop") %>%
     arrange(desc(n))
cluster_levels <- cluster_counts$cluster
cluster_labels <- setNames(
     paste0(
          cluster_levels,
          " (n = ",
          scales::comma(cluster_counts$n, accuracy = 1),
          ")"
     ),
     cluster_levels
)
ecosystem_labels <- setNames(
     paste0(
          ecosystem_counts$ecosystem,
          " (n = ",
          scales::comma(ecosystem_counts$n, accuracy = 1),
          ")"
     ),
     ecosystem_counts$ecosystem
)

stopifnot(
     nrow(df) == nrow(pos),
     sum(ecosystem_counts$n) == n_distinct(df$MAG_ID[df$coord_ok])
)

both_clusters <- df %>%
     distinct(MAG_ID, cluster) %>%
     count(MAG_ID) %>%
     filter(n == 2L) %>%
     nrow()

p_map <- ggplot() +
     geom_polygon(
          data = world,
          aes(x = long, y = lat, group = group),
          fill = "grey95",
          colour = "grey70",
          linewidth = 0.2
     ) +
     geom_point(
          data = arrange(map_df, desc(n_mags)),
          aes(
               x = lon,
               y = lat,
               size = n_mags,
               fill = cluster,
               shape = ecosystem
          ),
          colour = "grey30",
          alpha = 0.75,
          stroke = 0.25
     ) +
     scale_size_continuous(
          range = c(3, 12),
          trans = "log10", # A minimum size keeps rare observations visible; log10 compresses the range.
          breaks = c(1, 5, 20, 100, 500),
          name = "Positive MAGs"
     ) +
     scale_fill_manual(
          values = c("SulfR-H" = "#DE7047", "SulfR-T" = "#3975B5"),
          breaks = cluster_levels,
          labels = cluster_labels,
          name = "Cluster"
     ) +
     scale_shape_manual(
          values = eco_shapes,
          breaks = ecosystem_counts$ecosystem,
          labels = ecosystem_labels,
          name = "Ecosystem"
     ) +
     guides(
          fill = guide_legend(
               order = 1,
               ncol = 1,
               override.aes = list(size = 3, shape = 21, alpha = 1)
          ),
          shape = guide_legend(
               order = 2,
               override.aes = list(size = 3, colour = "grey30", alpha = 1)
          ),
          size = guide_legend(
               order = 3,
               override.aes = list(shape = 16, colour = "grey30", alpha = 1)
          )
     ) +
     coord_fixed(1.3, xlim = c(-180, 180), ylim = c(-90, 90)) +
     labs(
          title = "SulfR-H/T MAGs in JGI metagenomes",
          subtitle = paste0(
               n_distinct(df$MAG_ID),
               " MAGs, ",
               n_distinct(df$MAG_ID) - n_distinct(df$MAG_ID[df$coord_ok]),
               " MAGs missing coordinates, ",
               both_clusters,
               " MAGs carrying both clusters"
          )
     ) +
     theme_void(base_size = 12) +
     theme(
          plot.title = element_text(face = "bold", hjust = 0.1, vjust = -5),
          plot.subtitle = element_text(colour = "black", hjust = 0.135, vjust = -5, face = "italic"),
          plot.caption = element_text(colour = "grey40", size = 8),
          legend.position = "right",
          legend.box = "vertical",
          legend.text = element_text(size = 8),
          legend.title = element_text(size = 10)
     )

ggsave(
     file.path(plot_dir, "SulfR_positive_mags_map.pdf"),
     p_map,
     width = 10,
     height = 7,
     units = "in",
     bg = "white"
)
