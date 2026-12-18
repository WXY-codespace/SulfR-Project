suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
})

source("script/utils/load_jgi.R")
data_dir <- "data/JGI/"
result_dir <- file.path("result/JGI/02.eco_enrichment/")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

plot_dir <- file.path("plot/JGI/02.eco_enrichment/")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

habitat_levels <- c("ecosystem", "ecosystem_category", "ecosystem_type", "ecosystem_subtype", "specific_ecosystem")
level_labels <- c(
    ecosystem = "Ecosystem",
    ecosystem_category = "Ecosystem category",
    ecosystem_type = "Ecosystem type",
    ecosystem_subtype = "Ecosystem subtype",
    specific_ecosystem = "Specific ecosystem"
)
q_cutoff <- 0.05

metadata <- load_ecology(data_dir) %>%
    select(metagenome_id, all_of(habitat_levels)) %>%
    mutate(
        across(all_of(habitat_levels), ~ {
            label <- trimws(.x)
            replace(label, tolower(label) %in% c("", "missing", "unclassified", "unknown", "none", "na", "n/a"),
                NA_character_)
        }),
        ecosystem_category = if_else(
            grepl("^(human|mammals[[:space:]]*[:：][[:space:]]*human)$", ecosystem_category, ignore.case = TRUE),
            "Human", ecosystem_category
        )
    )

mag_status <- load_mag_screening(data_dir)
mag_clusters <- load_positive_hits(data_dir) %>%
    distinct(MAG_ID, cluster)

stopifnot(
    !anyDuplicated(metadata$metagenome_id),
    !anyDuplicated(mag_status$MAG_ID),
    !anyDuplicated(mag_clusters[c("MAG_ID", "cluster")]),
    all(mag_clusters$MAG_ID %in% mag_status$MAG_ID[mag_status$status == "detected"])
)

mag <- mag_status %>%
    filter(status %in% c("detected", "not_detected"),
        bin_quality %in% c("HQ", "MQ")) %>%
    select(MAG_ID) %>%
    mutate(metagenome_id = sub("_.*$", "", MAG_ID)) %>%
    left_join(metadata, by = "metagenome_id")

clusters <- c("SulfR-H", "SulfR-T")
cluster_screened_totals <- mag_clusters %>%
    semi_join(mag, by = "MAG_ID") %>%
    count(cluster, name = "cluster_mags_screened_hq_mq")

test_habitat_level <- function(level) {
    fields <- habitat_levels[seq_len(match(level, habitat_levels))]
    mag_habitat <- mag %>%
        filter(if_all(all_of(fields), ~ !is.na(.x))) %>%
        mutate(habitat = .data[[level]]) %>%
        unite(habitat_path, all_of(fields), sep = " > ") %>%
        select(MAG_ID, habitat, habitat_path)

    test_habitat_groups(mag_habitat, level)
}

test_habitat_groups <- function(mag_habitat, level) {
    habitat_counts <- mag_habitat %>%
        count(habitat, habitat_path, name = "mags_in_habitat")

    detections <- mag_habitat %>%
        inner_join(mag_clusters, by = "MAG_ID") %>%
        count(habitat_path, cluster, name = "cluster_mags_in_habitat")

    cluster_totals <- detections %>%
        group_by(cluster) %>%
        summarise(cluster_mags_total = sum(cluster_mags_in_habitat), .groups = "drop")

    expand_grid(habitat_counts, cluster = clusters) %>%
        left_join(detections, by = c("habitat_path", "cluster")) %>%
        left_join(cluster_totals, by = "cluster") %>%
        left_join(cluster_screened_totals, by = "cluster") %>%
        mutate(
            level = level,
            mags_screened_hq_mq = nrow(mag),
            mags_total = nrow(mag_habitat),
            mags_missing_habitat = mags_screened_hq_mq - mags_total,
            cluster_mags_screened_hq_mq = coalesce(cluster_mags_screened_hq_mq, 0L),
            cluster_mags_in_habitat = coalesce(cluster_mags_in_habitat, 0L),
            cluster_mags_total = coalesce(cluster_mags_total, 0L),
            cluster_mags_missing_habitat = cluster_mags_screened_hq_mq - cluster_mags_total,
            mags_other_habitats = mags_total - mags_in_habitat,
            cluster_mags_other_habitats = cluster_mags_total - cluster_mags_in_habitat,
            prevalence_in_habitat = cluster_mags_in_habitat / mags_in_habitat,
            prevalence_other_habitats = if_else(
                mags_other_habitats > 0, cluster_mags_other_habitats / mags_other_habitats, NA_real_
            ),
            expected_cluster_mags = mags_in_habitat * cluster_mags_total / mags_total,
            fold_enrichment = if_else(
                expected_cluster_mags > 0, cluster_mags_in_habitat / expected_cluster_mags, NA_real_
            ),
            testable = mags_other_habitats > 0 & cluster_mags_total > 0 & cluster_mags_total < mags_total,
            p_value = if_else(
                testable,
                phyper(cluster_mags_in_habitat - 1, cluster_mags_total,
                    mags_total - cluster_mags_total, mags_in_habitat, lower.tail = FALSE),
                NA_real_
            ),
            q_value = p.adjust(p_value, method = "BH", n = sum(testable)),
            significant = testable & q_value < q_cutoff &
                prevalence_in_habitat > prevalence_other_habitats
        ) %>%
        select(
            level, habitat, habitat_path, cluster,
            mags_screened_hq_mq, mags_missing_habitat, mags_total,
            cluster_mags_screened_hq_mq, cluster_mags_missing_habitat, mags_in_habitat,
            cluster_mags_in_habitat, mags_other_habitats, cluster_mags_other_habitats,
            prevalence_in_habitat, prevalence_other_habitats, expected_cluster_mags, fold_enrichment,
            p_value, q_value, significant
        ) %>%
        arrange(q_value, p_value, habitat_path, cluster)
}

enrichment <- bind_rows(lapply(habitat_levels, test_habitat_level))

write_tsv(enrichment, file.path(result_dir, "SulfR_HT_cluster_habitat_enrichment.tsv"))

prepare_habitat_plot <- function(enrichment) {
    plot_df <- enrichment %>%
        group_by(level, habitat_path) %>%
        filter(any(significant)) %>%
        ungroup() %>%
        mutate(
            cluster = factor(cluster, levels = rev(clusters)),
            significance = case_when(
                q_value < 0.001 ~ "***",
                q_value < 0.01 ~ "**",
                q_value < q_cutoff ~ "*",
                .default = ""
            )
        )

    habitat_paths <- enrichment %>%
        distinct(level, habitat_path, mags_in_habitat) %>%
        mutate(parent_path = sub(" > [^>]+$", "", habitat_path))

    ordered_paths <- list()
    parent_order <- character()
    for (habitat_level in habitat_levels) {
        ordered_paths[[habitat_level]] <- habitat_paths %>%
            filter(level == habitat_level) %>%
            arrange(match(parent_path, parent_order), desc(mags_in_habitat), habitat_path)
        parent_order <- ordered_paths[[habitat_level]]$habitat_path
    }

    habitat_columns <- bind_rows(ordered_paths) %>%
        semi_join(distinct(plot_df, level, habitat_path), by = c("level", "habitat_path")) %>%
        mutate(habitat_position = row_number(), .by = level)

    plot_df <- plot_df %>%
        left_join(select(habitat_columns, level, habitat_path, habitat_position), by = c("level", "habitat_path"))

    list(points = plot_df, columns = habitat_columns)
}

habitat_plot <- prepare_habitat_plot(enrichment)
plot_df <- habitat_plot$points
habitat_columns <- habitat_plot$columns

add_parent_axis <- function(p, columns) {
    bands <- columns %>%
        filter(level != "ecosystem") %>%
        summarise(xmin = min(x) - 0.35, xmax = max(x) + 0.35, .by = c(level, parent_path)) %>%
        mutate(label = sub("^.* > ", "", parent_path))

    built <- ggplot_build(p)
    x_range <- built$layout$panel_params[[1L]]$x.range
    to_panel <- function(x) (x - x_range[1L]) / diff(x_range)
    parent_text <- grid::textGrob(
        bands$label, x = grid::unit(to_panel((bands$xmin + bands$xmax) / 2), "npc"),
        y = grid::unit(1, "npc") - grid::unit(3.5, "mm"),
        just = c("right", "top"), rot = 45,
        gp = grid::gpar(col = "grey25", fontsize = 9)
    )
    annotation <- grid::grobTree(
        grid::segmentsGrob(
            x0 = grid::unit(to_panel(bands$xmin), "npc"), x1 = grid::unit(to_panel(bands$xmax), "npc"),
            y0 = grid::unit(1, "npc") - grid::unit(1.5, "mm"),
            y1 = grid::unit(1, "npc") - grid::unit(1.5, "mm"),
            gp = grid::gpar(col = "#687683", lwd = 0.8)
        ),
        parent_text
    )
    gt <- ggplot_gtable(built)
    axis_bottom <- gt$layout$b[gt$layout$name == "axis-b"]
    panel <- gt$layout[gt$layout$name == "panel", ]
    gt <- gtable::gtable_add_rows(gt, grid::grobHeight(parent_text) + grid::unit(5.5, "mm"),
        pos = axis_bottom)
    gtable::gtable_add_grob(gt, annotation, t = axis_bottom + 1L, l = panel$l, r = panel$r,
        clip = "off", name = "parent-habitat-axis")
}

navy_cols <- c("#FFFFFF", "#8999AC", "#1C3855")
navy_stops <- c(0, 0.31, 1)
navy_cluster_order <- rev(clusters)

star_text_colour <- function(fold, fold_max) {
    intensity <- scales::rescale(log2(fold), from = log2(c(1, fold_max)))
    palette <- scales::pal_gradient_n(navy_cols, values = navy_stops)
    rgb <- grDevices::col2rgb(palette(intensity)) / 255
    linear_rgb <- ifelse(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055)^2.4)
    luminance <- as.vector(c(0.2126, 0.7152, 0.0722) %*% linear_rgb)
    if_else(luminance < 0.179, "white", "black")
}

plot_navy_bubble <- function(panel_levels) {
    fold_max <- max(c(2, plot_df$fold_enrichment[plot_df$significant]))
    fold_breaks <- 2^seq.int(0, floor(log2(fold_max)))
    count_max <- max(c(1, plot_df$cluster_mags_in_habitat[plot_df$significant]))
    columns <- habitat_columns %>%
        filter(level %in% panel_levels) %>%
        arrange(match(level, panel_levels), habitat_position) %>%
        mutate(
            parent_break = level != "ecosystem" & parent_path != lag(parent_path, default = first(parent_path)),
            habitat_position = habitat_position + 0.4 * cumsum(parent_break),
            .by = level
        )

    level_spans <- columns %>%
        summarise(last_position = max(habitat_position), .by = level) %>%
        mutate(
            offset = lag(cumsum(last_position + 0.5), default = 0),
            xmin = offset + 0.5,
            xmax = offset + last_position + 0.5,
            label = unname(level_labels[level])
        )

    columns <- columns %>%
        inner_join(select(level_spans, level, offset), by = "level", relationship = "many-to-one") %>%
        mutate(x = habitat_position + offset) %>%
        arrange(x)

    points <- plot_df %>%
        filter(significant) %>%
        inner_join(select(columns, level, habitat_path, x), by = c("level", "habitat_path"),
            relationship = "many-to-one") %>%
        mutate(
            y = match(cluster, navy_cluster_order),
            star_colour = star_text_colour(fold_enrichment, fold_max)
        )

    n_clusters <- length(navy_cluster_order)
    row_grid <- expand_grid(level_spans, y = seq_len(n_clusters))

    child_labels <- stringr::str_wrap(sub("^.* > ", "", columns$habitat_path), width = 22)
    p <- ggplot() +
        geom_segment(data = row_grid, aes(x = xmin, xend = xmax, y = y, yend = y),
                     colour = "#C2C8CE", linetype = "dashed", linewidth = 0.25) +
        geom_segment(data = columns, aes(x = x, xend = x, y = 0.5, yend = n_clusters + 0.5),
                     colour = "#C2C8CE", linetype = "dashed", linewidth = 0.25) +
        geom_rect(data = level_spans, aes(xmin = xmin, xmax = xmax, ymin = 0.5, ymax = n_clusters + 0.5),
                  fill = NA, colour = "#87929D", linewidth = 0.25) +
        geom_point(data = points, aes(x, y, fill = fold_enrichment, size = cluster_mags_in_habitat),
                   shape = 21, colour = "#687683", stroke = 0.25) +
        geom_text(data = points, aes(x, y, label = significance, colour = star_colour),size = 2.6, vjust = 0.8) +
        geom_text(data = level_spans, aes(x = (xmin + xmax) / 2, y = n_clusters + 0.95, label = label),size = 3.7) +
        scale_x_continuous(breaks = columns$x, labels = child_labels,expand = expansion(add = 0.05), guide = guide_axis(angle = 90)) +
        scale_y_continuous(breaks = seq_len(n_clusters), labels = navy_cluster_order,limits = c(0.5, n_clusters + 1.2), expand = expansion()) +
        scale_colour_identity() +
        scale_fill_gradientn(
            name = "Fold enrichment", colours = navy_cols, values = navy_stops,
            transform = "log2", limits = c(1, fold_max), breaks = fold_breaks,
            guide = guide_colourbar(order = 1, direction = "vertical",
                barheight = grid::unit(30, "mm"), barwidth = grid::unit(6, "mm"))
        ) +
        scale_size_continuous(
            name = "MAGs number", limits = c(0, count_max), range = c(4.4, 9.1),
            breaks = c(1, 10, 50, 200, 800),
            guide = guide_legend(order = 2, direction = "vertical", ncol = 1, override.aes = list(fill = "#7892AA"))
        ) +
        coord_fixed(clip = "off") +
        labs(x = NULL, y = NULL) +
        theme_minimal(base_size = 11) +
        theme(
            axis.text.x = element_text(colour = "grey10", size = 8.5, lineheight = 0.8),
            axis.text.y = element_text(colour = "grey10", size = 8.5),
            panel.grid = element_blank(),
            plot.background = element_blank(),
            panel.background = element_blank(),
            legend.background = element_blank(),
            legend.key = element_blank(),
            legend.title = element_text(size = 9),
            legend.text = element_text(size = 8),
            legend.spacing.x = grid::unit(2, "mm"),
            legend.position = "right",
            legend.box = "horizontal",
            legend.box.just = "top",
            plot.margin = margin(8, 12, 8, 12)
        )

    add_parent_axis(p, columns)
}

ggsave(
    file.path(plot_dir, "SulfR_HT_ecosystem_category_type_enrichment.pdf"),
    plot_navy_bubble(c("ecosystem", "ecosystem_category", "ecosystem_type")),
    width = 9, height = 6, units = "in", bg = "transparent"
)
