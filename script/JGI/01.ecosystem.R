library(tidyverse)
library(patchwork)

source("script/utils/load_jgi.R")
data_dir <- "data/JGI/"

plot_dir <- file.path("plot/JGI/01.taxonomy/")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

result_dir <- file.path("result/JGI/01.taxonomy/")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

cluster_levels <- c("SulfR-H", "SulfR-T")

taxonomy <- read.table(paste0(data_dir, "SulfR_HT_taxonomy.tsv"),
    sep = "\t", header = TRUE, stringsAsFactors = FALSE) %>%
    filter(bin_quality %in% c("HQ", "MQ")) %>%
    select(mag_id, domain, phylum, class, order, family, genus, species) %>%
    distinct()

positive_hits <- load_positive_hits(data_dir) %>%
    rename(mag_id = MAG_ID) %>%
    semi_join(taxonomy, by = "mag_id")

pos <- positive_hits %>%
    distinct(mag_id, cluster) %>%
    mutate(metagenome_id = sub("_.*$", "", mag_id))

metadata <- load_ecology(data_dir)

mag <- pos %>%
    left_join(taxonomy, by = "mag_id", relationship = "many-to-one") %>%
    left_join(metadata, by = "metagenome_id", relationship = "many-to-one")

taxonomy_levels <- c(
    domain = "Domain", phylum = "Phylum", class = "Class", order = "Order",
    family = "Family", genus = "Genus", species = "Species"
)
ecosystem_levels <- c(
    ecosystem = "Ecosystem", ecosystem_category = "Category",
    ecosystem_type = "Type", ecosystem_subtype = "Subtype",
    specific_ecosystem = "Specific ecosystem"
)

mag_df <- mag %>%
    select(mag_id, cluster, metagenome_id, all_of(names(c(ecosystem_levels, taxonomy_levels)))) %>%
    mutate(
        cluster = factor(cluster, levels = cluster_levels),
        across(all_of(names(ecosystem_levels)), ~ {
            label <- str_trim(.x)
            if_else(is.na(label) | str_to_lower(label) %in%
                c("", "missing", "unknown", "none", "na", "n/a"), "missing", label)
        })
    ) %>%
    distinct()

cluster_counts <- mag_df %>%
    count(cluster, name = "n_mags")

stopifnot(
    !anyDuplicated(mag_df[c("mag_id", "cluster")]),
    all(cluster_counts$n_mags > 0),
    nrow(cluster_counts) == length(cluster_levels)
)

# Each cluster retains its ten most abundant named ecosystem categories.
ecosystem_pie <- mag_df %>%
    count(cluster, category = ecosystem_category, name = "n_mags") %>%
    group_by(cluster) %>%
    arrange(desc(n_mags), category, .by_group = TRUE) %>%
    mutate(
        eligible = str_to_lower(category) != "missing",
        category = if_else(eligible & cumsum(eligible) <= 10, category, "Others")
    ) %>%
    group_by(cluster, category) %>%
    summarise(n_mags = sum(n_mags), .groups = "drop") %>%
    group_by(cluster) %>%
    mutate(total_mags = sum(n_mags), prop = n_mags / total_mags) %>%
    arrange(category == "Others", desc(n_mags), category, .by_group = TRUE) %>%
    ungroup()

other_cols <- c(
    "#71C4C6", "#AE5D9D", "#36A735", "#009CCE", "#ECE43A",
    "#365D9D", "#8B8A35", "#C5B5DF", "#7AA758", "#82AEDA",
    "#1C3855", "#D7D086", "#8D729E", "#518B7B", "#4D3C6C",
    "#A9D9E3", "#69864A", "#AB8E3E", "#646790", "#6C9FA5"
)
categories <- ecosystem_pie %>%
    filter(category != "Others") %>%
    count(category, wt = n_mags, name = "n_mags") %>%
    arrange(desc(n_mags), category) %>%
    pull(category)
cols <- c(set_names(head(other_cols, length(categories)), categories),
    Others = "#D0D0D0")

plot_pie <- function(data, cols, title) {
    data <- data %>%
        arrange(category == "Others", desc(n_mags), category) %>%
        mutate(category = factor(category, levels = category))
    category_labels <- paste0(
        data$category, " (", scales::percent(data$prop, accuracy = 0.1), ")"
    )

    ggplot(data, aes(x = "", y = prop, fill = category)) +
        geom_col(width = 1, colour = "white", linewidth = 0.3,
            position = position_stack(reverse = TRUE)) +
        coord_polar("y", start = 0) +
        scale_fill_manual(values = cols, breaks = data$category, labels = category_labels) +
        labs(title = title, fill = "Ecosystem category") +
        theme_void(base_size = 10) +
        theme(
            plot.title = element_text(face = "bold", hjust = 0.5),
            legend.text = element_text(size = 9),
            legend.key.height = grid::unit(0.32, "cm"),
            legend.key.width = grid::unit(0.4, "cm"),
            legend.spacing.y = grid::unit(0, "cm"),
            legend.position = "right",
            legend.justification.right = c(0, 0.5)
        )
}

ecosystem_panels <- map(cluster_levels, ~ plot_pie(
    filter(ecosystem_pie, cluster == .x), cols, .x
))
ecosystem_plot <- wrap_plots(ecosystem_panels, ncol = 1, guides = "keep")
ggsave(file.path(plot_dir, "SulfR_HT_ecosystem_pie.pdf"),
    ecosystem_plot, width = 5, height = 5, bg = "white")

hit_annotations <- positive_hits %>%
    distinct(mag_id, cluster, Gene_ID, query_id, site_1_expected, site_2_expected) %>%
    arrange(Gene_ID, query_id) %>%
    summarise(
        Gene_ID = paste(Gene_ID, collapse = "; "),
        conserved_sites = paste(
            paste0(query_id, ": ", site_1_expected, ", ", site_2_expected),
            collapse = "; "
        ),
        .by = c(mag_id, cluster)
    )

mag_df %>%
    left_join(hit_annotations, by = c("mag_id", "cluster"), relationship = "one-to-one") %>%
    left_join(select(metadata, metagenome_id, latitude, longitude),
        by = "metagenome_id", relationship = "many-to-one") %>%
    relocate(Gene_ID, conserved_sites, .after = cluster) %>%
    relocate(latitude, longitude, .after = metagenome_id) %>%
    arrange(cluster, mag_id) %>%
    write_tsv(file.path(result_dir, "SulfR_HT_positive_mag_annotations.tsv"))
