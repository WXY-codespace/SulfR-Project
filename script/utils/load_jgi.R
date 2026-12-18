# Shared JGI inputs and SulfR cluster definitions.
load_mag_screening <- function(data_dir) {
    readr::read_tsv(file.path(data_dir, "mag_screening.tsv"),
        col_types = readr::cols(.default = readr::col_character()))
}

load_positive_hits <- function(data_dir) {
    readr::read_tsv(file.path(data_dir, "SulfR_HT_conservation.tsv"),
        col_types = readr::cols(.default = readr::col_character())) %>%
        filter(conservation_status == "positive",
            query_id %in% c("DoSulfRHa_G7WBX8", "DoSulfRHb_G7WBX7", "BwSulfRT_E5Y1P1")) %>%
        mutate(cluster = if_else(query_id == "BwSulfRT_E5Y1P1", "SulfR-T", "SulfR-H"))
}

load_ecology <- function(data_dir) {
    read.table(file.path(data_dir, "metagenome_ecology.tsv"),
        header = TRUE, sep = "\t", quote = "", comment.char = "",
        stringsAsFactors = FALSE, check.names = FALSE,
        colClasses = c(metagenome_id = "character"))
}
