library(tidyverse)

# Metadata and measurements share one row per cohort sample.
load_cohort <- function(dir_data) {
  read.table(file.path(dir_data, "cohort_metadata.csv"),
    sep = ",", header = TRUE, check.names = FALSE)
}

load_metadata <- function(dir_data) {
  load_cohort(dir_data) %>%
    select(SampleID, Age, Gender, BMI, eGFR, Dialysis_frequency, Urea, Creatinine, group)
}

# Shared data loading utilities ------------------------------------------------

#' Load species abundance data (long format with metadata)
#'
#' @param dir_data Path to data directory
#' @param species_names Character vector of species to include
#' @return Long-format data frame with SampleID, species, abundance, log_abundance,
#'   and metadata columns (Age, BMI, Gender, group, etc.)
load_species_data <- function(dir_data = "data/", species_names) {
  species_tab <- read.table(
    paste0(dir_data, "species.csv"),
    sep = ",",
    header = TRUE
  ) %>%
    column_to_rownames("ID") %>%
    t() %>%
    as.data.frame() %>%
    rownames_to_column("SampleID")

  metadata_tab <- load_metadata(dir_data)

  species_tab %>%
    select(SampleID, all_of(species_names)) %>%
    left_join(metadata_tab, by = "SampleID") %>%
    pivot_longer(
      cols = all_of(species_names),
      names_to = "species",
      values_to = "abundance"
    ) %>%
    mutate(
      Age = as.numeric(Age),
      BMI = as.numeric(BMI),
      Gender = as.factor(Gender),
      log_abundance = log10(abundance + min(abundance[abundance > 0]) / 2)
    )
}

#' Load UniRef functional abundance data (long format with metadata)
#'
#' @param dir_data Path to data directory
#' @param gene_ids Character vector of gene IDs to include
#' @return Long-format data frame with SampleID, GeneID, abundance, log_abundance,
#'   and metadata columns
load_uniref_data <- function(dir_data = "data/", gene_ids) {
  abundance <- read.table(
    paste0(dir_data, "uniref_abundance.tsv"),
    header = TRUE,
    sep = "\t",
    stringsAsFactors = FALSE
  )
  metadata <- load_metadata(dir_data)
  mapping <- read.table(
    paste0(dir_data, "clusters_function_idmapping.txt"),
    sep = "\t",
    header = TRUE,
    stringsAsFactors = FALSE
  )

  abundance %>%
    filter(grepl("^UniRef90_[A-Z0-9]+$", UniRef_ID)) %>%
    inner_join(mapping, by = "UniRef_ID") %>%
    select(-UniRef_ID) %>%
    group_by(GeneID) %>%
    summarise(across(everything(), \(x) sum(x, na.rm = TRUE))) %>%
    column_to_rownames("GeneID") %>%
    t() %>%
    as.data.frame() %>%
    rownames_to_column("SampleID") %>%
    left_join(metadata, by = "SampleID") %>%
    pivot_longer(
      cols = all_of(gene_ids),
      names_to = "GeneID",
      values_to = "abundance"
    ) %>%
    group_by(GeneID) %>%
    filter(sum(abundance, na.rm = TRUE) > 0) %>%
    ungroup() %>%
    mutate(
      log_abundance = log10(
        abundance + min(abundance[abundance > 0], na.rm = TRUE) / 2
      )
    )
}

#' Load metabolite data as a named list
#'
#' @param dir_data Path to data directory
#' @return Named list with elements Clinical, Serum, Feces (each a data frame)
load_metabolite_list <- function(dir_data = "data/") {
  cohort <- load_cohort(dir_data)
  list(
    Clinical = select(cohort, SampleID, eGFR, Urea, Creatinine),
    Serum = select(cohort, SampleID, `Indoxyl sulfate`, Tryptophan, Tyrosine, `p-Cresol sulfate`),
    Feces = select(cohort, SampleID, Indole, `p-Cresol`)
  )
}
