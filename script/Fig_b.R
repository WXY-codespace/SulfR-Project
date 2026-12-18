# Fig_b.R — Species-metabolite partial Spearman correlation heatmap
source("script/utils/load_data.R")
source("script/utils/calc_cor.R")

# 1. Setup
library(pheatmap)
dir_data <- "data/"
dir_plot <- "plot/"
SPECIES <- c("Escherichia_coli", "Bilophila_wadsworthia")

# 2. Load data
df <- load_species_data(dir_data, SPECIES)
met_list <- load_metabolite_list(dir_data)

# 3. Correlation analysis
cor_all <- get_cor_df(df, met_list, "species")

source("script/utils/plot_correlation.R")
plot_correlation(cor_all, SPECIES, paste0(dir_plot, "Figure b.pdf"))
