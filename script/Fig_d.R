# Fig_d.R — Gene-metabolite partial Spearman correlation heatmap
source("script/utils/load_data.R")
source("script/utils/calc_cor.R")

# 1. Setup
library(pheatmap)
dir_data <- "data/"
dir_plot <- "plot/"
GENES <- c("AssT", "SulfR_H")

# 2. Load data
df <- load_uniref_data(dir_data, GENES)
met_list <- load_metabolite_list(dir_data)

# 3. Correlation analysis
cor_all <- get_cor_df(df, met_list, "GeneID")

source("script/utils/plot_correlation.R")
plot_correlation(cor_all, GENES, paste0(dir_plot, "Figure d.pdf"))
