plot_correlation <- function(cor_all, ids, filename) {
  # Add dummy metabolites (force-include metabolites not present in a source)
  dummy_mets <- expand_grid(
    Metabolite = c("p-Cresol sulfate", "Indoxyl sulfate"),
    Source = "Feces"
  ) %>%
    expand_grid(ColID = ids) %>%
    mutate(
      estimate = 0, p.value = 1,
      RowID = paste(Metabolite, Source, sep = "_")
    )

  cor_all <- cor_all %>%
    filter(!RowID %in% dummy_mets$RowID) %>%
    bind_rows(dummy_mets) %>%
    mutate(Source = factor(Source, levels = c("Clinical", "Serum", "Feces"))) %>%
    arrange(Source, RowID)

  # 4. Build matrices
  mat_est <- cor_all %>%
    select(RowID, ColID, estimate) %>%
    pivot_wider(names_from = ColID, values_from = estimate) %>%
    column_to_rownames("RowID") %>%
    as.matrix()

  mat_p <- cor_all %>%
    select(RowID, ColID, p.value) %>%
    pivot_wider(names_from = ColID, values_from = p.value) %>%
    column_to_rownames("RowID") %>%
    as.matrix()

  mat_sig <- matrix("", nrow = nrow(mat_p), ncol = ncol(mat_p))
  mat_sig[!is.na(mat_p) & mat_p < 0.05]  <- "*"
  mat_sig[!is.na(mat_p) & mat_p < 0.01]  <- "**"
  mat_sig[!is.na(mat_p) & mat_p < 0.001] <- "***"
  dimnames(mat_sig) <- dimnames(mat_p)

  # Column order
  col_order <- intersect(ids, colnames(mat_est))
  mat_est <- mat_est[, col_order, drop = FALSE]
  mat_sig <- mat_sig[, col_order, drop = FALSE]

  # 5. Annotations
  ann_row <- cor_all %>%
    select(RowID, Source) %>%
    distinct() %>%
    column_to_rownames("RowID")

  labels_row <- cor_all %>%
    select(RowID, Metabolite) %>%
    distinct() %>%
    pull(Metabolite, name = RowID)
  labels_row <- labels_row[rownames(mat_est)]

  labels_col <- ids
  names(labels_col) <- ids
  labels_col <- labels_col[colnames(mat_est)]

  # 6. Heatmap
  max_val <- max(abs(mat_est), na.rm = TRUE)
  my_breaks <- seq(-max_val, max_val, length.out = 100)
  gaps_row_vec <- cumsum(table(ann_row$Source))[-length(table(ann_row$Source))]

  pheatmap(
    mat_est,
    display_numbers = mat_sig,
    cluster_cols = FALSE,
    cluster_rows = FALSE,
    annotation_row = ann_row,
    annotation_colors = list(
      Source = c(Clinical = "#5B4051", Serum = "#4B87B7", Feces = "#B24E40")
    ),
    labels_row = labels_row,
    labels_col = labels_col,
    color = colorRampPalette(c("#313695", "white", "#a50026"))(100),
    breaks = my_breaks,
    gaps_row = gaps_row_vec,
    main = "Partial Spearman's r",
    filename = filename,
    cellwidth = 20, cellheight = 20,
    width = 5, height = 5,
    angle_col = 45
  )
}
