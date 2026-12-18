# Partial Spearman correlation of covariate-adjusted residuals.
calc_partial_cor <- function(data, formula_x, formula_y, method = "spearman") {
  f_x <- as.formula(formula_x)
  f_y <- as.formula(formula_y)
  sub_data <- data %>%
    select(all_of(unique(c(all.vars(f_x), all.vars(f_y))))) %>%
    na.omit()

  test <- list(estimate = NA_real_, p.value = NA_real_)
  if (nrow(sub_data) >= 3) {
    test <- tryCatch({
      resid_x <- residuals(lm(f_x, data = sub_data))
      resid_y <- residuals(lm(f_y, data = sub_data))
      cor.test(resid_x, resid_y, method = method, exact = FALSE)
    }, error = function(e) {
      warning(conditionMessage(e))
      list(estimate = NA_real_, p.value = NA_real_)
    })
  }
  data.frame(
    estimate = as.numeric(test$estimate),
    p.value = as.numeric(test$p.value),
    n = nrow(sub_data),
    method = method
  )
}

get_cor_df <- function(df, met_list, group_col) {
  cor_raw <- map_dfr(names(met_list), function(src) {
    met_df <- met_list[[src]]
    y_mets <- colnames(met_df)[-1]
    df_met <- df %>%
      select(-any_of(y_mets)) %>%
      inner_join(met_df, by = "SampleID")
    map_dfr(y_mets, function(met) {
      f_x <- sprintf("`%s` ~ Age + Gender + BMI", met)
      f_y <- "log_abundance ~ Age + Gender + BMI"
      df_met %>%
        group_by(across(all_of(group_col))) %>%
        reframe({
          calc_partial_cor(
            data = pick(everything()),
            formula_x = f_x,
            formula_y = f_y,
            method = "spearman"
          )
        }) %>%
        ungroup() %>%
        mutate(Metabolite = met, Source = src)
    })
  })
  cor_raw %>%
    mutate(
      RowID = paste(Metabolite, Source, sep = "_"),
      ColID = .data[[group_col]]
    )
}
