group_p_value <- function(data) {
  fit <- lm(abundance ~ group + Age + Gender + BMI, data = data)
  drop1(fit, scope = ~ group, test = "F")["group", "Pr(>F)"]
}

format_p_label <- function(p) {
  ifelse(is.na(p), "", formatC(p, digits = 3, format = "g", flag = "#"))
}
