library(tidyverse)

setwd("/home/ket/Documents/Workspace/motif-quality/results/matrix_quality/BANP-I5/oligos_6nt_mkv3_m1/trimmed")

calc_discrete_auc <- function(x, y){
  ord <- order(x)
  x <- x[ord]
  y <- y[ord]
  
  sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2)
}

matrix_name <- "BANP-I5-oligos_6nt_mkv3_m1-trimmed"

dec_dist <- read_table("mq_out_score_distrib_compa.tab", na = c("<NULL>"))

colnames(dec_dist) = c("Ws", "theor", "cv_matrix", "matrix", "peaks", "peaks_10perm", "biasAway", "biasAway_10perm")

fpr_min = 1e-12

overfitting_summary <- dec_dist |> mutate(
  log_fpr = log10(pmax(theor, fpr_min, na.rm = TRUE)),
  matrix_clean = replace_na(matrix, 0),
  cv_clean = replace_na(cv_matrix, 0)
) |>
  group_by(log_fpr) |>
  summarise(
    matrix_clean = max(matrix_clean),
    cv_clean = max(cv_clean),
    .groups = "drop"
  ) |>
  summarise(
    auc_matrix = calc_discrete_auc(log_fpr, matrix_clean),
    auc_cv = calc_discrete_auc(log_fpr, cv_clean),
    overfitting_delta_auc = auc_matrix - auc_cv
  ) |>
  mutate(
    average_fold_change = 10^(overfitting_delta_auc)
  )

dec_dist |> pivot_longer(cols = c(matrix, cv_matrix), names_to = "curve", values_to= "dCDF") |>
  ggplot(aes(x=theor, y=dCDF, color=curve)) +
  geom_line(na.rm = TRUE) +
  scale_x_log10() +
  labs(
    title = "BANP-I5-oligos_6nt_mkv3_m1-trimmed",
    x = "Log10 theoretical FPR (P-value)",
    y = "Sensitivity (CDF)",
    color = "Distribution"
  ) +
  theme_minimal()
