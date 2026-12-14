library(tidyverse)

setwd("/home/ket/Documents/Workspace/motif-quality/results/matrix_quality/BANP-I5/oligos_6nt_mkv3_m1/trimmed")

dec_dist <- read_table("mq_out_score_distrib_compa.tab", na = c("<NULL>"))

calc_discrete_auc <- function(x, y){
  ord <- order(x)
  x <- x[ord]
  y <- y[ord]
  
  sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2)
}

matrix_name <- "BANP-I5-oligos_6nt_mkv3_m1-trimmed"

colnames(dec_dist) = c("Ws", "theor", "cv_matrix", "matrix", "peaks", "peaks_10perm", "biasAway", "biasAway_10perm")

dec_dist |> select(Ws, biasAway, peaks) |>
  pivot_longer(cols = -c(Ws), names_to = "Distribution", values_to = "dCDF")|>
  ggplot(aes(x=Ws, y=dCDF, color=Distribution)) +
    scale_y_log10() +
    geom_line(na.rm = TRUE) +
    theme_minimal()

dcdf_min <- min(c(dec_dist$peaks, dec_dist$biasAway), na.rm = TRUE)
auc_ws_results <- dec_dist |>
  filter(!is.na(Ws), !is.na(peaks), peaks > 0, !is.na(biasAway), biasAway > 0)|>
  mutate(
    log_peaks = log10(pmax(replace_na(peaks, 0))),
    log_biasaway = log10(pmax(replace_na(biasAway, 0)))
  ) |>
  summarise(
    ws_span = max(Ws) - min(Ws),
    delta_auc = 
      calc_discrete_auc(Ws, log_peaks) - calc_discrete_auc(Ws, log_biasaway),
    mean_log10_shift = delta_auc / ws_span,
    mean_fold_enrichment = 10^mean_log10_shift
  )

print(auc_ws_results)
  