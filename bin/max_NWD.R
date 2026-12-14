library(tidyverse)

setwd("/home/ket/Documents/Workspace/motif-quality/results/matrix_quality/BANP-I5/oligos_6nt_mkv3_m1/trimmed")

matrix_name <- "BANP-I5-oligos_6nt_mkv3_m1-trimmed"

nwd_dist <- read_table("mq_out_nwd_oligos_6nt_mkv3_m1oligos_6nt_mkv3_m1_compare-scores.tab", na = c("<NULL>"))

colnames(nwd_dist)<- c("p-value", "BiasAway_NWD", "Peaks_NWD")

nwd_dist |> pull(BiasAway_NWD) |> max(na.rm = TRUE)
nwd_dist |> pull(Peaks_NWD) |> max(na.rm = TRUE)

p_threshold <- 1e-2
nwd_dist |> filter(`p-value` <= p_threshold) |> pull(BiasAway_NWD) |> max(na.rm = TRUE)
nwd_dist |> filter(`p-value` <= p_threshold) |> pull(Peaks_NWD) |> max(na.rm = TRUE)

nwd_dist |> 
  pivot_longer(
    c(Peaks_NWD, BiasAway_NWD), names_to = "NWD_curve", values_to = "NWD"
    ) |> filter(!is.na(NWD)) |>
  ggplot(aes(x=`p-value`, y=NWD, color=NWD_curve))+
  scale_x_log10() +
  geom_line() +
  theme_minimal()
