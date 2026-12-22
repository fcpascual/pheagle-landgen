library(readr); library(dplyr); library(ggplot2); library(tidyr)

ps <- read_tsv("hwe_perm_pa001_ps01/perm_summary.tsv", show_col_types = FALSE) %>%
  filter(p_cut >= 1e-5, p_cut < 0.5) %>%
  mutate(arm = recode(arm, F = "Female-biased excess heterozygosity",
                      M = "Male-biased excess heterozygosity"))

# cutoff chosen by the script: most permissive p_cut with est_FDR <= 0.05
chosen <- read_tsv("hwe_perm_pa001_ps01/perm_summary.tsv", show_col_types = FALSE) %>%
  filter(n_observed > 0, est_FDR <= 0.05) %>%
  group_by(arm) %>% slice_max(p_cut, n = 1, with_ties = FALSE) %>% ungroup() %>%
  mutate(arm = recode(arm, F = "Female-biased excess heterozygosity",
                      M = "Male-biased excess heterozygosity"))

long <- ps %>%
  transmute(arm, p_cut, Observed = n_observed,
            `Shuffled labels (mean)` = pmax(null_mean, 0.1),
            `Shuffled labels (95th pct)` = pmax(null_p95, 0.1)) %>%
  pivot_longer(-c(arm, p_cut), names_to = "series", values_to = "n_sites")

ggplot(long, aes(-log10(p_cut), n_sites, colour = series, linetype = series)) +
  geom_line(linewidth = 0.9) + geom_point(size = 1.8) +
  geom_vline(data = chosen, aes(xintercept = -log10(p_cut)), linetype = "dotted", colour = "black") +
  facet_wrap(~arm) +
  scale_x_continuous(breaks = -log10(c(0.1, 0.01, 1e-3, 1e-4, 1e-5)),
                     labels = c("0.1", "0.01", "0.001", "1e-4", "1e-5")) +
  scale_y_log10(labels = scales::label_comma()) +
  scale_colour_manual(values = c("Observed" = "#c0392b", "Shuffled labels (mean)" = "grey30",
                                 "Shuffled labels (95th pct)" = "grey55")) +
  scale_linetype_manual(values = c("Observed" = "solid", "Shuffled labels (mean)" = "dashed",
                                   "Shuffled labels (95th pct)" = "dotted")) +
  labs(x = "P-value cutoff (stricter to the right)", y = "Sites passing cutoff (log scale)",
       colour = NULL, linetype = NULL) +
  theme_bw(base_size = 11) + theme(legend.position = "bottom")
ggsave("perm_observed_vs_null.png", width = 9, height = 4, dpi = 200)
