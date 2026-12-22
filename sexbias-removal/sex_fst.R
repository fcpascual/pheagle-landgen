library(ggplot2)
library(dplyr)
library(readr)

setwd("sex_fst")
obs <- read_tsv("wild_perm_filtered_pa001_ps01/obs_win100000.windowed.weir.fst") %>%
  mutate(MID = (BIN_START + BIN_END) / 2)

perm_files <- list.files("perm", pattern = "windowed.weir.fst$", full.names = TRUE)
perm <- bind_rows(lapply(perm_files, read_tsv, show_col_types = FALSE), .id = "perm")

# family-wise threshold: 95th percentile of the max window Fst per permutation
max_per_perm <- perm %>% group_by(perm) %>% summarise(mx = max(WEIGHTED_FST, na.rm = TRUE))
thr_fw  <- quantile(max_per_perm$mx, 0.95)
# per-window threshold: 99.9th percentile of all permuted windows
thr_win <- quantile(perm$WEIGHTED_FST, 0.999, na.rm = TRUE)

obs <- obs %>% mutate(flag = WEIGHTED_FST > thr_fw)

ggplot(obs, aes(MID / 1e6, WEIGHTED_FST, colour = flag)) +
  geom_point(size = 0.6) +
  geom_hline(yintercept = thr_fw,  linetype = "solid",  colour = "black") +
  geom_hline(yintercept = thr_win, linetype = "dashed", colour = "black") +
  facet_wrap(~CHROM, scales = "free_x", ncol = 4) +
  scale_colour_manual(values = c("grey40", "#c0392b")) +
  labs(x = "Position (Mb)", y = "Windowed Fst (M vs F)") +
  theme_bw(base_size = 9) + theme(legend.position = "none")

# per-chromosome summary vs permuted background
obs %>% group_by(CHROM) %>%
  summarise(mean_Fst = mean(WEIGHTED_FST, na.rm = TRUE),
            n_flag = sum(flag, na.rm = TRUE), n_win = n()) %>%
  arrange(desc(mean_Fst))

# BED of flagged windows for exclusion (BIN_START is 1-based in vcftools)
write_tsv(obs %>% filter(flag) %>% transmute(CHROM, start = BIN_START - 1, end = BIN_END),
          "flagged_windows.bed", col_names = FALSE)

chroms <- unique(obs$CHROM)

pdf("wild_perm_filtered_pa001_ps01/sex_fst_per_chromosome.pdf", width = 10, height = 4)
for (chr in chroms) {
  d <- obs %>% filter(CHROM == chr)
  p <- ggplot(d, aes(MID / 1e6, WEIGHTED_FST, colour = flag)) +
    geom_point(size = 0.8) +
    geom_hline(yintercept = thr_fw,  linetype = "solid",  colour = "black") +
    geom_hline(yintercept = thr_win, linetype = "dashed", colour = "black") +
    scale_colour_manual(values = c("FALSE" = "grey40", "TRUE" = "#c0392b")) +
    labs(title = chr, x = "Position (Mb)", y = "Windowed Fst (M vs F)") +
    theme_bw(base_size = 11) + theme(legend.position = "none")
  print(p)   # print() is required inside a loop
}
dev.off()



#---check---#
# fraction of observed windows above the per-window threshold (null expectation = 0.001)
mean(obs$WEIGHTED_FST > thr_win, na.rm = TRUE)

# genome-wide shift: observed vs permuted mean window Fst
mean(obs$WEIGHTED_FST, na.rm = TRUE)
perm %>% group_by(perm) %>% summarise(m = mean(WEIGHTED_FST, na.rm = TRUE)) %>%
  summarise(null_mean = mean(m), null_hi = quantile(m, 0.975))

# is the excess concentrated on some chromosomes?
obs_chr  <- obs  %>% group_by(CHROM) %>% summarise(obs_mean = mean(WEIGHTED_FST, na.rm = TRUE),
                                                   frac_above = mean(WEIGHTED_FST > thr_win, na.rm = TRUE))
perm_chr <- perm %>% group_by(CHROM) %>% summarise(null_mean = mean(WEIGHTED_FST, na.rm = TRUE))
left_join(obs_chr, perm_chr, by = "CHROM") %>% mutate(excess = obs_mean - null_mean) %>% arrange(desc(excess))


# one value per permutation, compared with the single observed value
perm_stats <- perm %>% group_by(perm) %>%
  summarise(mean_fst = mean(WEIGHTED_FST, na.rm = TRUE),
            frac_above = mean(WEIGHTED_FST > thr_win, na.rm = TRUE))

obs_mean <- mean(obs$WEIGHTED_FST, na.rm = TRUE)
obs_frac <- mean(obs$WEIGHTED_FST > thr_win, na.rm = TRUE)

# empirical p-values (one-sided)
(1 + sum(perm_stats$mean_fst  >= obs_mean)) / (1 + nrow(perm_stats))
(1 + sum(perm_stats$frac_above >= obs_frac)) / (1 + nrow(perm_stats))

# how heavy is the null tail?
quantile(perm_stats$mean_fst, c(0.5, 0.9, 0.95, 0.99))

obs %>% group_by(CHROM) %>%
  summarise(n_win = n(), obs_mean = mean(WEIGHTED_FST, na.rm = TRUE),
            frac_above = mean(WEIGHTED_FST > thr_win, na.rm = TRUE)) %>%
  arrange(desc(frac_above))










library(readr); library(dplyr); library(ggplot2)

setwd("sex_fst")   # folder with obs_win100000.windowed.weir.fst and perm/

obs <- read_tsv("wild_perm_filtered_pa001_ps01/obs_win100000.windowed.weir.fst", show_col_types = FALSE) %>%
  filter(!is.na(WEIGHTED_FST)) %>%
  mutate(MID = (BIN_START + BIN_END) / 2)

# chromosome order: sorted by name (edit chrom_order if you want another order)
chrom_order <- sort(unique(obs$CHROM))

chr_info <- obs %>%
  group_by(CHROM) %>% summarise(len = max(BIN_END), .groups = "drop") %>%
  mutate(CHROM = factor(CHROM, levels = chrom_order)) %>% arrange(CHROM) %>%
  mutate(offset = cumsum(lag(len, default = 0)),
         idx    = row_number(),
         colour = ifelse(idx %% 2 == 1, "gray40", "#08306b"),
         centre = offset + len / 2)

d <- obs %>%
  mutate(CHROM = factor(CHROM, levels = chrom_order)) %>%
  left_join(chr_info %>% select(CHROM, offset, colour), by = "CHROM") %>%
  mutate(x = MID + offset)

p <- ggplot(d, aes(x / 1e6, WEIGHTED_FST, colour = colour)) +
  geom_point(size = 0.5, alpha = 0.8) +
  scale_colour_identity() +
  scale_x_continuous(breaks = chr_info$centre / 1e6, labels = chr_info$idx, expand = c(0.01, 0)) +
  labs(x = "Chromosome (contigs in sorted order)", y = "Windowed Fst (female vs male)") +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(size = 7))

# optional: permutation thresholds, if the permutation outputs are present
perm_files <- list.files("perm", pattern = "windowed.weir.fst$", full.names = TRUE)
if (length(perm_files) > 0) {
  perm <- bind_rows(lapply(perm_files, read_tsv, show_col_types = FALSE), .id = "perm")
  thr_fw  <- quantile(perm %>% group_by(perm) %>% summarise(mx = max(WEIGHTED_FST, na.rm = TRUE)) %>% pull(mx), 0.95)
  thr_win <- quantile(perm$WEIGHTED_FST, 0.999, na.rm = TRUE)
  p <- p +
    geom_hline(yintercept = thr_fw,  linetype = "solid",  colour = "red") +
    geom_hline(yintercept = thr_win, linetype = "dashed", colour = "red")
}

print(p)
ggsave("sex_fst_genome.png", p, width = 12, height = 4, dpi = 300)
ggsave("sex_fst_genome.pdf", p, width = 12, height = 4)