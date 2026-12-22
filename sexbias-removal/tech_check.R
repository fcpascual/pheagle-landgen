library(readr); library(dplyr); library(tidyr); library(ggplot2)

sexpc <- "PC2"

qc <- read_tsv("hwe_perm_pa001_ps01/sample_qc.tsv", show_col_types = FALSE) %>% rename(IID = sample)
sexmap <- read_tsv("sex_pca/sexmap.tsv", col_names = c("IID", "sex01"), show_col_types = FALSE)
pc <- read_tsv("sex_pca/pass1.eigenvec", show_col_types = FALSE) %>% rename(IID = 1) %>% select(IID, PC1:PC4)

d <- qc %>% inner_join(sexmap, by = "IID") %>% inner_join(pc, by = "IID") %>%
  mutate(sex = ifelse(sex01 == 1, "M", "F"))
nrow(d)   # should match the number of birds in the PCA

metrics <- c("het_rate", "tstv", "n_singletons", "missing_rate", "avg_dp")
metrics <- metrics[sapply(metrics, function(m) !all(is.na(d[[m]])) && sd(d[[m]], na.rm = TRUE) > 0)]

# 1. does each metric differ by sex, and does it track the sex PC?
res <- bind_rows(lapply(metrics, function(m) {
  v <- d[[m]]
  data.frame(
    metric   = m,
    mean_F   = mean(v[d$sex == "F"], na.rm = TRUE),
    mean_M   = mean(v[d$sex == "M"], na.rm = TRUE),
    r_sex    = cor(v, d$sex01, use = "complete.obs"),
    p_sex    = wilcox.test(v ~ d$sex)$p.value,
    r_sexPC  = cor(v, d[[sexpc]], use = "complete.obs"),
    p_sexPC  = cor.test(v, d[[sexpc]], method = "spearman", exact = FALSE)$p.value
  )
})) %>% mutate(p_sex_BH = p.adjust(p_sex, "BH"), p_sexPC_BH = p.adjust(p_sexPC, "BH"))
print(res, digits = 3)

# 2. does sex still predict the PC after adjusting for each metric?
f0 <- lm(reformulate("sex01", sexpc), data = d)
cat("sex alone: p =", signif(summary(f0)$coef["sex01", 4], 3),
    " R2 =", round(summary(f0)$r.squared, 3), "\n")
adj <- bind_rows(lapply(metrics, function(m) {
  f <- lm(reformulate(c(m, "sex01"), sexpc), data = d)
  data.frame(metric = m, p_sex_adj = summary(f)$coef["sex01", 4],
             p_metric = summary(f)$coef[m, 4], R2 = summary(f)$r.squared)
}))
print(adj, digits = 3)

# joint model with all metrics at once
fj <- lm(reformulate(c(metrics, "sex01"), sexpc), data = d)
summary(fj)$coef["sex01", ]

# 3. boxplots by sex
d %>% select(IID, sex, all_of(metrics)) %>%
  pivot_longer(-c(IID, sex), names_to = "metric", values_to = "value") %>%
  ggplot(aes(sex, value, fill = sex)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) +
  geom_jitter(width = 0.15, size = 1.5) +
  facet_wrap(~metric, scales = "free_y") +
  scale_fill_manual(values = c(F = "#c0392b", M = "#2c6fbb")) +
  theme_bw(base_size = 10) + theme(legend.position = "none")

