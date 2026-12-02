# Manhattan + QQ plots for GEMMA results (interactive)

setwd("/work/hs325/csgs2026")
library(tidyverse)
library(data.table)
library(ggrepel)

p_col <- "p_wald"
suggestive <- 1e-5 # cutoff below genome-wide Bonferroni
n_label <- 50 # max number of top SNPs labeled per run
hit_col <- "#B870A0FF" 

# to replace MAF05 with MAF01 results or vice versa
# cf gwas_out/m<a>f05 and replace with gwas_ou<t>

################################################################################
# STATUS - SELECTED pooled
################################################################################

col_dark_status_selected  <- "#2C5F8A"
col_light_status_selected <- "#8DB3D6"

gwas_status_selected <- fread("gwas_out/gemma/selected_status.assoc.txt") %>%
  as_tibble() %>%
  transmute(chr = as.integer(chr), rs, ps, af, beta, se, p = .data[[p_col]]) %>%
  filter(!is.na(p), !is.na(chr))

axis_status_selected <- gwas_status_selected %>%
  group_by(chr) %>%
  summarise(chr_len = max(ps), .groups = "drop") %>%
  arrange(chr) %>%
  mutate(offset = lag(cumsum(as.numeric(chr_len)), default = 0),
         center = offset + chr_len / 2)

gwas_status_selected <- gwas_status_selected %>%
  left_join(axis_status_selected, by = "chr") %>%
  mutate(pos_cum = ps + offset, logp = -log10(p))

stats_status_selected <- tibble(
  n_snps = nrow(gwas_status_selected),
  bonf   = 0.05 / nrow(gwas_status_selected),
  lambda = median(qchisq(gwas_status_selected$p, df = 1, lower.tail = FALSE)) / qchisq(0.5, df = 1),
  n_bonf = sum(gwas_status_selected$p < 0.05 / nrow(gwas_status_selected)),
  n_sugg = sum(gwas_status_selected$p < suggestive)
)
stats_status_selected

top_status_selected  <- gwas_status_selected %>% filter(p < suggestive) %>% slice_min(p, n = n_label, with_ties = FALSE)
ymax_status_selected <- max(c(gwas_status_selected$logp, -log10(stats_status_selected$bonf))) * 1.08

status_selected_man <- ggplot(gwas_status_selected, aes(pos_cum, logp, colour = factor(chr %% 2))) +
  geom_point(size = 0.6, alpha = 0.8) +
  geom_hline(yintercept = -log10(stats_status_selected$bonf), colour = hit_col, linewidth = 0.4) +
  geom_hline(yintercept = -log10(suggestive), colour = "grey50", linetype = "dashed", linewidth = 0.4) +
  geom_point(data = top_status_selected, colour = hit_col, size = 1.2) +
  geom_text_repel(data = top_status_selected, aes(label = rs), colour = "black", size = 2.5,
                  max.overlaps = Inf, min.segment.length = 0) +
  scale_colour_manual(values = c("0" = col_dark_status_selected, "1" = col_light_status_selected), guide = "none") +
  scale_x_continuous(breaks = axis_status_selected$center, labels = axis_status_selected$chr, expand = c(0.01, 0)) +
  scale_y_continuous(limits = c(0, ymax_status_selected), expand = c(0, 0)) +
  labs(x = "Chromosome", y = expression(-log[10](italic(p)))) +
  theme_classic(base_size = 12) +
  theme(panel.grid.major.y = element_line(colour = "grey92"))
status_selected_man

status_selected_qq <- tibble(obs = sort(gwas_status_selected$logp, decreasing = TRUE),
                             exp = -log10(ppoints(nrow(gwas_status_selected)))) %>%
  ggplot(aes(exp, obs)) +
  geom_abline(slope = 1, intercept = 0, colour = hit_col, linewidth = 0.4) +
  geom_point(size = 0.6, colour = col_dark_status_selected) +
  labs(x = expression(Expected ~ -log[10](italic(p))),
       y = expression(Observed ~ -log[10](italic(p)))) +
  theme_classic(base_size = 11)
status_selected_qq

status_selected_top <- gwas_status_selected %>% arrange(p) %>% slice_head(n = 20) %>% select(rs, chr, ps, af, beta, se, p)
status_selected_top

################################################################################
# STATUS - WILD pooled
################################################################################

col_dark_status_wild  <- "#1E7F6E"
col_light_status_wild <- "#7CC6B6"

gwas_status_wild <- fread("gwas_out/gemma/wild_status.assoc.txt") %>%
  as_tibble() %>%
  transmute(chr = as.integer(chr), rs, ps, af, beta, se, p = .data[[p_col]]) %>%
  filter(!is.na(p), !is.na(chr))

axis_status_wild <- gwas_status_wild %>%
  group_by(chr) %>%
  summarise(chr_len = max(ps), .groups = "drop") %>%
  arrange(chr) %>%
  mutate(offset = lag(cumsum(as.numeric(chr_len)), default = 0),
         center = offset + chr_len / 2)

gwas_status_wild <- gwas_status_wild %>%
  left_join(axis_status_wild, by = "chr") %>%
  mutate(pos_cum = ps + offset, logp = -log10(p))

stats_status_wild <- tibble(
  n_snps = nrow(gwas_status_wild),
  bonf   = 0.05 / nrow(gwas_status_wild),
  lambda = median(qchisq(gwas_status_wild$p, df = 1, lower.tail = FALSE)) / qchisq(0.5, df = 1),
  n_bonf = sum(gwas_status_wild$p < 0.05 / nrow(gwas_status_wild)),
  n_sugg = sum(gwas_status_wild$p < suggestive)
)
stats_status_wild

top_status_wild  <- gwas_status_wild %>% filter(p < suggestive) %>% slice_min(p, n = n_label, with_ties = FALSE)
ymax_status_wild <- max(c(gwas_status_wild$logp, -log10(stats_status_wild$bonf))) * 1.08

status_wild_man <- ggplot(gwas_status_wild, aes(pos_cum, logp, colour = factor(chr %% 2))) +
  geom_point(size = 0.6, alpha = 0.8) +
  geom_hline(yintercept = -log10(stats_status_wild$bonf), colour = hit_col, linewidth = 0.4) +
  geom_hline(yintercept = -log10(suggestive), colour = "grey50", linetype = "dashed", linewidth = 0.4) +
  geom_point(data = top_status_wild, colour = hit_col, size = 1.2) +
  geom_text_repel(data = top_status_wild, aes(label = rs), colour = "black", size = 2.5,
                  max.overlaps = Inf, min.segment.length = 0) +
  scale_colour_manual(values = c("0" = col_dark_status_wild, "1" = col_light_status_wild), guide = "none") +
  scale_x_continuous(breaks = axis_status_wild$center, labels = axis_status_wild$chr, expand = c(0.01, 0)) +
  scale_y_continuous(limits = c(0, ymax_status_wild), expand = c(0, 0)) +
  labs(x = "Chromosome", y = expression(-log[10](italic(p)))) +
  theme_classic(base_size = 12) +
  theme(panel.grid.major.y = element_line(colour = "grey92"))
status_wild_man

status_wild_qq <- tibble(obs = sort(gwas_status_wild$logp, decreasing = TRUE),
                         exp = -log10(ppoints(nrow(gwas_status_wild)))) %>%
  ggplot(aes(exp, obs)) +
  geom_abline(slope = 1, intercept = 0, colour = hit_col, linewidth = 0.4) +
  geom_point(size = 0.6, colour = col_dark_status_wild) +
  labs(x = expression(Expected ~ -log[10](italic(p))),
       y = expression(Observed ~ -log[10](italic(p)))) +
  theme_classic(base_size = 11)
status_wild_qq

status_wild_top <- gwas_status_wild %>% arrange(p) %>% slice_head(n = 20) %>% select(rs, chr, ps, af, beta, se, p)
status_wild_top

################################################################################
# STATUS - 22N9 only
################################################################################

col_dark_status_n9  <- "#5B3F8C"
col_light_status_n9 <- "#AE9AD3"

gwas_status_n9 <- fread("gwas_out/n9_only/22N9_status.assoc.txt") %>%
  as_tibble() %>%
  transmute(chr = as.integer(chr), rs, ps, af, beta, se, p = .data[[p_col]]) %>%
  filter(!is.na(p), !is.na(chr))

axis_status_n9 <- gwas_status_n9 %>%
  group_by(chr) %>%
  summarise(chr_len = max(ps), .groups = "drop") %>%
  arrange(chr) %>%
  mutate(offset = lag(cumsum(as.numeric(chr_len)), default = 0),
         center = offset + chr_len / 2)

gwas_status_n9 <- gwas_status_n9 %>%
  left_join(axis_status_n9, by = "chr") %>%
  mutate(pos_cum = ps + offset, logp = -log10(p))

stats_status_n9 <- tibble(
  n_snps = nrow(gwas_status_n9),
  bonf   = 0.05 / nrow(gwas_status_n9),
  lambda = median(qchisq(gwas_status_n9$p, df = 1, lower.tail = FALSE)) / qchisq(0.5, df = 1),
  n_bonf = sum(gwas_status_n9$p < 0.05 / nrow(gwas_status_n9)),
  n_sugg = sum(gwas_status_n9$p < suggestive)
)
stats_status_n9

top_status_n9  <- gwas_status_n9 %>% filter(p < suggestive) %>% slice_min(p, n = n_label, with_ties = FALSE)
ymax_status_n9 <- max(c(gwas_status_n9$logp, -log10(stats_status_n9$bonf))) * 1.08

status_n9_man <- ggplot(gwas_status_n9, aes(pos_cum, logp, colour = factor(chr %% 2))) +
  geom_point(size = 0.6, alpha = 0.8) +
  geom_hline(yintercept = -log10(stats_status_n9$bonf), colour = hit_col, linewidth = 0.4) +
  geom_hline(yintercept = -log10(suggestive), colour = "grey50", linetype = "dashed", linewidth = 0.4) +
  geom_point(data = top_status_n9, colour = hit_col, size = 1.2) +
  geom_text_repel(data = top_status_n9, aes(label = rs), colour = "black", size = 2.5,
                  max.overlaps = Inf, min.segment.length = 0) +
  scale_colour_manual(values = c("0" = col_dark_status_n9, "1" = col_light_status_n9), guide = "none") +
  scale_x_continuous(breaks = axis_status_n9$center, labels = axis_status_n9$chr, expand = c(0.01, 0)) +
  scale_y_continuous(limits = c(0, ymax_status_n9), expand = c(0, 0)) +
  labs(x = "Chromosome", y = expression(-log[10](italic(p)))) +
  theme_classic(base_size = 12) +
  theme(panel.grid.major.y = element_line(colour = "grey92"))
status_n9_man

status_n9_qq <- tibble(obs = sort(gwas_status_n9$logp, decreasing = TRUE),
                       exp = -log10(ppoints(nrow(gwas_status_n9)))) %>%
  ggplot(aes(exp, obs)) +
  geom_abline(slope = 1, intercept = 0, colour = hit_col, linewidth = 0.4) +
  geom_point(size = 0.6, colour = col_dark_status_n9) +
  labs(x = expression(Expected ~ -log[10](italic(p))),
       y = expression(Observed ~ -log[10](italic(p)))) +
  theme_classic(base_size = 11)
status_n9_qq

status_n9_top <- gwas_status_n9 %>% arrange(p) %>% slice_head(n = 20) %>% select(rs, chr, ps, af, beta, se, p)
status_n9_top

################################################################################
# STATUS - 22DBW only
################################################################################

col_dark_status_dbw  <- "#8A5A2C"
col_light_status_dbw <- "#D6B38D"

gwas_status_dbw <- fread("gwas_out/dbw_only/22DBW_status.assoc.txt") %>%
  as_tibble() %>%
  transmute(chr = as.integer(chr), rs, ps, af, beta, se, p = .data[[p_col]]) %>%
  filter(!is.na(p), !is.na(chr))

axis_status_dbw <- gwas_status_dbw %>%
  group_by(chr) %>%
  summarise(chr_len = max(ps), .groups = "drop") %>%
  arrange(chr) %>%
  mutate(offset = lag(cumsum(as.numeric(chr_len)), default = 0),
         center = offset + chr_len / 2)

gwas_status_dbw <- gwas_status_dbw %>%
  left_join(axis_status_dbw, by = "chr") %>%
  mutate(pos_cum = ps + offset, logp = -log10(p))

stats_status_dbw <- tibble(
  n_snps = nrow(gwas_status_dbw),
  bonf   = 0.05 / nrow(gwas_status_dbw),
  lambda = median(qchisq(gwas_status_dbw$p, df = 1, lower.tail = FALSE)) / qchisq(0.5, df = 1),
  n_bonf = sum(gwas_status_dbw$p < 0.05 / nrow(gwas_status_dbw)),
  n_sugg = sum(gwas_status_dbw$p < suggestive)
)
stats_status_dbw

top_status_dbw  <- gwas_status_dbw %>% filter(p < suggestive) %>% slice_min(p, n = n_label, with_ties = FALSE)
ymax_status_dbw <- max(c(gwas_status_dbw$logp, -log10(stats_status_dbw$bonf))) * 1.08

status_dbw_man <- ggplot(gwas_status_dbw, aes(pos_cum, logp, colour = factor(chr %% 2))) +
  geom_point(size = 0.6, alpha = 0.8) +
  geom_hline(yintercept = -log10(stats_status_dbw$bonf), colour = hit_col, linewidth = 0.4) +
  geom_hline(yintercept = -log10(suggestive), colour = "grey50", linetype = "dashed", linewidth = 0.4) +
  geom_point(data = top_status_dbw, colour = hit_col, size = 1.2) +
  geom_text_repel(data = top_status_dbw, aes(label = rs), colour = "black", size = 2.5,
                  max.overlaps = Inf, min.segment.length = 0) +
  scale_colour_manual(values = c("0" = col_dark_status_dbw, "1" = col_light_status_dbw), guide = "none") +
  scale_x_continuous(breaks = axis_status_dbw$center, labels = axis_status_dbw$chr, expand = c(0.01, 0)) +
  scale_y_continuous(limits = c(0, ymax_status_dbw), expand = c(0, 0)) +
  labs(x = "Chromosome", y = expression(-log[10](italic(p)))) +
  theme_classic(base_size = 12) +
  theme(panel.grid.major.y = element_line(colour = "grey92"))
status_dbw_man

status_dbw_qq <- tibble(obs = sort(gwas_status_dbw$logp, decreasing = TRUE),
                        exp = -log10(ppoints(nrow(gwas_status_dbw)))) %>%
  ggplot(aes(exp, obs)) +
  geom_abline(slope = 1, intercept = 0, colour = hit_col, linewidth = 0.4) +
  geom_point(size = 0.6, colour = col_dark_status_dbw) +
  labs(x = expression(Expected ~ -log[10](italic(p))),
       y = expression(Observed ~ -log[10](italic(p)))) +
  theme_classic(base_size = 11)
status_dbw_qq

status_dbw_top <- gwas_status_dbw %>% arrange(p) %>% slice_head(n = 20) %>% select(rs, chr, ps, af, beta, se, p)
status_dbw_top

################################################################################
# COX - SELECTED pooled
################################################################################

col_dark_cox_selected  <- "#2E6B30"
col_light_cox_selected <- "#93C495"

gwas_cox_selected <- fread("gwas_out/gemma/selected_cox.assoc.txt") %>%
  as_tibble() %>%
  transmute(chr = as.integer(chr), rs, ps, af, beta, se, p = .data[[p_col]]) %>%
  filter(!is.na(p), !is.na(chr))

axis_cox_selected <- gwas_cox_selected %>%
  group_by(chr) %>%
  summarise(chr_len = max(ps), .groups = "drop") %>%
  arrange(chr) %>%
  mutate(offset = lag(cumsum(as.numeric(chr_len)), default = 0),
         center = offset + chr_len / 2)

gwas_cox_selected <- gwas_cox_selected %>%
  left_join(axis_cox_selected, by = "chr") %>%
  mutate(pos_cum = ps + offset, logp = -log10(p))

stats_cox_selected <- tibble(
  n_snps = nrow(gwas_cox_selected),
  bonf   = 0.05 / nrow(gwas_cox_selected),
  lambda = median(qchisq(gwas_cox_selected$p, df = 1, lower.tail = FALSE)) / qchisq(0.5, df = 1),
  n_bonf = sum(gwas_cox_selected$p < 0.05 / nrow(gwas_cox_selected)),
  n_sugg = sum(gwas_cox_selected$p < suggestive)
)
stats_cox_selected

top_cox_selected  <- gwas_cox_selected %>% filter(p < suggestive) %>% slice_min(p, n = n_label, with_ties = FALSE)
ymax_cox_selected <- max(c(gwas_cox_selected$logp, -log10(stats_cox_selected$bonf))) * 1.08

cox_selected_man <- ggplot(gwas_cox_selected, aes(pos_cum, logp, colour = factor(chr %% 2))) +
  geom_point(size = 0.6, alpha = 0.8) +
  geom_hline(yintercept = -log10(stats_cox_selected$bonf), colour = hit_col, linewidth = 0.4) +
  geom_hline(yintercept = -log10(suggestive), colour = "grey50", linetype = "dashed", linewidth = 0.4) +
  geom_point(data = top_cox_selected, colour = hit_col, size = 1.2) +
  geom_text_repel(data = top_cox_selected, aes(label = rs), colour = "black", size = 2.5,
                  max.overlaps = Inf, min.segment.length = 0) +
  scale_colour_manual(values = c("0" = col_dark_cox_selected, "1" = col_light_cox_selected), guide = "none") +
  scale_x_continuous(breaks = axis_cox_selected$center, labels = axis_cox_selected$chr, expand = c(0.01, 0)) +
  scale_y_continuous(limits = c(0, ymax_cox_selected), expand = c(0, 0)) +
  labs(x = "Chromosome", y = expression(-log[10](italic(p)))) +
  theme_classic(base_size = 12) +
  theme(panel.grid.major.y = element_line(colour = "grey92"))
cox_selected_man

cox_selected_qq <- tibble(obs = sort(gwas_cox_selected$logp, decreasing = TRUE),
                          exp = -log10(ppoints(nrow(gwas_cox_selected)))) %>%
  ggplot(aes(exp, obs)) +
  geom_abline(slope = 1, intercept = 0, colour = hit_col, linewidth = 0.4) +
  geom_point(size = 0.6, colour = col_dark_cox_selected) +
  labs(x = expression(Expected ~ -log[10](italic(p))),
       y = expression(Observed ~ -log[10](italic(p)))) +
  theme_classic(base_size = 11)
cox_selected_qq

cox_selected_top <- gwas_cox_selected %>% arrange(p) %>% slice_head(n = 20) %>% select(rs, chr, ps, af, beta, se, p)
cox_selected_top

################################################################################
# COX - WILD pooled
################################################################################

col_dark_cox_wild  <- "#8A2C5F"
col_light_cox_wild <- "#D68DB3"

gwas_cox_wild <- fread("gwas_out/gemma/wild_cox.assoc.txt") %>%
  as_tibble() %>%
  transmute(chr = as.integer(chr), rs, ps, af, beta, se, p = .data[[p_col]]) %>%
  filter(!is.na(p), !is.na(chr))

axis_cox_wild <- gwas_cox_wild %>%
  group_by(chr) %>%
  summarise(chr_len = max(ps), .groups = "drop") %>%
  arrange(chr) %>%
  mutate(offset = lag(cumsum(as.numeric(chr_len)), default = 0),
         center = offset + chr_len / 2)

gwas_cox_wild <- gwas_cox_wild %>%
  left_join(axis_cox_wild, by = "chr") %>%
  mutate(pos_cum = ps + offset, logp = -log10(p))

stats_cox_wild <- tibble(
  n_snps = nrow(gwas_cox_wild),
  bonf   = 0.05 / nrow(gwas_cox_wild),
  lambda = median(qchisq(gwas_cox_wild$p, df = 1, lower.tail = FALSE)) / qchisq(0.5, df = 1),
  n_bonf = sum(gwas_cox_wild$p < 0.05 / nrow(gwas_cox_wild)),
  n_sugg = sum(gwas_cox_wild$p < suggestive)
)
stats_cox_wild

top_cox_wild  <- gwas_cox_wild %>% filter(p < suggestive) %>% slice_min(p, n = n_label, with_ties = FALSE)
ymax_cox_wild <- max(c(gwas_cox_wild$logp, -log10(stats_cox_wild$bonf))) * 1.08

cox_wild_man <- ggplot(gwas_cox_wild, aes(pos_cum, logp, colour = factor(chr %% 2))) +
  geom_point(size = 0.6, alpha = 0.8) +
  geom_hline(yintercept = -log10(stats_cox_wild$bonf), colour = hit_col, linewidth = 0.4) +
  geom_hline(yintercept = -log10(suggestive), colour = "grey50", linetype = "dashed", linewidth = 0.4) +
  geom_point(data = top_cox_wild, colour = hit_col, size = 1.2) +
  geom_text_repel(data = top_cox_wild, aes(label = rs), colour = "black", size = 2.5,
                  max.overlaps = Inf, min.segment.length = 0) +
  scale_colour_manual(values = c("0" = col_dark_cox_wild, "1" = col_light_cox_wild), guide = "none") +
  scale_x_continuous(breaks = axis_cox_wild$center, labels = axis_cox_wild$chr, expand = c(0.01, 0)) +
  scale_y_continuous(limits = c(0, ymax_cox_wild), expand = c(0, 0)) +
  labs(x = "Chromosome", y = expression(-log[10](italic(p)))) +
  theme_classic(base_size = 12) +
  theme(panel.grid.major.y = element_line(colour = "grey92"))
cox_wild_man

cox_wild_qq <- tibble(obs = sort(gwas_cox_wild$logp, decreasing = TRUE),
                      exp = -log10(ppoints(nrow(gwas_cox_wild)))) %>%
  ggplot(aes(exp, obs)) +
  geom_abline(slope = 1, intercept = 0, colour = hit_col, linewidth = 0.4) +
  geom_point(size = 0.6, colour = col_dark_cox_wild) +
  labs(x = expression(Expected ~ -log[10](italic(p))),
       y = expression(Observed ~ -log[10](italic(p)))) +
  theme_classic(base_size = 11)
cox_wild_qq

cox_wild_top <- gwas_cox_wild %>% arrange(p) %>% slice_head(n = 20) %>% select(rs, chr, ps, af, beta, se, p)
cox_wild_top

################################################################################
# COX - 22N9 only
################################################################################

col_dark_cox_n9  <- "#3F4A5A"
col_light_cox_n9 <- "#A3AEBD"

gwas_cox_n9 <- fread("gwas_out/n9_only/22N9_cox.assoc.txt") %>%
  as_tibble() %>%
  transmute(chr = as.integer(chr), rs, ps, af, beta, se, p = .data[[p_col]]) %>%
  filter(!is.na(p), !is.na(chr))

axis_cox_n9 <- gwas_cox_n9 %>%
  group_by(chr) %>%
  summarise(chr_len = max(ps), .groups = "drop") %>%
  arrange(chr) %>%
  mutate(offset = lag(cumsum(as.numeric(chr_len)), default = 0),
         center = offset + chr_len / 2)

gwas_cox_n9 <- gwas_cox_n9 %>%
  left_join(axis_cox_n9, by = "chr") %>%
  mutate(pos_cum = ps + offset, logp = -log10(p))

stats_cox_n9 <- tibble(
  n_snps = nrow(gwas_cox_n9),
  bonf   = 0.05 / nrow(gwas_cox_n9),
  lambda = median(qchisq(gwas_cox_n9$p, df = 1, lower.tail = FALSE)) / qchisq(0.5, df = 1),
  n_bonf = sum(gwas_cox_n9$p < 0.05 / nrow(gwas_cox_n9)),
  n_sugg = sum(gwas_cox_n9$p < suggestive)
)
stats_cox_n9

top_cox_n9  <- gwas_cox_n9 %>% filter(p < suggestive) %>% slice_min(p, n = n_label, with_ties = FALSE)
ymax_cox_n9 <- max(c(gwas_cox_n9$logp, -log10(stats_cox_n9$bonf))) * 1.08

cox_n9_man <- ggplot(gwas_cox_n9, aes(pos_cum, logp, colour = factor(chr %% 2))) +
  geom_point(size = 0.6, alpha = 0.8) +
  geom_hline(yintercept = -log10(stats_cox_n9$bonf), colour = hit_col, linewidth = 0.4) +
  geom_hline(yintercept = -log10(suggestive), colour = "grey50", linetype = "dashed", linewidth = 0.4) +
  geom_point(data = top_cox_n9, colour = hit_col, size = 1.2) +
  geom_text_repel(data = top_cox_n9, aes(label = rs), colour = "black", size = 2.5,
                  max.overlaps = Inf, min.segment.length = 0) +
  scale_colour_manual(values = c("0" = col_dark_cox_n9, "1" = col_light_cox_n9), guide = "none") +
  scale_x_continuous(breaks = axis_cox_n9$center, labels = axis_cox_n9$chr, expand = c(0.01, 0)) +
  scale_y_continuous(limits = c(0, ymax_cox_n9), expand = c(0, 0)) +
  labs(x = "Chromosome", y = expression(-log[10](italic(p)))) +
  theme_classic(base_size = 12) +
  theme(panel.grid.major.y = element_line(colour = "grey92"))
cox_n9_man

cox_n9_qq <- tibble(obs = sort(gwas_cox_n9$logp, decreasing = TRUE),
                    exp = -log10(ppoints(nrow(gwas_cox_n9)))) %>%
  ggplot(aes(exp, obs)) +
  geom_abline(slope = 1, intercept = 0, colour = hit_col, linewidth = 0.4) +
  geom_point(size = 0.6, colour = col_dark_cox_n9) +
  labs(x = expression(Expected ~ -log[10](italic(p))),
       y = expression(Observed ~ -log[10](italic(p)))) +
  theme_classic(base_size = 11)
cox_n9_qq

cox_n9_top <- gwas_cox_n9 %>% arrange(p) %>% slice_head(n = 20) %>% select(rs, chr, ps, af, beta, se, p)
cox_n9_top

################################################################################
# COX - 22DBW only
################################################################################

col_dark_cox_dbw  <- "#A85A12"
col_light_cox_dbw <- "#EDB97E"

gwas_cox_dbw <- fread("gwas_out/dbw_only/22DBW_cox.assoc.txt") %>%
  as_tibble() %>%
  transmute(chr = as.integer(chr), rs, ps, af, beta, se, p = .data[[p_col]]) %>%
  filter(!is.na(p), !is.na(chr))

axis_cox_dbw <- gwas_cox_dbw %>%
  group_by(chr) %>%
  summarise(chr_len = max(ps), .groups = "drop") %>%
  arrange(chr) %>%
  mutate(offset = lag(cumsum(as.numeric(chr_len)), default = 0),
         center = offset + chr_len / 2)

gwas_cox_dbw <- gwas_cox_dbw %>%
  left_join(axis_cox_dbw, by = "chr") %>%
  mutate(pos_cum = ps + offset, logp = -log10(p))

stats_cox_dbw <- tibble(
  n_snps = nrow(gwas_cox_dbw),
  bonf   = 0.05 / nrow(gwas_cox_dbw),
  lambda = median(qchisq(gwas_cox_dbw$p, df = 1, lower.tail = FALSE)) / qchisq(0.5, df = 1),
  n_bonf = sum(gwas_cox_dbw$p < 0.05 / nrow(gwas_cox_dbw)),
  n_sugg = sum(gwas_cox_dbw$p < suggestive)
)
stats_cox_dbw

top_cox_dbw  <- gwas_cox_dbw %>% filter(p < suggestive) %>% slice_min(p, n = n_label, with_ties = FALSE)
ymax_cox_dbw <- max(c(gwas_cox_dbw$logp, -log10(stats_cox_dbw$bonf))) * 1.08

cox_dbw_man <- ggplot(gwas_cox_dbw, aes(pos_cum, logp, colour = factor(chr %% 2))) +
  geom_point(size = 0.6, alpha = 0.8) +
  geom_hline(yintercept = -log10(stats_cox_dbw$bonf), colour = hit_col, linewidth = 0.4) +
  geom_hline(yintercept = -log10(suggestive), colour = "grey50", linetype = "dashed", linewidth = 0.4) +
  geom_point(data = top_cox_dbw, colour = hit_col, size = 1.2) +
  geom_text_repel(data = top_cox_dbw, aes(label = rs), colour = "black", size = 2.5,
                  max.overlaps = Inf, min.segment.length = 0) +
  scale_colour_manual(values = c("0" = col_dark_cox_dbw, "1" = col_light_cox_dbw), guide = "none") +
  scale_x_continuous(breaks = axis_cox_dbw$center, labels = axis_cox_dbw$chr, expand = c(0.01, 0)) +
  scale_y_continuous(limits = c(0, ymax_cox_dbw), expand = c(0, 0)) +
  labs(x = "Chromosome", y = expression(-log[10](italic(p)))) +
  theme_classic(base_size = 12) +
  theme(panel.grid.major.y = element_line(colour = "grey92"))
cox_dbw_man

cox_dbw_qq <- tibble(obs = sort(gwas_cox_dbw$logp, decreasing = TRUE),
                     exp = -log10(ppoints(nrow(gwas_cox_dbw)))) %>%
  ggplot(aes(exp, obs)) +
  geom_abline(slope = 1, intercept = 0, colour = hit_col, linewidth = 0.4) +
  geom_point(size = 0.6, colour = col_dark_cox_dbw) +
  labs(x = expression(Expected ~ -log[10](italic(p))),
       y = expression(Observed ~ -log[10](italic(p)))) +
  theme_classic(base_size = 11)
cox_dbw_qq

cox_dbw_top <- gwas_cox_dbw %>% arrange(p) %>% slice_head(n = 20) %>% select(rs, chr, ps, af, beta, se, p)
cox_dbw_top

################################################################################
# SAVE PLOTS
################################################################################

stats_status_n9$grp <- "22n9 status"
stats_status_selected$grp <- "sel status"
stats_cox_n9$grp <- "22n9 cox"
stats_cox_selected$grp <- "sel cox"
stats_status_dbw$grp <- "22dbw status"
stats_status_wild$grp <- "wild status"
stats_cox_dbw$grp <- "22dbw cox"
stats_cox_wild$grp <- "wild cox"
stat_df <- rbind(stats_status_n9, stats_status_selected, stats_cox_n9, stats_cox_selected,
                 stats_status_dbw, stats_status_wild, stats_cox_dbw, stats_cox_wild)
stat_df

plot_dir <- "gwas_out/plots"
dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

# manhattan plots
ggsave(file.path(plot_dir, "status_selected_manhattan.png"), status_selected_man, width = 11, height = 4, dpi = 300)
ggsave(file.path(plot_dir, "status_wild_manhattan.png"), status_wild_man, width = 11, height = 4, dpi = 300)
ggsave(file.path(plot_dir, "status_n9_manhattan.png"), status_n9_man, width = 11, height = 4, dpi = 300)
ggsave(file.path(plot_dir, "status_dbw_manhattan.png"), status_dbw_man, width = 11, height = 4, dpi = 300)
ggsave(file.path(plot_dir, "cox_selected_manhattan.png"), cox_selected_man, width = 11, height = 4, dpi = 300)
ggsave(file.path(plot_dir, "cox_wild_manhattan.png"), cox_wild_man, width = 11, height = 4, dpi = 300)
ggsave(file.path(plot_dir, "cox_n9_manhattan.png"), cox_n9_man, width = 11, height = 4, dpi = 300)
ggsave(file.path(plot_dir, "cox_dbw_manhattan.png"), cox_dbw_man, width = 11, height = 4, dpi = 300)

# qq plots
ggsave(file.path(plot_dir, "status_selected_qq.png"), status_selected_qq, width = 4.5, height = 4.5, dpi = 300)
ggsave(file.path(plot_dir, "status_wild_qq.png"), status_wild_qq, width = 4.5, height = 4.5, dpi = 300)
ggsave(file.path(plot_dir, "status_n9_qq.png"), status_n9_qq, width = 4.5, height = 4.5, dpi = 300)
ggsave(file.path(plot_dir, "status_dbw_qq.png"), status_dbw_qq, width = 4.5, height = 4.5, dpi = 300)
ggsave(file.path(plot_dir, "cox_selected_qq.png"), cox_selected_qq, width = 4.5, height = 4.5, dpi = 300)
ggsave(file.path(plot_dir, "cox_wild_qq.png"), cox_wild_qq, width = 4.5, height = 4.5, dpi = 300)
ggsave(file.path(plot_dir, "cox_n9_qq.png"), cox_n9_qq, width = 4.5, height = 4.5, dpi = 300)
ggsave(file.path(plot_dir, "cox_dbw_qq.png"), cox_dbw_qq, width = 4.5, height = 4.5, dpi = 300)
