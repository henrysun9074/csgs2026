library(tidyverse)
library(cowplot)
library(ggpubr)

df <- read_csv("data/cv_correlations_2dec.csv") %>%
  filter(!is.na(focal_repeat_correlation)) 
# ML pooled = NA (no per-repeat predictions saved)
# need to rerun these
gebv <- read_csv("data/master_gebvs_13nov.csv")

df$dataset <- factor(df$dataset, levels = unique(sort(df$dataset)))
df$prediction <- factor(df$prediction, levels = unique(sort(df$prediction)))

# colors
cols <- c("#E29244FF", "#FFAA00FF", "#D46F10FF", "#4CA49EFF", "#69B9FAFF", "#4B8FF7FF", "#5A7ECBFF", "#6B6D9FFF")
model_names <- c("EN", "GB", "LR", "RF", "RR", "BRR", "BayesB", "RKHS")
model_color_palette <- setNames(cols, model_names)

df$Model <- factor(df$Model, levels = model_names)

selected_df <- df %>% filter(group == "22N9")
wild_df <- df %>% filter(group == "22DBW")

################################################################################
# SELECTED (22N9) - STATUS: A = solo, B = pooled
################################################################################

sel_status <- selected_df %>% filter(prediction == "Status")

sel_status_solo <- ggplot(sel_status %>% filter(dataset == "Solo"),
                          aes(Model, focal_repeat_correlation, colour = Model)) +
  geom_boxplot(outlier.shape = NA, fill = NA, colour = "grey30", width = 0.6) +
  geom_jitter(width = 0.15, size = 1.8, alpha = 0.8) +
  scale_colour_manual(values = model_color_palette, guide = "none") +
  labs(x = "Model", y = "Correlation  ") +
  theme_classic(base_size = 12)

sel_status_pooled <- ggplot(sel_status %>% filter(dataset == "Pooled"),
                            aes(Model, focal_repeat_correlation, colour = Model)) +
  geom_boxplot(outlier.shape = NA, fill = NA, colour = "grey30", width = 0.6) +
  geom_jitter(width = 0.15, size = 1.8, alpha = 0.8) +
  scale_colour_manual(values = model_color_palette, guide = "none") +
  labs(x = "Model", y = "Correlation  ") +
  theme_classic(base_size = 12)

sel_status_fig <- plot_grid(sel_status_solo, sel_status_pooled, labels = c("A", "B"), ncol = 2)
sel_status_fig

################################################################################
# SELECTED (22N9) - COX: A = solo, B = pooled
################################################################################

sel_cox <- selected_df %>% filter(prediction == "Cox")

sel_cox_solo <- ggplot(sel_cox %>% filter(dataset == "Solo"),
                       aes(Model, focal_repeat_correlation, colour = Model)) +
  geom_boxplot(outlier.shape = NA, fill = NA, colour = "grey30", width = 0.6) +
  geom_jitter(width = 0.15, size = 1.8, alpha = 0.8) +
  scale_colour_manual(values = model_color_palette, guide = "none") +
  labs(x = "Model", y = "Correlation  ") +
  theme_classic(base_size = 12)

sel_cox_pooled <- ggplot(sel_cox %>% filter(dataset == "Pooled"),
                         aes(Model, focal_repeat_correlation, colour = Model)) +
  geom_boxplot(outlier.shape = NA, fill = NA, colour = "grey30", width = 0.6) +
  geom_jitter(width = 0.15, size = 1.8, alpha = 0.8) +
  scale_colour_manual(values = model_color_palette, guide = "none") +
  labs(x = "Model", y = "Correlation  ") +
  theme_classic(base_size = 12)

sel_cox_fig <- plot_grid(sel_cox_solo, sel_cox_pooled, labels = c("A", "B"), ncol = 2)
sel_cox_fig

################################################################################
# WILD (22DBW) - STATUS: A = solo, B = pooled
################################################################################

wild_status <- wild_df %>% filter(prediction == "Status")

wild_status_solo <- ggplot(wild_status %>% filter(dataset == "Solo"),
                           aes(Model, focal_repeat_correlation, colour = Model)) +
  geom_boxplot(outlier.shape = NA, fill = NA, colour = "grey30", width = 0.6) +
  geom_jitter(width = 0.15, size = 1.8, alpha = 0.8) +
  scale_colour_manual(values = model_color_palette, guide = "none") +
  labs(x = "Model", y = "Correlation  ") +
  theme_classic(base_size = 12)

wild_status_pooled <- ggplot(wild_status %>% filter(dataset == "Pooled"),
                             aes(Model, focal_repeat_correlation, colour = Model)) +
  geom_boxplot(outlier.shape = NA, fill = NA, colour = "grey30", width = 0.6) +
  geom_jitter(width = 0.15, size = 1.8, alpha = 0.8) +
  scale_colour_manual(values = model_color_palette, guide = "none") +
  labs(x = "Model", y = "Correlation  ") +
  theme_classic(base_size = 12)

wild_status_fig <- plot_grid(wild_status_solo, wild_status_pooled, labels = c("A", "B"), ncol = 2)
wild_status_fig

################################################################################
# WILD (22DBW) - COX: A = solo, B = pooled
################################################################################

wild_cox <- wild_df %>% filter(prediction == "Cox")

wild_cox_solo <- ggplot(wild_cox %>% filter(dataset == "Solo"),
                        aes(Model, focal_repeat_correlation, colour = Model)) +
  geom_boxplot(outlier.shape = NA, fill = NA, colour = "grey30", width = 0.6) +
  geom_jitter(width = 0.15, size = 1.8, alpha = 0.8) +
  scale_colour_manual(values = model_color_palette, guide = "none") +
  labs(x = "Model", y = "Correlation  ") +
  theme_classic(base_size = 12)

wild_cox_pooled <- ggplot(wild_cox %>% filter(dataset == "Pooled"),
                          aes(Model, focal_repeat_correlation, colour = Model)) +
  geom_boxplot(outlier.shape = NA, fill = NA, colour = "grey30", width = 0.6) +
  geom_jitter(width = 0.15, size = 1.8, alpha = 0.8) +
  scale_colour_manual(values = model_color_palette, guide = "none") +
  labs(x = "Model", y = "Correlation  ") +
  theme_classic(base_size = 12)

wild_cox_fig <- plot_grid(wild_cox_solo, wild_cox_pooled, labels = c("A", "B"), ncol = 2)
wild_cox_fig

################################################################################
