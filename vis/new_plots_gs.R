library(tidyverse)
library(cowplot)
library(ggpubr)

df <- read_csv("data/cv_correlations_2dec.csv") %>% filter(Model != "RKHS")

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
sel_status_ylim <- range(c(sel_status$focal_group_correlation[sel_status$dataset == "Solo"],
                          sel_status$CV_Correlation[sel_status$dataset == "Pooled"])) # shared y axis for A and B

sel_status_solo <- ggplot(sel_status %>% filter(dataset == "Solo"),
                          aes(Model, focal_group_correlation, colour = Model)) +
  geom_boxplot(outlier.shape = NA, fill = NA, colour = "grey30", width = 0.6) +
  geom_jitter(width = 0.15, size = 1.8, alpha = 0.8) +
  coord_cartesian(ylim = sel_status_ylim) +
  scale_colour_manual(values = model_color_palette, guide = "none") +
  labs(x = "Model", y = "Correlation  ") +
  theme_classic(base_size = 12)

sel_status_pooled <- ggplot(sel_status %>% filter(dataset == "Pooled"),
                            aes(Model, CV_Correlation, colour = Model)) +
  geom_boxplot(outlier.shape = NA, fill = NA, colour = "grey30", width = 0.6) +
  geom_jitter(width = 0.15, size = 1.8, alpha = 0.8) +
  coord_cartesian(ylim = sel_status_ylim) +
  scale_colour_manual(values = model_color_palette, guide = "none") +
  labs(x = "Model", y = "Correlation  ") +
  theme_classic(base_size = 12)

sel_status_fig <- plot_grid(sel_status_solo, sel_status_pooled, labels = c("A", "B"), ncol = 2)
sel_status_fig

################################################################################
# SELECTED (22N9) - COX: A = solo, B = pooled
################################################################################

sel_cox <- selected_df %>% filter(prediction == "Cox")
sel_cox_ylim <- range(c(sel_cox$focal_group_correlation[sel_cox$dataset == "Solo"],
                       sel_cox$CV_Correlation[sel_cox$dataset == "Pooled"])) # shared y axis for A and B

sel_cox_solo <- ggplot(sel_cox %>% filter(dataset == "Solo"),
                       aes(Model, focal_group_correlation, colour = Model)) +
  geom_boxplot(outlier.shape = NA, fill = NA, colour = "grey30", width = 0.6) +
  geom_jitter(width = 0.15, size = 1.8, alpha = 0.8) +
  coord_cartesian(ylim = sel_cox_ylim) +
  scale_colour_manual(values = model_color_palette, guide = "none") +
  labs(x = "Model", y = "Correlation  ") +
  theme_classic(base_size = 12)

sel_cox_pooled <- ggplot(sel_cox %>% filter(dataset == "Pooled"),
                         aes(Model, CV_Correlation, colour = Model)) +
  geom_boxplot(outlier.shape = NA, fill = NA, colour = "grey30", width = 0.6) +
  geom_jitter(width = 0.15, size = 1.8, alpha = 0.8) +
  coord_cartesian(ylim = sel_cox_ylim) +
  scale_colour_manual(values = model_color_palette, guide = "none") +
  labs(x = "Model", y = "Correlation  ") +
  theme_classic(base_size = 12)

sel_cox_fig <- plot_grid(sel_cox_solo, sel_cox_pooled, labels = c("A", "B"), ncol = 2)
sel_cox_fig

################################################################################
# WILD (22DBW) - STATUS: A = solo, B = pooled
################################################################################

wild_status <- wild_df %>% filter(prediction == "Status")
wild_status_ylim <- range(c(wild_status$focal_group_correlation[wild_status$dataset == "Solo"],
                           wild_status$CV_Correlation[wild_status$dataset == "Pooled"])) # shared y axis for A and B

wild_status_solo <- ggplot(wild_status %>% filter(dataset == "Solo"),
                           aes(Model, focal_group_correlation, colour = Model)) +
  geom_boxplot(outlier.shape = NA, fill = NA, colour = "grey30", width = 0.6) +
  geom_jitter(width = 0.15, size = 1.8, alpha = 0.8) +
  coord_cartesian(ylim = wild_status_ylim) +
  scale_colour_manual(values = model_color_palette, guide = "none") +
  labs(x = "Model", y = "Correlation  ") +
  theme_classic(base_size = 12)

wild_status_pooled <- ggplot(wild_status %>% filter(dataset == "Pooled"),
                             aes(Model, CV_Correlation, colour = Model)) +
  geom_boxplot(outlier.shape = NA, fill = NA, colour = "grey30", width = 0.6) +
  geom_jitter(width = 0.15, size = 1.8, alpha = 0.8) +
  coord_cartesian(ylim = wild_status_ylim) +
  scale_colour_manual(values = model_color_palette, guide = "none") +
  labs(x = "Model", y = "Correlation  ") +
  theme_classic(base_size = 12)

wild_status_fig <- plot_grid(wild_status_solo, wild_status_pooled, labels = c("A", "B"), ncol = 2)
wild_status_fig

################################################################################
# WILD (22DBW) - COX: A = solo, B = pooled
################################################################################

wild_cox <- wild_df %>% filter(prediction == "Cox")
wild_cox_ylim <- range(c(wild_cox$focal_group_correlation[wild_cox$dataset == "Solo"],
                        wild_cox$CV_Correlation[wild_cox$dataset == "Pooled"])) # shared y axis for A and B

wild_cox_solo <- ggplot(wild_cox %>% filter(dataset == "Solo"),
                        aes(Model, focal_group_correlation, colour = Model)) +
  geom_boxplot(outlier.shape = NA, fill = NA, colour = "grey30", width = 0.6) +
  geom_jitter(width = 0.15, size = 1.8, alpha = 0.8) +
  coord_cartesian(ylim = wild_cox_ylim) +
  scale_colour_manual(values = model_color_palette, guide = "none") +
  labs(x = "Model", y = "Correlation  ") +
  theme_classic(base_size = 12)

wild_cox_pooled <- ggplot(wild_cox %>% filter(dataset == "Pooled"),
                          aes(Model, CV_Correlation, colour = Model)) +
  geom_boxplot(outlier.shape = NA, fill = NA, colour = "grey30", width = 0.6) +
  geom_jitter(width = 0.15, size = 1.8, alpha = 0.8) +
  coord_cartesian(ylim = wild_cox_ylim) +
  scale_colour_manual(values = model_color_palette, guide = "none") +
  labs(x = "Model", y = "Correlation  ") +
  theme_classic(base_size = 12)

wild_cox_fig <- plot_grid(wild_cox_solo, wild_cox_pooled, labels = c("A", "B"), ncol = 2)
wild_cox_fig

################################################################################
# SIMPSON'S PARADOX: pooled ML GEBV vs survival within each line
################################################################################

simpson_df <- gebv %>% filter(dataset == "Pooled", model_set == "ML models")

# selected lines - status (LR GEBV)
sel_status_simpson <- ggplot(simpson_df %>% filter(group == "22N9", prediction == "Status", Model == "LR"),
                             aes(x = GEBV, y = status_01, color = Group)) +
  geom_point(alpha = 0.3) +
  scale_colour_brewer(palette = "Set2") +
  geom_smooth(method = "lm", se = FALSE) +
  geom_smooth(aes(group = 1), method = "lm", color = "black", linetype = "dashed", linewidth = 1.2) +
  labs(x = "LR GEBV", y = "Survival Status") +
  theme_pubr()
sel_status_simpson

# wild lines - status (LR GEBV)
wild_status_simpson <- ggplot(simpson_df %>% filter(group == "22DBW", prediction == "Status", Model == "LR"),
                              aes(x = GEBV, y = status_01, color = Group)) +
  geom_point(alpha = 0.3) +
  scale_colour_manual(values = c("21DW" = "#8DD3C7", "22DBW" = "#BEBADA")) +
  geom_smooth(method = "lm", se = FALSE) +
  geom_smooth(aes(group = 1), method = "lm", color = "black", linetype = "dashed", linewidth = 1.2) +
  labs(x = "LR GEBV", y = "Survival Status") +
  theme_pubr()
wild_status_simpson

# selected lines - Cox (RF GEBV)
sel_cox_simpson <- ggplot(simpson_df %>% filter(group == "22N9", prediction == "Cox", Model == "RF"),
                          aes(x = GEBV, y = status_01, color = Group)) +
  geom_point(alpha = 0.3) +
  scale_colour_brewer(palette = "Set2") +
  geom_smooth(method = "lm", se = FALSE) +
  geom_smooth(aes(group = 1), method = "lm", color = "black", linetype = "dashed", linewidth = 1.2) +
  labs(x = "Random Forest GEBV", y = "Survival Status") +
  theme_pubr()
sel_cox_simpson

# wild lines - Cox (RF GEBV)
wild_cox_simpson <- ggplot(simpson_df %>% filter(group == "22DBW", prediction == "Cox", Model == "RF"),
                           aes(x = GEBV, y = status_01, color = Group)) +
  geom_point(alpha = 0.3) +
  scale_colour_manual(values = c("21DW" = "#8DD3C7", "22DBW" = "#BEBADA")) +
  geom_smooth(method = "lm", se = FALSE) +
  geom_smooth(aes(group = 1), method = "lm", color = "black", linetype = "dashed", linewidth = 1.2) +
  labs(x = "Random Forest GEBV", y = "Survival Status") +
  theme_pubr()
wild_cox_simpson

# selected lines - Cox (GB GEBV)
sel_cox_gb_simpson <- ggplot(simpson_df %>% filter(group == "22N9", prediction == "Cox", Model == "GB"),
                             aes(x = GEBV, y = status_01, color = Group)) +
  geom_point(alpha = 0.3) +
  scale_colour_brewer(palette = "Set2") +
  geom_smooth(method = "lm", se = FALSE) +
  geom_smooth(aes(group = 1), method = "lm", color = "black", linetype = "dashed", linewidth = 1.2) +
  labs(x = "Gradient Boosting GEBV", y = "Survival Status") +
  theme_pubr()
sel_cox_gb_simpson

# wild lines - status (GB GEBV)
wild_status_gb_simpson <- ggplot(simpson_df %>% filter(group == "22DBW", prediction == "Status", Model == "GB"),
                                 aes(x = GEBV, y = status_01, color = Group)) +
  geom_point(alpha = 0.3) +
  scale_colour_manual(values = c("21DW" = "#8DD3C7", "22DBW" = "#BEBADA")) +
  geom_smooth(method = "lm", se = FALSE) +
  geom_smooth(aes(group = 1), method = "lm", color = "black", linetype = "dashed", linewidth = 1.2) +
  labs(x = "Gradient Boosting GEBV", y = "Survival Status") +
  theme_pubr()
wild_status_gb_simpson

################################################################################
# SAVE FIGURES
################################################################################

fig_dir <- "vis/figs"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# A = solo, B = pooled
ggsave(file.path(fig_dir, "sel_status_solo_vs_pooled.png"),  sel_status_fig,  width = 10, height = 4, dpi = 300)
ggsave(file.path(fig_dir, "sel_cox_solo_vs_pooled.png"),     sel_cox_fig,     width = 10, height = 4, dpi = 300)
ggsave(file.path(fig_dir, "wild_status_solo_vs_pooled.png"), wild_status_fig, width = 10, height = 4, dpi = 300)
ggsave(file.path(fig_dir, "wild_cox_solo_vs_pooled.png"),    wild_cox_fig,    width = 10, height = 4, dpi = 300)

# Simpson's paradox
ggsave(file.path(fig_dir, "sel_status_simpson.png"),  sel_status_simpson,  width = 6, height = 4.5, dpi = 300)
ggsave(file.path(fig_dir, "wild_status_simpson.png"), wild_status_simpson, width = 6, height = 4.5, dpi = 300)
ggsave(file.path(fig_dir, "sel_cox_simpson.png"),     sel_cox_simpson,     width = 6, height = 4.5, dpi = 300)
ggsave(file.path(fig_dir, "wild_cox_simpson.png"),    wild_cox_simpson,    width = 6, height = 4.5, dpi = 300)
ggsave(file.path(fig_dir, "sel_cox_gb_simpson.png"),     sel_cox_gb_simpson,     width = 6, height = 4.5, dpi = 300)
ggsave(file.path(fig_dir, "wild_status_gb_simpson.png"), wild_status_gb_simpson, width = 6, height = 4.5, dpi = 300)
