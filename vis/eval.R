library(tidyverse)
library(ggpubr)
library(rstatix)
library(readxl)
library(ggsignif)
library(cowplot)
library(paletteer)

########################################################## load data
growth <- read_xlsx("data/eval/fall2026raw.xlsx")
growth <- growth %>% select(-...7,-...8,-...9,-...10)
unique(growth$Group)
mort <- read_xlsx("data/eval/mortality_data_nov26.xlsx")
mort <- mort %>% filter(!is.na(Stock))

########################################################## growth setup
growth <- growth %>%
  mutate(Group = factor(Group, levels = c(
    sort(unique(Group[str_detect(Group, "^26N")])),
    sort(unique(Group[str_detect(Group, "^26D")])))))

# replicate means
rep_means <- growth %>%
  group_by(Group, Replicate) %>%
  summarise(Height = mean(Height), Wwt. = mean(Wwt.), .groups = "drop")

# group mean +/- SE across replicate means
grp_se <- rep_means %>%
  group_by(Group) %>%
  summarise(Height_mean = mean(Height), Height_se = sd(Height) / sqrt(n()),
            Wwt_mean    = mean(Wwt.),   Wwt_se    = sd(Wwt.)   / sqrt(n()),
            .groups = "drop")

nightfall  <- as.character(paletteer_d("khroma::nightfall"))
group_cols <- setNames(nightfall[-9], levels(growth$Group))

########################################################## all groups: Height
aov_height <- anova_test(rep_means, Height ~ Group)
aov_height
tukey_hsd(rep_means, Height ~ Group) %>% filter(p.adj < 0.05) %>% print(n = Inf)

p_height_all <- ggplot(growth, aes(Group, Height)) +
  geom_boxplot(aes(fill = Group), outlier.shape = NA, alpha = 0.8, width = 0.65) +
  geom_jitter(width = 0.15, size = 0.8, alpha = 0.35, colour = "grey20") +
  geom_errorbar(data = grp_se,
                aes(x = Group, ymin = Height_mean - Height_se, ymax = Height_mean + Height_se),
                inherit.aes = FALSE, width = 0.25, linewidth = 0.8) +
  geom_point(data = grp_se, aes(x = Group, y = Height_mean), inherit.aes = FALSE,
             shape = 23, size = 2.6, fill = "white", stroke = 0.9) +
  scale_fill_manual(values = group_cols) +
  labs(x = NULL, y = "Height (mm)") +
  theme_classic(base_size = 12) +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1))
p_height_all

########################################################## all groups: WWt

aov_wwt <- anova_test(rep_means, Wwt. ~ Group)
aov_wwt
tukey_hsd(rep_means, Wwt. ~ Group) %>% filter(p.adj < 0.05) %>% print(n = Inf)

p_wwt_all <- ggplot(growth, aes(Group, Wwt.)) +
  geom_boxplot(aes(fill = Group), outlier.shape = NA, alpha = 0.8, width = 0.65) +
  geom_jitter(width = 0.15, size = 0.8, alpha = 0.35, colour = "grey20") +
  geom_errorbar(data = grp_se,
                aes(x = Group, ymin = Wwt_mean - Wwt_se, ymax = Wwt_mean + Wwt_se),
                inherit.aes = FALSE, width = 0.25, linewidth = 0.8) +
  geom_point(data = grp_se, aes(x = Group, y = Wwt_mean), inherit.aes = FALSE,
             shape = 23, size = 2.6, fill = "white", stroke = 0.9) +
  scale_fill_manual(values = group_cols) +
  labs(x = NULL, y = "Whole wet weight (g)") +
  theme_classic(base_size = 12) +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1))

plot_grid(p_height_all, p_wwt_all, ncol = 1, labels = "AUTO", label_size = 18)

########################################################## 26N9U vs 26N9D

n9_groups <- c("26N9U", "26N9D")
n9_oy  <- growth    %>% filter(Group %in% n9_groups) %>% mutate(Group = factor(Group, levels = n9_groups))
n9_rep <- rep_means %>% filter(Group %in% n9_groups) %>% mutate(Group = factor(Group, levels = n9_groups))
n9_se  <- grp_se    %>% filter(Group %in% n9_groups) %>% mutate(Group = factor(Group, levels = n9_groups))

# Welch t-tests on replicate means
t_n9_height <- t.test(Height ~ Group, data = n9_rep)
t_n9_wwt    <- t.test(Wwt. ~ Group,   data = n9_rep)
t_n9_height
t_n9_wwt

p_n9_height <- ggplot(n9_oy, aes(Group, Height)) +
  geom_boxplot(aes(fill = Group), outlier.shape = NA, alpha = 0.8, width = 0.6) +
  geom_jitter(width = 0.12, size = 1, alpha = 0.4, colour = "grey20") +
  geom_errorbar(data = n9_se,
                aes(x = Group, ymin = Height_mean - Height_se, ymax = Height_mean + Height_se),
                inherit.aes = FALSE, width = 0.2, linewidth = 0.8) +
  geom_point(data = n9_se, aes(x = Group, y = Height_mean), inherit.aes = FALSE,
             shape = 23, size = 3, fill = "white", stroke = 0.9) +
  geom_signif(comparisons = list(n9_groups),
              annotations = paste0("p = ", signif(t_n9_height$p.value, 2)),
              y_position = max(n9_oy$Height) * 1.05, tip_length = 0.02, textsize = 4) +
  expand_limits(y = max(n9_oy$Height) * 1.12) +
  scale_fill_manual(values = group_cols) +
  labs(x = NULL, y = "Height (mm)") +
  theme_classic(base_size = 12) +
  theme(legend.position = "none")
p_n9_height

p_n9_wwt <- ggplot(n9_oy, aes(Group, Wwt.)) +
  geom_boxplot(aes(fill = Group), outlier.shape = NA, alpha = 0.8, width = 0.6) +
  geom_jitter(width = 0.12, size = 1, alpha = 0.4, colour = "grey20") +
  geom_errorbar(data = n9_se,
                aes(x = Group, ymin = Wwt_mean - Wwt_se, ymax = Wwt_mean + Wwt_se),
                inherit.aes = FALSE, width = 0.2, linewidth = 0.8) +
  geom_point(data = n9_se, aes(x = Group, y = Wwt_mean), inherit.aes = FALSE,
             shape = 23, size = 3, fill = "white", stroke = 0.9) +
  geom_signif(comparisons = list(n9_groups),
              annotations = paste0("p = ", signif(t_n9_wwt$p.value, 2)),
              y_position = max(n9_oy$Wwt.) * 1.05, tip_length = 0.02, textsize = 4) +
  expand_limits(y = max(n9_oy$Wwt.) * 1.12) +
  scale_fill_manual(values = group_cols) +
  labs(x = NULL, y = "Whole wet weight (g)") +
  theme_classic(base_size = 12) +
  theme(legend.position = "none")
p_n9_wwt

plot_grid(p_n9_height, p_n9_wwt, nrow = 1, labels = "AUTO")

########################################################## 26DBWU vs 26DBWD

dbw_groups <- c("26DBWU", "26DBWD")
dbw_oy  <- growth    %>% filter(Group %in% dbw_groups) %>% mutate(Group = factor(Group, levels = dbw_groups))
dbw_rep <- rep_means %>% filter(Group %in% dbw_groups) %>% mutate(Group = factor(Group, levels = dbw_groups))
dbw_se  <- grp_se    %>% filter(Group %in% dbw_groups) %>% mutate(Group = factor(Group, levels = dbw_groups))

# Welch t-tests on replicate means
t_dbw_height <- t.test(Height ~ Group, data = dbw_rep)
t_dbw_wwt    <- t.test(Wwt. ~ Group,   data = dbw_rep)
t_dbw_height
t_dbw_wwt

p_dbw_height <- ggplot(dbw_oy, aes(Group, Height)) +
  geom_boxplot(aes(fill = Group), outlier.shape = NA, alpha = 0.8, width = 0.6) +
  geom_jitter(width = 0.12, size = 1, alpha = 0.4, colour = "grey20") +
  geom_errorbar(data = dbw_se,
                aes(x = Group, ymin = Height_mean - Height_se, ymax = Height_mean + Height_se),
                inherit.aes = FALSE, width = 0.2, linewidth = 0.8) +
  geom_point(data = dbw_se, aes(x = Group, y = Height_mean), inherit.aes = FALSE,
             shape = 23, size = 3, fill = "white", stroke = 0.9) +
  geom_signif(comparisons = list(dbw_groups),
              annotations = paste0("p = ", signif(t_dbw_height$p.value, 2)),
              y_position = max(dbw_oy$Height) * 1.05, tip_length = 0.02, textsize = 4) +
  expand_limits(y = max(dbw_oy$Height) * 1.12) +
  scale_fill_manual(values = group_cols) +
  labs(x = NULL, y = "Height (mm)") +
  theme_classic(base_size = 12) +
  theme(legend.position = "none")

p_dbw_wwt <- ggplot(dbw_oy, aes(Group, Wwt.)) +
  geom_boxplot(aes(fill = Group), outlier.shape = NA, alpha = 0.8, width = 0.6) +
  geom_jitter(width = 0.12, size = 1, alpha = 0.4, colour = "grey20") +
  geom_errorbar(data = dbw_se,
                aes(x = Group, ymin = Wwt_mean - Wwt_se, ymax = Wwt_mean + Wwt_se),
                inherit.aes = FALSE, width = 0.2, linewidth = 0.8) +
  geom_point(data = dbw_se, aes(x = Group, y = Wwt_mean), inherit.aes = FALSE,
             shape = 23, size = 3, fill = "white", stroke = 0.9) +
  geom_signif(comparisons = list(dbw_groups),
              annotations = paste0("p = ", signif(t_dbw_wwt$p.value, 2)),
              y_position = max(dbw_oy$Wwt.) * 1.05, tip_length = 0.02, textsize = 4) +
  expand_limits(y = max(dbw_oy$Wwt.) * 1.12) +
  scale_fill_manual(values = group_cols) +
  labs(x = NULL, y = "Whole wet weight (g)") +
  theme_classic(base_size = 12) +
  theme(legend.position = "none")

plot_grid(p_dbw_height, p_dbw_wwt, nrow = 1, labels = "AUTO")
