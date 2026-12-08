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

########################################################## compare

df <- read.csv("data/spawn/chosen_oysters.csv")

dbwU <- df %>% filter(group == "22DBWU")
dbwD <- df %>% filter(group == "22DBWD")

n9U <- df %>% filter(group == "22N9U")
n9D <- df %>% filter(group == "22N9D")

# compare groups with parametric and nonparametric test
assumption_check <- function(a, b, trait, comparison, alpha = 0.05) {
  x <- na.omit(a[[trait]])
  y <- na.omit(b[[trait]])
  
  # Shapiro-Wilk
  sw_U <- if (length(x) >= 3) shapiro.test(x)$p.value else NA
  sw_D <- if (length(y) >= 3) shapiro.test(y)$p.value else NA
  
  # Levene's test
  long <- data.frame(value = c(x, y),
                     grp = factor(rep(c("U", "D"), c(length(x), length(y)))))
  lev_p <- car::leveneTest(value ~ grp, data = long, center = median)$`Pr(>F)`[1]
  
  normal   <- isTRUE(sw_U > alpha) && isTRUE(sw_D > alpha)
  equalvar <- lev_p > alpha
  
  # Choose and run the test
  if (normal && equalvar) {
    test <- "Student t-test"
    p <- t.test(x, y, var.equal = TRUE)$p.value
  } else if (normal && !equalvar) {
    test <- "Welch t-test"
    p <- t.test(x, y, var.equal = FALSE)$p.value
  } else {
    test <- "Wilcoxon rank-sum"
    p <- wilcox.test(x, y, exact = FALSE)$p.value
  }
  
  data.frame(comparison, trait,
             n_U = length(x), n_D = length(y),
             shapiro_U = sw_U, shapiro_D = sw_D,
             levene_p = lev_p,
             normal = normal, equal_var = equalvar,
             test_used = test, p_value = p)
}

results <- bind_rows(
  assumption_check(dbwU, dbwD, "Height", "DBW: U vs D"),
  assumption_check(dbwU, dbwD, "Weight", "DBW: U vs D"),
  assumption_check(n9U,  n9D,  "Height", "N9: U vs D"),
  assumption_check(n9U,  n9D,  "Weight", "N9: U vs D")
) %>%
  mutate(p_adj_BH = p.adjust(p_value, method = "BH"))

print(results, digits = 3)

# Q-Q plots to eyeball normality alongside Shapiro-Wilk
par(mfrow = c(2, 4))
for (g in list(list(dbwU, "DBW U"), list(dbwD, "DBW D"),
               list(n9U, "N9 U"),   list(n9D, "N9 D"))) {
  for (tr in c("Height", "Weight")) {
    v <- na.omit(g[[1]][[tr]])
    qqnorm(v, main = paste(g[[2]], tr)); qqline(v, col = "red")
  }
}
par(mfrow = c(1, 1))


########################################################## 22N9U vs 22N9D parents

n9p_groups <- c("22N9U", "22N9D")
n9p_oy <- bind_rows(n9U, n9D) %>% mutate(group = factor(group, levels = n9p_groups))
n9p_se <- n9p_oy %>%
  group_by(group) %>%
  summarise(Height_mean = mean(Height, na.rm = TRUE), Height_se = sd(Height, na.rm = TRUE) / sqrt(sum(!is.na(Height))),
            Weight_mean = mean(Weight, na.rm = TRUE), Weight_se = sd(Weight, na.rm = TRUE) / sqrt(sum(!is.na(Weight))),
            .groups = "drop")
n9p_cols  <- setNames(viridisLite::mako(4, begin = 0.25, end = 0.85)[1:2], n9p_groups)
p_n9p_height_val <- results$p_value[results$comparison == "N9: U vs D" & results$trait == "Height"]
p_n9p_weight_val <- results$p_value[results$comparison == "N9: U vs D" & results$trait == "Weight"]

p_n9p_height <- ggplot(n9p_oy, aes(group, Height)) +
  geom_boxplot(aes(fill = group), outlier.shape = NA, alpha = 0.8, width = 0.6) +
  geom_jitter(width = 0.12, size = 1, alpha = 0.4, colour = "grey20") +
  geom_errorbar(data = n9p_se,
                aes(x = group, ymin = Height_mean - Height_se, ymax = Height_mean + Height_se),
                inherit.aes = FALSE, width = 0.2, linewidth = 0.8) +
  geom_point(data = n9p_se, aes(x = group, y = Height_mean), inherit.aes = FALSE,
             shape = 23, size = 3, fill = "white", stroke = 0.9) +
  geom_signif(comparisons = list(n9p_groups),
              annotations = paste0("p = ", signif(p_n9p_height_val, 2)),
              y_position = max(n9p_oy$Height, na.rm = TRUE) * 1.05, tip_length = 0.02, textsize = 4) +
  expand_limits(y = max(n9p_oy$Height, na.rm = TRUE) * 1.12) +
  scale_fill_manual(values = n9p_cols) +
  labs(x = NULL, y = "Height (mm)") +
  theme_classic(base_size = 12) +
  theme(legend.position = "none")

p_n9p_weight <- ggplot(n9p_oy, aes(group, Weight)) +
  geom_boxplot(aes(fill = group), outlier.shape = NA, alpha = 0.8, width = 0.6) +
  geom_jitter(width = 0.12, size = 1, alpha = 0.4, colour = "grey20") +
  geom_errorbar(data = n9p_se,
                aes(x = group, ymin = Weight_mean - Weight_se, ymax = Weight_mean + Weight_se),
                inherit.aes = FALSE, width = 0.2, linewidth = 0.8) +
  geom_point(data = n9p_se, aes(x = group, y = Weight_mean), inherit.aes = FALSE,
             shape = 23, size = 3, fill = "white", stroke = 0.9) +
  geom_signif(comparisons = list(n9p_groups),
              annotations = paste0("p = ", signif(p_n9p_weight_val, 2)),
              y_position = max(n9p_oy$Weight, na.rm = TRUE) * 1.05, tip_length = 0.02, textsize = 4) +
  expand_limits(y = max(n9p_oy$Weight, na.rm = TRUE) * 1.12) +
  scale_fill_manual(values = n9p_cols) +
  labs(x = NULL, y = "Whole wet weight (g)") +
  theme_classic(base_size = 12) +
  theme(legend.position = "none")

########################################################## 22DBWU vs 22DBWD parents

dbwp_groups <- c("22DBWU", "22DBWD")
dbwp_oy <- bind_rows(dbwU, dbwD) %>% mutate(group = factor(group, levels = dbwp_groups))
dbwp_se <- dbwp_oy %>%
  group_by(group) %>%
  summarise(Height_mean = mean(Height, na.rm = TRUE), Height_se = sd(Height, na.rm = TRUE) / sqrt(sum(!is.na(Height))),
            Weight_mean = mean(Weight, na.rm = TRUE), Weight_se = sd(Weight, na.rm = TRUE) / sqrt(sum(!is.na(Weight))),
            .groups = "drop")
dbwp_cols <- setNames(viridisLite::mako(4, begin = 0.25, end = 0.85)[3:4], dbwp_groups)
p_dbwp_height_val <- results$p_value[results$comparison == "DBW: U vs D" & results$trait == "Height"]
p_dbwp_weight_val <- results$p_value[results$comparison == "DBW: U vs D" & results$trait == "Weight"]

p_dbwp_height <- ggplot(dbwp_oy, aes(group, Height)) +
  geom_boxplot(aes(fill = group), outlier.shape = NA, alpha = 0.8, width = 0.6) +
  geom_jitter(width = 0.12, size = 1, alpha = 0.4, colour = "grey20") +
  geom_errorbar(data = dbwp_se,
                aes(x = group, ymin = Height_mean - Height_se, ymax = Height_mean + Height_se),
                inherit.aes = FALSE, width = 0.2, linewidth = 0.8) +
  geom_point(data = dbwp_se, aes(x = group, y = Height_mean), inherit.aes = FALSE,
             shape = 23, size = 3, fill = "white", stroke = 0.9) +
  geom_signif(comparisons = list(dbwp_groups),
              annotations = paste0("p = ", signif(p_dbwp_height_val, 2)),
              y_position = max(dbwp_oy$Height, na.rm = TRUE) * 1.05, tip_length = 0.02, textsize = 4) +
  expand_limits(y = max(dbwp_oy$Height, na.rm = TRUE) * 1.12) +
  scale_fill_manual(values = dbwp_cols) +
  labs(x = NULL, y = "Height (mm)") +
  theme_classic(base_size = 12) +
  theme(legend.position = "none")

p_dbwp_weight <- ggplot(dbwp_oy, aes(group, Weight)) +
  geom_boxplot(aes(fill = group), outlier.shape = NA, alpha = 0.8, width = 0.6) +
  geom_jitter(width = 0.12, size = 1, alpha = 0.4, colour = "grey20") +
  geom_errorbar(data = dbwp_se,
                aes(x = group, ymin = Weight_mean - Weight_se, ymax = Weight_mean + Weight_se),
                inherit.aes = FALSE, width = 0.2, linewidth = 0.8) +
  geom_point(data = dbwp_se, aes(x = group, y = Weight_mean), inherit.aes = FALSE,
             shape = 23, size = 3, fill = "white", stroke = 0.9) +
  geom_signif(comparisons = list(dbwp_groups),
              annotations = paste0("p = ", signif(p_dbwp_weight_val, 2)),
              y_position = max(dbwp_oy$Weight, na.rm = TRUE) * 1.05, tip_length = 0.02, textsize = 4) +
  expand_limits(y = max(dbwp_oy$Weight, na.rm = TRUE) * 1.12) +
  scale_fill_manual(values = dbwp_cols) +
  labs(x = NULL, y = "Whole wet weight (g)") +
  theme_classic(base_size = 12) +
  theme(legend.position = "none")

p_parents_UvsD <- plot_grid(p_n9p_height, p_n9p_weight, p_dbwp_height, p_dbwp_weight,
                            nrow = 2, labels = "AUTO")
p_parents_UvsD