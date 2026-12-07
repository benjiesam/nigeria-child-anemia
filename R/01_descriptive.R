# 01_descriptive.R
# Who was tested, how common is child anemia, and how does severity vary by household and mother?

suppressPackageStartupMessages({library(readr); library(dplyr); library(tidyr); library(ggplot2)})
source("R/theme.R")

d <- read_csv("data/processed/anemia_clean.csv", show_col_types = FALSE)
sev <- c("Not anemic", "Mild", "Moderate", "Severe")
SEV_COLS <- c("Not anemic" = "#84b9f3", "Mild" = "#338ced", "Moderate" = "#1b64be", "Severe" = "#0e3d7e")

# ---- 1. selection: how do tested children differ from untested ones? ----
sel_vars <- c("wealth", "educ", "residence", "mother_age", "breastfeed")
selection <- bind_rows(lapply(sel_vars, function(v) {
  d |> count(tested, level = .data[[v]]) |> group_by(tested) |> mutate(pct = 100 * n / sum(n)) |>
    ungroup() |> select(-n) |>
    pivot_wider(names_from = tested, values_from = pct, names_prefix = "tested_") |>
    mutate(variable = v, .before = 1)
})) |> mutate(diff_pp = tested_TRUE - tested_FALSE)
write_csv(selection, "output/selection_tested_vs_untested.csv")

# ---- 2. prevalence ----
t <- d |> filter(tested)
prev <- t |> count(anemia_child) |> mutate(pct = 100 * n / sum(n))
any_prev <- mean(t$any_anemia_child)
# clustered (by mother) 95% CI for any-anemia prevalence via bootstrap over mothers
set.seed(2026)
moms <- split(seq_len(nrow(t)), t$mother_id)
boot <- replicate(2000, { idx <- unlist(moms[sample(length(moms), replace = TRUE)], use.names = FALSE)
                          mean(t$any_anemia_child[idx]) })
prev_summary <- tibble(children_tested = nrow(t), mothers = length(moms),
                       any_anemia_pct = 100 * any_prev,
                       lo = 100 * quantile(boot, .025), hi = 100 * quantile(boot, .975),
                       mean_hb_gdl = mean(t$hb_child_gdl))
write_csv(prev, "output/prevalence_by_severity.csv")
write_csv(prev_summary, "output/prevalence_summary.csv")

# ---- 3. severity by group (small multiples) ----
grp_tab <- function(v, label) t |> filter(!is.na(.data[[v]])) |>
  count(level = as.character(.data[[v]]), anemia_child) |>
  group_by(level) |> mutate(pct = 100 * n / sum(n), group_n = sum(n)) |> ungroup() |>
  mutate(panel = label)
by_grp <- bind_rows(
  grp_tab("wealth", "Household wealth"),
  grp_tab("educ", "Mother's education"),
  grp_tab("anemia_mother", "Mother's anemia"),
  grp_tab("residence", "Residence"))
write_csv(by_grp, "output/severity_by_group.csv")

lvl_order <- c("Poorest", "Poorer", "Middle", "Richer", "Richest",
               "No education", "Primary", "Secondary", "Higher",
               "Not anemic", "Mild", "Moderate", "Severe", "Rural", "Urban")
pd <- by_grp |>
  mutate(level_lab = paste0(level, "  (n=", format(group_n, big.mark = ","), ")"),
         ord = match(level, lvl_order) + 100 * match(panel, unique(panel)),
         panel = factor(panel, levels = unique(panel)),
         anemia_child = factor(anemia_child, levels = rev(sev)))
pd$level_lab <- factor(pd$level_lab, levels = rev(unique(pd$level_lab[order(pd$ord)])))
any_lab <- pd |> filter(anemia_child != "Not anemic") |> group_by(panel, level_lab) |>
  summarise(any = sum(pct), .groups = "drop")

p1 <- ggplot(pd, aes(pct, level_lab, fill = anemia_child)) +
  geom_col(width = 0.72, colour = "white", linewidth = 0.5) +
  geom_text(data = any_lab, aes(x = 101, y = level_lab, label = sprintf("%.0f%%", any)),
            inherit.aes = FALSE, hjust = 0, size = 3, colour = TEXT_2) +
  facet_grid(panel ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_manual(values = SEV_COLS, breaks = sev, name = NULL) +
  scale_x_continuous(limits = c(0, 109), breaks = seq(0, 100, 25), labels = function(x) paste0(x, "%"),
                     expand = c(0, 0)) +
  labs(title = "Child anemia falls with wealth and education, and tracks the mother's anemia",
       subtitle = sprintf("Severity among %s tested children aged 6-59 months, Nigeria DHS 2018. Number at right = share with any anemia.\nOverall: %.1f%% anemic (95%% CI %.1f to %.1f, bootstrap over mothers). Unweighted.",
                          format(nrow(t), big.mark = ","), prev_summary$any_anemia_pct, prev_summary$lo, prev_summary$hi),
       x = NULL, y = NULL,
       caption = "WHO cut-offs (g/dl): <11 anemic; 10-10.9 mild; 7-9.9 moderate; <7 severe. Source: Kaggle, Factors Affecting Children Anemia Level (NDHS 2018).") +
  theme_report() +
  theme(legend.position = "top", legend.justification = "left", panel.grid.major.y = element_blank(),
        strip.placement = "outside", strip.text.y.left = element_text(angle = 0, face = "bold", hjust = 1, colour = TEXT_1),
        axis.text.y = element_text(size = 8.5))
ggsave("figures/01_severity_by_group.png", p1, width = 9.5, height = 7.5, dpi = 200, bg = "white")

# ---- 4. child vs mother haemoglobin (binned means) ----
hb <- t |> filter(!is.na(hb_mother_gdl), hb_mother_gdl >= 6, hb_mother_gdl <= 16) |>
  mutate(bin = cut(hb_mother_gdl, breaks = seq(6, 16, 0.5), include.lowest = TRUE, right = FALSE)) |>
  group_by(bin) |>
  summarise(mother = mean(hb_mother_gdl), child = mean(hb_child_gdl), n = n(),
            se = sd(hb_child_gdl) / sqrt(n()), .groups = "drop") |> filter(n >= 30)
r_hb <- with(t, cor(hb_child_gdl, hb_mother_gdl, use = "complete.obs"))
write_csv(hb, "output/child_hb_by_mother_hb.csv")
p2 <- ggplot(hb, aes(mother, child)) +
  geom_hline(yintercept = 11, colour = "#bbbbbb", linetype = "dashed") +
  geom_errorbar(aes(ymin = child - 1.96 * se, ymax = child + 1.96 * se), width = 0, colour = SERIES_1, linewidth = 0.8) +
  geom_line(colour = SERIES_1, linewidth = 1) +
  geom_point(colour = SERIES_1, size = 2.4) +
  annotate("text", x = 6.3, y = 11.08, label = "child anemia threshold (11 g/dl)", hjust = 0, size = 3, colour = TEXT_2) +
  labs(title = "Children of anemic mothers have lower haemoglobin",
       subtitle = sprintf("Mean child haemoglobin by mother's haemoglobin (0.5 g/dl bins, n >= 30 each; 95%% CI). Pearson r = %.2f, n = %s pairs.",
                          r_hb, format(sum(!is.na(t$hb_mother_gdl)), big.mark = ",")),
       x = "Mother's haemoglobin (g/dl)", y = "Child's haemoglobin (g/dl)",
       caption = "CIs ignore clustering of siblings. Source: Kaggle, Factors Affecting Children Anemia Level (NDHS 2018).") +
  theme_report()
ggsave("figures/02_child_vs_mother_hb.png", p2, width = 8.5, height = 5.2, dpi = 200, bg = "white")

print(prev_summary); print(prev)
print(selection |> filter(abs(diff_pp) > 3), n = 30)
cat(sprintf("child-mother Hb correlation: %.3f\n", r_hb))
