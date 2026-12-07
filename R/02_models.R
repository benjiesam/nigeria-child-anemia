# 02_models.R
# Proportional-odds (cumulative logit) model for child anemia severity
# (Not anemic < Mild < Moderate < Severe), with:
#   - confidence intervals from a cluster bootstrap over reconstructed mothers (siblings share a mother);
#   - a check of the proportional-odds assumption (nominal tests + separate cut-point logits);
#   - sensitivity models (no iron term; mother's Hb as continuous; linear model for child Hb).

suppressPackageStartupMessages({library(readr); library(dplyr); library(tidyr); library(ggplot2)
  library(ordinal); library(sandwich); library(lmtest)})
source("R/theme.R")
set.seed(2026)

sev <- c("Not anemic", "Mild", "Moderate", "Severe")
d <- read_csv("data/processed/anemia_clean.csv", show_col_types = FALSE) |>
  filter(tested) |>
  mutate(anemia_child = factor(anemia_child, levels = sev, ordered = TRUE),
         anemia_mother = factor(anemia_mother, levels = sev),
         wealth = factor(wealth, levels = c("Poorest", "Poorer", "Middle", "Richer", "Richest")),
         educ = factor(educ, levels = c("No education", "Primary", "Secondary", "Higher")),
         residence = factor(residence, levels = c("Urban", "Rural")),
         mother_age = factor(mother_age, levels = c("25-34", "15-24", "35-49")),
         births5 = factor(births5, levels = c("1", "2", "3+")),
         bednet = factor(bednet, levels = c("No", "Yes")),
         fever = factor(fever, levels = c("No", "Yes")),
         iron = factor(iron, levels = c("No", "Yes")),
         breastfeed = factor(breastfeed, levels = c("Within 1 hour", "Same day (after 1 hour)", "1+ days", "Not recorded")))

covs <- c("anemia_mother", "wealth", "educ", "residence", "mother_age", "births5", "fever", "bednet", "breastfeed", "iron")
m <- d |> select(mother_id, anemia_child, hb_child_gdl, hb_mother_gdl, all_of(covs)) |> drop_na(anemia_child, all_of(covs))
sample_info <- tibble(tested = nrow(d), analysed = nrow(m), dropped = nrow(d) - nrow(m), mothers = n_distinct(m$mother_id))
write_csv(sample_info, "output/model_sample.csv")

f_main <- as.formula(paste("anemia_child ~", paste(covs, collapse = " + ")))
fit <- clm(f_main, data = m, link = "logit")
beta <- coef(fit)[!grepl("\\|", names(coef(fit)))]

# ---- cluster bootstrap over mothers ----
moms <- split(seq_len(nrow(m)), m$mother_id)
B <- 400
boot <- t(replicate(B, {
  idx <- unlist(moms[sample(length(moms), replace = TRUE)], use.names = FALSE)
  b <- tryCatch(coef(clm(f_main, data = m[idx, ], link = "logit")), error = function(e) rep(NA, length(coef(fit))))
  b[names(beta)]
}))
or_tab <- tibble(term = names(beta), log_or = unname(beta),
                 se_model = sqrt(diag(vcov(fit)))[names(beta)],
                 se_cluster_boot = apply(boot, 2, sd, na.rm = TRUE),
                 lo = apply(boot, 2, quantile, .025, na.rm = TRUE),
                 hi = apply(boot, 2, quantile, .975, na.rm = TRUE)) |>
  mutate(OR = exp(log_or), OR_lo = exp(lo), OR_hi = exp(hi),
         p_boot = 2 * pnorm(-abs(log_or / se_cluster_boot)),
         se_inflation = se_cluster_boot / se_model)
write_csv(or_tab, "output/po_model_odds_ratios.csv")

# ---- proportional-odds check ----
nt <- nominal_test(fit)
po_tests <- tibble(term = rownames(nt), df = nt$Df, LRT = nt$LRT, p = nt$`Pr(>Chi)`) |> filter(!is.na(LRT))
write_csv(po_tests, "output/po_assumption_tests.csv")

cut_fit <- function(k, lbl) {
  mm <- m; mm$y_cut <- as.integer(m$anemia_child >= sev[k])
  g <- glm(update(f_main, y_cut ~ .), data = mm, family = binomial)
  ct <- coeftest(g, vcov = vcovCL(g, cluster = mm$mother_id))
  tibble(cut = lbl, term = names(beta), log_or = ct[names(beta), 1], se = ct[names(beta), 2])
}
cuts <- bind_rows(cut_fit(2, ">= Mild"), cut_fit(3, ">= Moderate"), cut_fit(4, "Severe"))
write_csv(cuts, "output/cutpoint_logits.csv")

# ---- sensitivity models ----
fit_noiron <- clm(update(f_main, . ~ . - iron), data = m)
f_hbm <- update(f_main, . ~ . - anemia_mother + hb_mother_gdl)
m2 <- m |> filter(!is.na(hb_mother_gdl))
fit_hbm <- clm(f_hbm, data = m2)
lm_hb <- lm(update(f_main, hb_child_gdl ~ .), data = m)
ct_lm <- coeftest(lm_hb, vcov = vcovCL(lm_hb, cluster = m$mother_id))
sens <- bind_rows(
  tibble(model = "Main PO model", term = names(beta), est = exp(beta), scale = "OR"),
  tibble(model = "PO without iron term", term = names(coef(fit_noiron))[!grepl("\\|", names(coef(fit_noiron)))],
         est = exp(coef(fit_noiron)[!grepl("\\|", names(coef(fit_noiron)))]), scale = "OR"),
  tibble(model = "PO with mother Hb (per +1 g/dl)", term = "hb_mother_gdl", est = exp(coef(fit_hbm)["hb_mother_gdl"]), scale = "OR"),
  tibble(model = "Linear model for child Hb (g/dl)", term = rownames(ct_lm)[-1], est = ct_lm[-1, 1], scale = "g/dl difference",
         lo = ct_lm[-1, 1] - 1.96 * ct_lm[-1, 2], hi = ct_lm[-1, 1] + 1.96 * ct_lm[-1, 2]))
write_csv(sens, "output/sensitivity_models.csv")
b_hbm <- coef(fit_hbm)["hb_mother_gdl"]; se_hbm <- sqrt(vcov(fit_hbm)["hb_mother_gdl", "hb_mother_gdl"])
hbm_ci <- exp(b_hbm + c(-1.96, 1.96) * se_hbm)
write_csv(tibble(term = "hb_mother_gdl (per +1 g/dl)", OR = exp(b_hbm), lo = hbm_ci[1], hi = hbm_ci[2], n = nrow(m2)), "output/mother_hb_continuous.csv")

# ---- figure: forest plot ----
lab <- c(
  "anemia_motherMild" = "Mother: mild anemia", "anemia_motherModerate" = "Mother: moderate anemia",
  "anemia_motherSevere" = "Mother: severe anemia",
  "wealthPoorer" = "Wealth: poorer", "wealthMiddle" = "Wealth: middle", "wealthRicher" = "Wealth: richer",
  "wealthRichest" = "Wealth: richest",
  "educPrimary" = "Education: primary", "educSecondary" = "Education: secondary", "educHigher" = "Education: higher",
  "residenceRural" = "Rural residence", "mother_age15-24" = "Mother aged 15-24", "mother_age35-49" = "Mother aged 35-49",
  "births52" = "2 births in last 5 years", "births53+" = "3+ births in last 5 years",
  "feverYes" = "Fever in last 2 weeks", "bednetYes" = "Household has bed net",
  "breastfeedSame day (after 1 hour)" = "Breastfed same day (vs within 1 h)",
  "breastfeed1+ days" = "Breastfed after 1+ days", "breastfeedNot recorded" = "Breastfeeding not recorded",
  "ironYes" = "Taking iron supplements")
grp <- c(rep("Mother's anemia (ref: none)", 3), rep("Household wealth (ref: poorest)", 4),
         rep("Mother's education (ref: none)", 3), rep("Other", 11))
names(grp) <- names(lab)
pd <- or_tab |> mutate(label = factor(lab[term], levels = rev(lab)), group = factor(grp[term], levels = unique(grp)),
                       sig = ifelse(OR_lo > 1 | OR_hi < 1, "CI excludes 1", "CI includes 1"))
p3 <- ggplot(pd, aes(OR, label)) +
  geom_vline(xintercept = 1, colour = "#bbbbbb") +
  geom_segment(aes(x = OR_lo, xend = OR_hi, yend = label, colour = sig), linewidth = 1) +
  geom_point(aes(colour = sig), size = 2.6) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y") +
  scale_x_log10(breaks = c(0.25, 0.5, 0.75, 1, 1.5, 2, 3)) +
  scale_colour_manual(values = c("CI excludes 1" = SERIES_1, "CI includes 1" = "#9a9a9a"), name = NULL) +
  labs(title = "A mother's anemia is the strongest correlate of her child's, ahead of wealth and education",
       subtitle = sprintf("Proportional-odds model: odds of a child being in a MORE severe anemia category. n = %s children, %s mothers.\n95%% CIs from %d cluster-bootstrap resamples of mothers (siblings resampled together). All terms adjusted for each other.",
                          format(nrow(m), big.mark = ","), format(sample_info$mothers, big.mark = ","), B),
       x = "Adjusted odds ratio (log scale)", y = NULL,
       caption = "Associations, not causal effects. Iron supplementation cannot be read causally: children may be given iron because they are anemic. Source: Kaggle / NDHS 2018.") +
  theme_report() +
  theme(legend.position = "top", legend.justification = "left",
        strip.text.y = element_text(angle = 0, hjust = 0, face = "bold", colour = TEXT_1), panel.spacing = unit(0.6, "lines"))
ggsave("figures/03_odds_ratios.png", p3, width = 10, height = 8.5, dpi = 200, bg = "white")

# ---- figure: PO check for the key predictors ----
key <- c("anemia_motherModerate", "anemia_motherSevere", "wealthRichest", "educHigher", "feverYes", "ironYes")
pc <- cuts |> filter(term %in% key) |>
  mutate(OR = exp(log_or), lo = exp(log_or - 1.96 * se), hi = exp(log_or + 1.96 * se),
         label = factor(lab[term], levels = lab[key]), cut = factor(cut, levels = c(">= Mild", ">= Moderate", "Severe")))
po_line <- or_tab |> filter(term %in% key) |> mutate(label = factor(lab[term], levels = lab[key]))
p4 <- ggplot(pc, aes(cut, OR)) +
  geom_hline(yintercept = 1, colour = "#bbbbbb") +
  geom_hline(data = po_line, aes(yintercept = OR), colour = SERIES_2, linetype = "dashed") +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, colour = SERIES_1, linewidth = 0.9) +
  geom_point(colour = SERIES_1, size = 2.6) +
  facet_wrap(~ label, nrow = 2) +
  scale_y_log10() +
  labs(title = "Wealth and education protect most against SEVERE anemia; one odds ratio hides that",
       subtitle = "Blue: odds ratio from separate logistic regressions at each cut-point (95% CI, clustered by mother).\nOrange dashed: single odds ratio from the proportional-odds model. If the assumption held, blue points would sit on the line.",
       x = "Outcome cut-point", y = "Odds ratio (log scale)",
       caption = "Source: Kaggle / NDHS 2018. Full likelihood-ratio tests in output/po_assumption_tests.csv.") +
  theme_report() + theme(strip.text = element_text(face = "bold", colour = TEXT_1))
ggsave("figures/04_po_check.png", p4, width = 9.5, height = 6.2, dpi = 200, bg = "white")

print(sample_info)
print(or_tab |> transmute(term, OR = round(OR, 2), lo = round(OR_lo, 2), hi = round(OR_hi, 2), p_boot = signif(p_boot, 2), se_inflation = round(se_inflation, 2)), n = 30)
print(po_tests |> mutate(across(where(is.numeric), ~ signif(.x, 3))))
cat(sprintf("Mother Hb model: OR per +1 g/dl = %.3f (%.3f to %.3f), n = %d\n", exp(coef(fit_hbm)["hb_mother_gdl"]), hbm_ci[1], hbm_ci[2], nrow(m2)))
print(round(ct_lm[c("anemia_motherSevere", "wealthRichest", "feverYes", "ironYes"), ], 3))
