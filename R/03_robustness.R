# 03_robustness.R
# Two threats the main model cannot rule out:
#  (1) Selection: only 10,182 of 33,924 children were tested, and tested children come from richer,
#      more urban, more educated households. Inverse-probability-of-testing weights (IPW), estimated
#      from characteristics known for every child, reweight the tested sample toward all children.
#  (2) No child age in the file: anemia peaks at 6-23 months. "Breastfeeding not recorded" mostly
#      marks older children, so refit among children with breastfeeding recorded (a younger,
#      more age-homogeneous group) and see whether the mother's-anemia association moves.

suppressPackageStartupMessages({library(readr); library(dplyr); library(tidyr); library(ordinal)})
set.seed(2026)
sev <- c("Not anemic", "Mild", "Moderate", "Severe")

all <- read_csv("data/processed/anemia_clean.csv", show_col_types = FALSE) |>
  mutate(across(c(wealth, educ, residence, mother_age, births5, bednet, marital, age_grp), factor))

# ---- (1) IPW for being tested ----
ps_mod <- glm(tested ~ wealth + educ + residence + age_grp + births5 + bednet + marital + breastfeed,
              data = all, family = binomial)
all$p_test <- fitted(ps_mod)
all$ipw <- ifelse(all$tested, mean(all$tested) / all$p_test, NA)     # stabilised weights
ipw_summary <- all |> filter(tested) |>
  summarise(min = min(ipw), p01 = quantile(ipw, .01), median = median(ipw), p99 = quantile(ipw, .99), max = max(ipw),
            ess = sum(ipw)^2 / sum(ipw^2), n = n())
w_cap <- quantile(all$ipw, 0.99, na.rm = TRUE)                        # trim extreme weights
all$ipw_t <- pmin(all$ipw, w_cap)

t <- all |> filter(tested) |>
  mutate(anemia_child = factor(anemia_child, levels = sev, ordered = TRUE),
         anemia_mother = factor(anemia_mother, levels = sev),
         wealth = relevel(factor(wealth, levels = c("Poorest", "Poorer", "Middle", "Richer", "Richest")), "Poorest"),
         educ = factor(educ, levels = c("No education", "Primary", "Secondary", "Higher")),
         residence = factor(residence, levels = c("Urban", "Rural")),
         mother_age = factor(mother_age, levels = c("25-34", "15-24", "35-49")),
         births5 = factor(births5, levels = c("1", "2", "3+")),
         bednet = factor(bednet, levels = c("No", "Yes")),
         fever = factor(fever, levels = c("No", "Yes")), iron = factor(iron, levels = c("No", "Yes")),
         breastfeed = factor(breastfeed, levels = c("Within 1 hour", "Same day (after 1 hour)", "1+ days", "Not recorded")))

prev <- tibble(
  estimate = c("Unweighted (tested children)", "IPW: reweighted to all children in file"),
  any_anemia_pct = c(100 * mean(t$any_anemia_child), 100 * weighted.mean(t$any_anemia_child, t$ipw_t)),
  severe_pct = c(100 * mean(t$anemia_child == "Severe"), 100 * weighted.mean(t$anemia_child == "Severe", t$ipw_t)))
write_csv(prev, "output/robust_prevalence_ipw.csv")
write_csv(ipw_summary, "output/ipw_weight_summary.csv")

covs <- c("anemia_mother", "wealth", "educ", "residence", "mother_age", "births5", "fever", "bednet", "breastfeed", "iron")
m <- t |> drop_na(anemia_child, all_of(covs))
f <- as.formula(paste("anemia_child ~", paste(covs, collapse = " + ")))
or_of <- function(fit, lbl) { b <- coef(fit); b <- b[!grepl("\\|", names(b))]
  se <- sqrt(diag(vcov(fit)))[names(b)]
  tibble(model = lbl, term = names(b), OR = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), n = nobs(fit)) }
fit_main <- clm(f, data = m)
fit_ipw  <- clm(f, data = m, weights = ipw_t)
# (2) restricted to children with breastfeeding recorded (younger children)
m_young <- m |> filter(breastfeed != "Not recorded") |> mutate(breastfeed = droplevels(breastfeed))
fit_young <- clm(f, data = m_young)
res <- bind_rows(or_of(fit_main, "Main (unweighted)"),
                 or_of(fit_ipw, "IPW-weighted (trimmed at 99th pct)"),
                 or_of(fit_young, "Breastfeeding recorded only (younger children)"))
write_csv(res, "output/robust_models.csv")

key <- c("anemia_motherMild", "anemia_motherModerate", "anemia_motherSevere", "wealthRichest", "educHigher", "feverYes", "births53+")
print(ipw_summary); print(prev)
print(res |> filter(term %in% key) |> mutate(across(c(OR, lo, hi), ~ round(.x, 2))) |>
        select(model, term, OR, lo, hi, n) |> arrange(term, model), n = 40)
