# 00_clean.R
# Kaggle: "Factors Affecting Children Anemia Level" (adeolaadesina/factors-affecting-children-anemia-level),
# an extract of the 2018 Nigeria Demographic and Health Survey (NDHS). One row per child under 5;
# mother characteristics repeat across her children.

suppressPackageStartupMessages({library(readr); library(dplyr)})

raw <- read.csv("data/raw/children_anemia.csv", check.names = FALSE, na.strings = "")
stopifnot(ncol(raw) == 17, nrow(raw) == 33924)
names(raw) <- c("age_grp", "residence", "educ", "wealth", "births5", "age_first_birth",
                "hb_mother", "anemia_mother", "bednet", "smokes", "marital", "with_partner",
                "breastfeed", "fever", "hb_child", "anemia_child", "iron")

sev <- c("Not anemic", "Mild", "Moderate", "Severe")

d <- raw |>
  mutate(
    row_id = row_number(),
    # --- reconstructed mother ID ---------------------------------------------------------
    # The file has no mother identifier, but children of the same mother sit in adjacent rows
    # with identical mother-level values. A new run of identical values = a new mother.
    mkey = paste(age_grp, residence, educ, wealth, births5, age_first_birth, hb_mother,
                 bednet, smokes, marital, with_partner, sep = "|"),
    mother_id = cumsum(c(TRUE, mkey[-1] != mkey[-length(mkey)])),
    # --- outcomes (haemoglobin is stored in g/L, i.e. g/dl x 10) -------------------------
    anemia_child  = factor(anemia_child, levels = sev, ordered = TRUE),
    anemia_mother = factor(anemia_mother, levels = sev),
    hb_child_gdl  = hb_child / 10,
    hb_mother_gdl = hb_mother / 10,
    any_anemia_child = as.integer(anemia_child != "Not anemic"),
    # --- covariates -------------------------------------------------------------------------
    wealth    = factor(wealth, levels = c("Poorest", "Poorer", "Middle", "Richer", "Richest")),
    educ      = factor(educ, levels = c("No education", "Primary", "Secondary", "Higher")),
    residence = factor(residence, levels = c("Urban", "Rural")),
    age_grp   = factor(age_grp, levels = c("15-19", "20-24", "25-29", "30-34", "35-39", "40-44", "45-49")),
    mother_age = factor(case_when(age_grp %in% c("15-19", "20-24") ~ "15-24",
                                  age_grp %in% c("25-29", "30-34") ~ "25-34",
                                  TRUE ~ "35-49"), levels = c("25-34", "15-24", "35-49")),
    births5   = factor(pmin(births5, 3), levels = 1:3, labels = c("1", "2", "3+")),
    bednet    = factor(bednet, levels = c("No", "Yes")),
    fever     = factor(ifelse(fever == "Don't know", NA, fever), levels = c("No", "Yes")),
    iron      = factor(ifelse(iron == "Don't know", NA, iron), levels = c("No", "Yes")),
    # DHS codes breastfeeding initiation as 1xx = hours, 2xx = days; "Immediately" and
    # "Hours: 1" are within the first hour. The question is only asked about recent births,
    # so "Not recorded" mostly marks older children (the file has no child age).
    breastfeed = factor(case_when(
      is.na(breastfeed) ~ "Not recorded",
      breastfeed %in% c("Immediately", "Hours: 1") ~ "Within 1 hour",
      grepl("^1[0-9][0-9]$", breastfeed) ~ "Same day (after 1 hour)",
      TRUE ~ "1+ days"),
      levels = c("Within 1 hour", "Same day (after 1 hour)", "1+ days", "Not recorded")),
    tested = !is.na(hb_child)
  ) |>
  select(-mkey)

dir.create("data/processed", showWarnings = FALSE, recursive = TRUE)
write_csv(d, "data/processed/anemia_clean.csv")

runs <- d |> count(mother_id, births5_raw = raw$births5[match(mother_id, d$mother_id)])
cat(sprintf("Children: %d | tested for anemia: %d | reconstructed mothers: %d\n",
            nrow(d), sum(d$tested), n_distinct(d$mother_id)))
cat(sprintf("Reconstructed mothers whose number of children equals 'births in last five years': %.1f%%\n",
            100 * mean(runs$n == runs$births5_raw)))
