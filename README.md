# Child anemia in Nigeria: how a mother's anemia, wealth and illness relate to severity

A reproducible R analysis of anemia severity among **10,182 children** tested in the **2018 Nigeria Demographic and Health Survey (NDHS)**, using the Kaggle dataset **Factors Affecting Children Anemia Level** ([adeolaadesina/factors-affecting-children-anemia-level](https://www.kaggle.com/datasets/adeolaadesina/factors-affecting-children-anemia-level); Open Database Licence).

Anemia severity is ordered (not anemic < mild < moderate < severe), so the main model is a **proportional-odds (cumulative logit) regression**. The project then tests that model's assumption, accounts for siblings sharing a mother, and checks whether selection into testing or the missing child age could explain the results.

## Key findings

| | Result |
|---|---|
| Burden | **68.8%** of tested children are anemic (95% CI 67.8 to 69.8, bootstrap over mothers): 27.0% mild, 38.6% moderate, 3.2% severe. Published weighted estimates for the same survey are about 68%, so this extract looks faithful. |
| Mother's anemia | The strongest correlate. Compared with children of non-anemic mothers, the adjusted odds of being in a more severe category are **1.45** (mild), **1.97** (moderate) and **3.76** (severe maternal anemia; 95% CI 2.82 to 5.18). Each +1 g/dl of the mother's haemoglobin goes with 19% lower odds (OR 0.81, 0.79 to 0.83). In g/dl, children of severely anemic mothers have **1.1 g/dl** less haemoglobin. |
| Wealth and education | Children in the richest households (OR **0.48**, 0.40 to 0.55) and of mothers with higher education (OR **0.53**, 0.45 to 0.62) are much less likely to be in a more severe category, even after adjusting for each other. |
| Severe anemia is different | The proportional-odds assumption fails for wealth, education and residence (likelihood-ratio p < 0.01). Their protection is far stronger against **severe** anemia: richest OR **0.24** and higher education OR **0.16** at the severe cut-point, versus about 0.5 for any anemia. Rural residence shows no link with mild or moderate anemia but **1.75** times the odds of severe anemia. A single odds ratio hides this. |
| Illness and fertility | Recent fever (OR **1.52**) and closely spaced births (3+ births in five years, OR **1.72**) are associated with more severe anemia. Bed-net ownership and iron supplementation show no independent association. |
| Robustness | Results barely move when tested children are reweighted to resemble all 33,924 children (inverse-probability weights), or when the analysis is restricted to younger children (those with breastfeeding recorded). Accounting for siblings changes standard errors by only -6% to +19%. |

**Bottom line.** Child anemia in Nigeria is concentrated among children of anemic, poorer and less educated mothers, and those social gradients are steepest for the most dangerous, severe form. The strong mother-child link points toward treating anemia as a household problem (maternal nutrition, malaria, birth spacing), although this cross-sectional data cannot establish cause.

## Figures

![Severity by group](figures/01_severity_by_group.png)

![Child vs mother haemoglobin](figures/02_child_vs_mother_hb.png)

![Odds ratios](figures/03_odds_ratios.png)

![Proportional-odds check](figures/04_po_check.png)

## Methods

**Data.** 33,924 children under five (one row per child), of whom 10,182 had haemoglobin measured. Haemoglobin is stored in g/L. Child anemia uses WHO cut-offs (g/dl): below 11 anemic; 10 to 10.9 mild; 7 to 9.9 moderate; below 7 severe. Mother's anemia uses the survey's own categories, which apply different cut-offs to pregnant women (pregnancy itself is not in the file).

**Reconstructed mothers.** The file has no mother identifier, but a mother's children sit in adjacent rows with identical mother-level values. Grouping these runs gives 21,755 mothers; for **99.8%** of them the number of children equals the recorded "births in last five years", which validates the reconstruction. Among tested children, 5,207 have a tested sibling.

**Main model.** Proportional-odds regression (`ordinal::clm`) of child anemia severity on mother's anemia, wealth quintile, mother's education, residence, mother's age, births in the last five years, fever in the last two weeks, household bed net, timing of breastfeeding initiation and iron supplementation (n = 10,029 complete cases, 7,369 mothers; 153 dropped). Confidence intervals come from **400 cluster-bootstrap resamples of mothers**, so siblings are resampled together.

**Assumption check.** Likelihood-ratio nominal tests for each term, plus separate logistic regressions at each cut-point (any anemia, moderate or worse, severe) with mother-clustered standard errors.

**Sensitivity.** (i) Mother's haemoglobin as a continuous term; (ii) linear model for child haemoglobin with mother-clustered SEs; (iii) model without the iron term; (iv) inverse-probability-of-testing weights, estimated from characteristics known for all 33,924 children and trimmed at the 99th percentile (weights 0.63 to 2.19, effective sample 9,781); (v) restriction to children with breastfeeding initiation recorded.

## Limitations

- **No survey weights, strata or clusters.** The Kaggle extract drops the DHS design variables, so estimates are unweighted and standard errors ignore the survey's cluster sampling (they account only for siblings). Prevalence is close to the published weighted figure, but design-based inference is not possible here.
- **No child age.** Anemia is highest at 6 to 23 months. The "breastfeeding not recorded" category, asked mainly about recent births, acts as a rough age proxy (OR 0.54). Restricting to children with it recorded leaves the main results unchanged, but residual confounding by age remains.
- **Selection into testing.** Haemoglobin was measured in a subsample, and tested children come from richer, more urban and more educated households (for example 38% vs 48% with no maternal education). Reweighting changes little, but only for characteristics in the file.
- **Mother reconstruction is inferred.** Two different mothers with identical characteristics in adjacent rows would be merged; the 0.2% mismatch with recorded births bounds how often this happens.
- **Cross-sectional associations.** Iron supplementation in particular cannot be read causally: children may receive iron because they are anemic. Malaria and sickle-cell status, major causes of anemia in Nigeria, are not in the file.

## Reproduce

Requires R (≥ 4.3) with `readr`, `dplyr`, `tidyr`, `ggplot2`, `ordinal`, `sandwich`, `lmtest`.

```r
# from the repository root (the bootstrap takes about 2 minutes)
source("R/run_all.R")
```

```
data/raw/        children_anemia.csv (Kaggle file, 33,924 rows x 17 columns)
data/processed/  anemia_clean.csv (created by 00_clean.R; not committed)
R/               00_clean, 01_descriptive, 02_models, 03_robustness, theme, run_all
output/          every table behind the numbers above (CSV) and sessionInfo.txt
figures/         PNG figures
```

**Data integrity.** The Kaggle download was decompressed and fingerprinted (a rolling hash over every normalised row). `data/raw/children_anemia.csv` reproduces that fingerprint exactly: hash 854453664 over 33,924 rows.

## Data credit

Adeola Adesina, *Factors Affecting Children Anemia Level*, Kaggle, 2023 (Open Database Licence). Underlying data: National Population Commission (NPC) [Nigeria] and ICF, *Nigeria Demographic and Health Survey 2018*. Use of DHS microdata for research normally requires registration with The DHS Program.

Author: Benjamin Sam

## AI use

I used AI coding tools (Claude, by Anthropic) to write much of the R code and this README, and I checked each result against the data myself.
