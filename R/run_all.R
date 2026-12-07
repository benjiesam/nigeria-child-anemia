# run_all.R - rebuild every output and figure from data/raw/children_anemia.csv
# Run from the repository root:  Rscript R/run_all.R   (the cluster bootstrap takes ~2 minutes)
for (dd in c("output", "figures")) dir.create(dd, showWarnings = FALSE)
for (s in c("R/00_clean.R", "R/01_descriptive.R", "R/02_models.R", "R/03_robustness.R")) {
  message("== ", s); source(s, echo = FALSE)
}
writeLines(capture.output(sessionInfo()), "output/sessionInfo.txt")
