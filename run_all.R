# Reproduce every table and figure from the stochastic maps: Rscript run_all.R
# Run from the repository root. Takes about 3-5 minutes. See README.md.
if (!file.exists("code/00_functions.R")) stop("Set the working directory to the repository root first.")
py <- Sys.getenv("PYTHON", unset = if (nzchar(Sys.which("python3"))) "python3" else "python")
rs <- file.path(R.home("bin"), "Rscript")
steps <- c("01_count_events.R", "02_direction_reversal.R", "03_genus_timing.R", "04_rates_per_lineage.py", "05_normalization.R",
           "06_fig1_fig2_figS1.py", "07_fig3.R", "08_sunda_land_figS2.R", "09_fig4_figS6.py", "10_tableS4_figS5.R", "11_figS7.py",
           "12_check_published_values.R")
dir.create("results", showWarnings = FALSE)
for (s in steps) {
  t0 <- Sys.time(); log <- file.path("results", paste0("log_", sub("\\..*", "", s), ".txt"))
  st <- system2(if (grepl("py$", s)) py else rs, file.path("code", s), stdout = log, stderr = log)
  cat(sprintf("%-30s %s  %.0f s\n", s, if (st == 0) "done" else "FAILED", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  if (st != 0) stop("see ", log)
}
cat(tail(readLines("results/log_12_check_published_values.txt"), 1), "\n")
