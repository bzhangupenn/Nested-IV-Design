# Reproduces every simulation table in results/. Usage: Rscript run_all.R
rscript <- file.path(R.home("bin"), "Rscript")
for (f in c("tests/run_tests.R", "simulations/1_randomization.R",
            "simulations/2_partly_biased.R", "simulations/3_homogeneity.R")) {
  cat("\n==", f, "\n")
  if (system2(rscript, f) != 0) stop(f, " failed")
}
info <- capture.output(sessionInfo())
writeLines(info[!grepl("/", info, fixed = TRUE)], "results/session_info.txt")
