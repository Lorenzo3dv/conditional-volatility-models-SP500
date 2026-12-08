# Runs the full analysis in thesis order. Figures -> figures/, tables -> output/.
# Usage (from the project root):  Rscript run_all.R
scripts <- sort(list.files(here::here("R"), pattern = "^[0-9]{2}_.*\\.R$",
                           full.names = TRUE))
scripts <- setdiff(scripts, here::here("R", "00_setup.R"))
for (s in scripts) {
  message("\n==== ", basename(s), " ====")
  t0 <- Sys.time()
  source(s, local = new.env())
  message(sprintf("done in %.1f s", as.numeric(Sys.time() - t0, units = "secs")))
}
