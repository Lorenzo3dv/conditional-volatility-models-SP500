# =============================================================================
# 09_in_sample_evaluation.R  -  Chapter 3, Section 3.3.1
# In-sample fit of sGARCH (t), GJR-GARCH (skew-t) and EGARCH (skew-t) on the
# whole 1999-2024 sample. Volatility proxy: |r_t| (variance proxy r_t^2,
# Engle 1982; Bollerslev 1986). Losses: MSE and QLIKE (Patton, 2011).
# Requires output/sp500_fits.rds (script 07).
# =============================================================================

source(here::here("R", "00_setup.R"))

obj   <- readRDS(file.path(DIR_OUTPUT, "sp500_fits.rds"))
r     <- obj$returns
fits  <- obj$fits[c("sGARCH", "GJR-GARCH", "EGARCH")]

vol <- data.frame(Date = index(r), Proxy = abs(as.numeric(r)),
                  sapply(fits, function(f) as.numeric(sigma(f))),
                  check.names = FALSE)
vol_long <- pivot_longer(vol, -Date, names_to = "Model", values_to = "Volatility")

save_fig(plot_vol(vol_long, "Estimated conditional volatility, 1999-2024"),
         "ch3_in_sample_volatility", 11, 5)

for (i in seq_len(nrow(CRISES))) {
  cr <- CRISES[i, ]
  save_fig(plot_vol(vol_long, paste0("In-sample volatility: ", cr$event),
                    cr$start, cr$end),
           paste0("ch3_in_sample_volatility_", i), 9, 4.5)
}

losses <- do.call(rbind, lapply(names(fits), function(m)
  cbind(Model = m, as.data.frame(t(colMeans(vol_losses(r, sigma(fits[[m]]))))))))
print(losses)
write.csv(losses, file.path(DIR_OUTPUT, "ch3_in_sample_losses.csv"), row.names = FALSE)
