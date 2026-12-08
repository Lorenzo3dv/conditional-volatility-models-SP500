# =============================================================================
# 10_out_of_sample_backtest.R  -  Chapter 3, Section 3.3.2
# Out-of-sample comparison on 2020-2024 (last 1,257 trading days).
# One-step-ahead volatility forecasts from a moving estimation window,
# parameters re-estimated every 25 days (rugarch::ugarchroll).
# Evaluation: MSE and QLIKE against the r_t^2 proxy, and pairwise
# Diebold-Mariano tests of equal predictive accuracy.
# =============================================================================

source(here::here("R", "00_setup.R"))

r <- log_returns(load_prices("^GSPC", "GSPC", SAMPLE_START, SAMPLE_END))

specs <- list(
  sGARCH      = garch_spec("sGARCH",   c(1, 1), c(1, 1), "std"),
  `GJR-GARCH` = garch_spec("gjrGARCH", c(1, 1), c(1, 1), "sstd"),
  EGARCH      = garch_spec("eGARCH",   c(1, 1), c(1, 1), "sstd")
)

rolls <- lapply(specs, function(s) {
  ugarchroll(
    s, data = r,
    n.ahead      = 1,
    n.start      = NROW(r) - N_OUT_OF_SAMPLE,
    refit.every  = REFIT_EVERY,
    refit.window = "moving",
    window.size  = WINDOW_SIZE,
    calculate.VaR = FALSE,
    keep.coef    = TRUE
  )
})

# Refits that fail to converge are re-run once with resume()
rolls <- lapply(rolls, function(x) if (!is.null(x@model$noncidx)) resume(x) else x)

fc <- lapply(rolls, as.data.frame)
realized <- fc[[1]]$Realized
dates    <- as.Date(rownames(fc[[1]]))
sig      <- sapply(fc, `[[`, "Sigma")

# ---- Forecast plot -----------------------------------------------------------
vol_long <- data.frame(Date = dates, Proxy = abs(realized), sig,
                       check.names = FALSE) |>
  pivot_longer(-Date, names_to = "Model", values_to = "Volatility")

save_fig(plot_vol(vol_long, "One-step-ahead volatility forecasts, 2020-2024"),
         "ch3_oos_forecasts", 11, 5)
save_fig(plot_vol(vol_long, "One-step-ahead volatility forecasts, COVID-19 (2020)",
                  "2020-01-01", "2020-12-31"),
         "ch3_oos_forecasts_2020", 9, 4.5)

# ---- Losses ------------------------------------------------------------------
L <- lapply(colnames(sig), function(m) vol_losses(realized, sig[, m]))
names(L) <- colnames(sig)

loss_tbl <- do.call(rbind, lapply(names(L), function(m)
  cbind(Model = m, as.data.frame(t(colMeans(L[[m]]))))))
print(loss_tbl)
write.csv(loss_tbl, file.path(DIR_OUTPUT, "ch3_oos_losses.csv"), row.names = FALSE)

# ---- Diebold-Mariano tests ---------------------------------------------------
pairs <- list(c("sGARCH", "EGARCH"), c("GJR-GARCH", "sGARCH"),
              c("GJR-GARCH", "EGARCH"))

dm_tbl <- do.call(rbind, lapply(c("MSE_vol", "MSE_var", "QLIKE", "QLIKE_sigma"), function(loss) {
  do.call(rbind, lapply(pairs, function(p) {
    res <- dm_test(L[[p[1]]][[loss]], L[[p[2]]][[loss]])
    data.frame(loss = loss, comparison = paste(p[1], "vs", p[2]),
               DM = res["DM"], p_value = res["p_value"], row.names = NULL)
  }))
}))
print(dm_tbl)
write.csv(dm_tbl, file.path(DIR_OUTPUT, "ch3_oos_diebold_mariano.csv"),
          row.names = FALSE)

saveRDS(rolls, file.path(DIR_OUTPUT, "sp500_rolls.rds"))
