# =============================================================================
# 07_sp500_garch_estimation.R  -  Chapter 3, Section 3.2.2
# Joint ARMA-GARCH estimation on S&P 500 log-returns (1999-2024):
#   1. ARMA(0,1)-ARCH(1),         normal
#   2. ARMA(1,1)-GARCH(1,1),      Student-t
#   3. order search over ARMA(p,q)-GARCH(r,s), p,q <= 2, r,s <= 2, by BIC,
#      for normal / Student-t / skew-t  -> ARMA(1,1)-GARCH(2,1) in all cases
#   4. ARMA(1,1)-GJR-GARCH(1,1),  skew-t
#   5. ARMA(1,1)-EGARCH(1,1),     skew-t   (best model by AIC/BIC)
# For every model: coefficients, information criteria and rugarch diagnostics
# (weighted Ljung-Box, ARCH-LM, sign bias, Pearson GoF, Nyblom stability).
# Fitted models are saved to output/sp500_fits.rds for scripts 09 and 10.
# =============================================================================

source(here::here("R", "00_setup.R"))

RUN_ORDER_SEARCH <- TRUE   # 108 model fits, ~10-20 minutes; set FALSE to skip

r <- log_returns(load_prices("^GSPC", "GSPC", SAMPLE_START, SAMPLE_END))

fit <- function(spec) ugarchfit(spec, r, solver = "hybrid")

fits <- list(
  `ARCH(1)`   = fit(garch_spec("sGARCH",   c(1, 0), c(0, 1), "norm")),
  sGARCH      = fit(garch_spec("sGARCH",   c(1, 1), c(1, 1), "std")),
  `GJR-GARCH` = fit(garch_spec("gjrGARCH", c(1, 1), c(1, 1), "sstd")),
  EGARCH      = fit(garch_spec("eGARCH",   c(1, 1), c(1, 1), "sstd"))
)

# ---- Full rugarch output (estimates + diagnostic tests) ----------------------
sink(file.path(DIR_OUTPUT, "ch3_model_reports.txt"))
for (m in names(fits)) { cat("\n\n#####", m, "#####\n"); show(fits[[m]]) }
sink()

# ---- Coefficient tables and information criteria -----------------------------
coefs <- do.call(rbind, lapply(names(fits), function(m)
  cbind(model = m, coef_table(fits[[m]]))))
write.csv(coefs, file.path(DIR_OUTPUT, "ch3_coefficients.csv"), row.names = FALSE)

ic <- do.call(rbind, lapply(names(fits), function(m) {
  f <- fits[[m]]
  data.frame(model = m, log_lik = likelihood(f),
             AIC = infocriteria(f)[1], BIC = infocriteria(f)[2])
}))
print(ic)
write.csv(ic, file.path(DIR_OUTPUT, "ch3_information_criteria.csv"), row.names = FALSE)

# ---- Higher GARCH orders: grid search by BIC ---------------------------------
if (RUN_ORDER_SEARCH) {
  search <- lapply(c("norm", "std", "sstd"), function(d)
    auto_arma_garch(r, distribution = d, criterion = "BIC"))
  order_tbl <- data.frame(
    distribution = c("norm", "std", "sstd"),
    order = sapply(search, function(s) sprintf("ARMA(%d,%d)-GARCH(%d,%d)",
                                               s$order[1], s$order[2],
                                               s$order[3], s$order[4])),
    BIC = sapply(search, `[[`, "ic")
  )
  print(order_tbl)
  write.csv(order_tbl, file.path(DIR_OUTPUT, "ch3_order_search_bic.csv"),
            row.names = FALSE)
  write.csv(coef_table(search[[3]]$fit),
            file.path(DIR_OUTPUT, "ch3_best_sstd_garch_coefficients.csv"),
            row.names = FALSE)
}

# ---- Nyblom (1989) parameter-stability test on the EGARCH --------------------
nyb <- nyblom(fits$EGARCH)
print(nyb)
write.csv(data.frame(parameter = rownames(nyb$IndividualStat),
                     statistic = nyb$IndividualStat[, 1]),
          file.path(DIR_OUTPUT, "ch3_egarch_nyblom.csv"), row.names = FALSE)

# ---- Conditional volatility vs |r_t| -----------------------------------------
for (m in c("sGARCH", "GJR-GARCH", "EGARCH")) {
  d <- data.frame(Date = index(r), abs_r = abs(as.numeric(r)),
                  sigma = as.numeric(sigma(fits[[m]])))
  p <- ggplot(d, aes(Date)) +
    geom_line(aes(y = abs_r), colour = "grey70", linewidth = 0.3) +
    geom_line(aes(y = sigma), colour = MODEL_COLOURS[m], linewidth = 0.6) +
    labs(title = paste0(m, "(1,1): conditional volatility vs |r_t|"),
         x = NULL, y = "Daily volatility")
  save_fig(p, paste0("ch3_sigma_vs_absret_", tolower(gsub("-", "", m))), 10, 4)
}

saveRDS(list(returns = r, fits = fits),
        file.path(DIR_OUTPUT, "sp500_fits.rds"))
