# =============================================================================
# 05_news_impact_curves_2014.R  -  Chapter 2, Sections 2.1.1 and 2.4
# Illustrative fits on one year of S&P 500 data (2014):
#   * constant historical volatility vs GARCH(1,1) conditional volatility
#   * News Impact Curves (Pagan & Schwert, 1990) of GARCH(1,1),
#     GJR-GARCH(1,1) and EGARCH(1,1): symmetric vs asymmetric response
# All models: ARMA(1,1) mean, Gaussian innovations.
# =============================================================================

source(here::here("R", "00_setup.R"))

r <- log_returns(load_prices("^GSPC", "GSPC", "2014-01-01", "2014-12-31"))

fits <- list(
  sGARCH      = ugarchfit(garch_spec("sGARCH",   dist = "norm"), r),
  `GJR-GARCH` = ugarchfit(garch_spec("gjrGARCH", dist = "norm"), r),
  EGARCH      = ugarchfit(garch_spec("eGARCH",   dist = "norm"), r)
)

# ---- Historical vs conditional volatility ------------------------------------
vol_df <- data.frame(
  Date        = index(r),
  abs_r       = abs(as.numeric(r)),
  conditional = as.numeric(sigma(fits$sGARCH)),
  historical  = sd(r)
)

p_vol <- ggplot(vol_df, aes(Date)) +
  geom_line(aes(y = abs_r, colour = "|r_t|"), linewidth = 0.3, alpha = 0.6) +
  geom_line(aes(y = conditional, colour = "GARCH(1,1) sigma_t"), linewidth = 0.9) +
  geom_line(aes(y = historical, colour = "Historical (constant)"),
            linewidth = 0.9, linetype = "dashed") +
  scale_colour_manual(values = c("|r_t|" = "grey60",
                                 "GARCH(1,1) sigma_t" = "steelblue",
                                 "Historical (constant)" = "red")) +
  labs(title = "S&P 500, 2014: historical vs conditional volatility",
       x = NULL, y = "Daily volatility", colour = NULL)
save_fig(p_vol, "ch2_historical_vs_conditional_vol_2014")

# ---- News impact curves ------------------------------------------------------
eps <- seq(-0.03, 0.03, length.out = 201)
cf  <- lapply(fits, coef)
s2_bar <- as.numeric(uncvariance(fits$sGARCH))   # common reference level

nic <- data.frame(
  eps         = eps,
  sGARCH      = nic_sgarch(cf$sGARCH, eps, s2_bar),
  `GJR-GARCH` = nic_gjr(cf$`GJR-GARCH`, eps, s2_bar),
  EGARCH      = nic_egarch(cf$EGARCH, eps, s2_bar),
  check.names = FALSE
) |> pivot_longer(-eps, names_to = "Model", values_to = "sigma2")

p_nic_garch <- ggplot(filter(nic, Model == "sGARCH"), aes(eps, sigma2)) +
  geom_line(colour = MODEL_COLOURS["sGARCH"], linewidth = 1.1) +
  labs(title = "News impact curve - GARCH(1,1)",
       x = expression(epsilon[t - 1]), y = expression(sigma[t]^2))

p_nic_all <- ggplot(nic, aes(eps, sigma2, colour = Model)) +
  geom_line(linewidth = 1.1) +
  scale_colour_manual(values = MODEL_COLOURS) +
  labs(title = "News impact curves - symmetric vs asymmetric models",
       x = expression(epsilon[t - 1]), y = expression(sigma[t]^2), colour = NULL)

save_fig(p_nic_garch, "ch2_nic_garch11_2014", 7, 4.5)
save_fig(p_nic_all,   "ch2_nic_comparison_2014", 7, 4.5)

for (m in names(fits)) { cat("\n====", m, "====\n"); print(round(coef(fits[[m]]), 6)) }
