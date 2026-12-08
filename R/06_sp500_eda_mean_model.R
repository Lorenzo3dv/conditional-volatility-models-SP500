# =============================================================================
# 06_sp500_eda_mean_model.R  -  Chapter 3, Sections 3.1 and 3.2.1
# S&P 500 daily data, 22/01/1999 - 31/12/2024 (6,527 prices, 6,526 returns).
#   * price and log-return series, descriptive statistics, normality
#   * conditional-mean model selected by auto.arima (AIC) -> MA(1)
#   * residual diagnostics: no autocorrelation in levels, strong ARCH effects
#     (Ljung-Box, ACF of squared residuals, Engle's LM test by hand and FinTS)
# =============================================================================

source(here::here("R", "00_setup.R"))

gspc <- load_prices("^GSPC", "GSPC", SAMPLE_START, SAMPLE_END)
r    <- log_returns(gspc)
r_v  <- as.numeric(r)

# ---- Data description --------------------------------------------------------
p_price <- ggplot(data.frame(Date = index(gspc), P = as.numeric(Ad(gspc))),
                  aes(Date, P)) +
  geom_line(colour = "steelblue", linewidth = 0.4) +
  labs(title = "S&P 500 - adjusted close, 1999-2024", x = NULL, y = "Index level")

p_ret <- ggplot(data.frame(Date = index(r), r = r_v), aes(Date, r)) +
  geom_line(colour = "steelblue", linewidth = 0.3) +
  labs(title = "S&P 500 - daily log-returns, 1999-2024", x = NULL,
       y = expression(r[t]))

save_fig(p_price, "ch3_sp500_price")
save_fig(p_ret,   "ch3_sp500_returns")
save_fig(hist_normal_plot(r_v, "S&P 500 log-returns vs normal density") |
           qq_plot(r_v, "S&P 500 log-returns - QQ-plot"),
         "ch3_sp500_distribution", 11, 4.5)

desc <- data.frame(
  n = length(r_v), mean = mean(r_v), sd = sd(r_v), min = min(r_v),
  max = max(r_v), skewness = skewness(r_v), excess_kurtosis = kurtosis(r_v) - 3,
  jarque_bera_p = jarque.bera.test(r_v)$p.value
)
print(signif(desc, 4))
write.csv(desc, file.path(DIR_OUTPUT, "ch3_descriptive_stats.csv"), row.names = FALSE)

# ---- Conditional mean: auto.arima --------------------------------------------
print(Box.test(r_v, lag = 30, type = "Ljung-Box"))

fit_arima <- auto.arima(r_v, ic = "aic")
print(summary(fit_arima))   # MA(1) with non-zero mean

res <- residuals(fit_arima)

p_res <- ggplot(data.frame(Date = index(r), e = as.numeric(res)), aes(Date, e)) +
  geom_line(colour = "steelblue", linewidth = 0.3) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  labs(title = "Residuals of the mean model: volatility clusters are evident",
       x = NULL, y = "Residuals")
save_fig(p_res, "ch3_arima_residuals")

lb   <- Box.test(res, lag = 30, type = "Ljung-Box")
arch <- ArchTest(as.numeric(res), lags = 30)
save_fig(
  acf_plot(res, 30, "ACF of residuals",
           label = sprintf("Ljung-Box(30) p = %.3g", lb$p.value)) |
  acf_plot(res^2, 30, "ACF of squared residuals",
           label = sprintf("ARCH-LM(30) p = %.3g", arch$p.value)),
  "ch3_arima_residuals_acf", 11, 4
)

# ---- Engle (1982) LM test, computed by hand ----------------------------------
# Regress e_t^2 on a constant and m of its lags: T * R^2 ~ chi^2(m) under H0.
engle_lm <- function(e, m = 10) {
  X <- embed(e^2, m + 1)
  r2 <- summary(lm(X[, 1] ~ X[, -1]))$r.squared
  stat <- nrow(X) * r2
  c(statistic = stat, p_value = pchisq(stat, df = m, lower.tail = FALSE))
}
print(engle_lm(as.numeric(res), m = 10))
print(ArchTest(as.numeric(res), lags = 10))   # same test, FinTS implementation
