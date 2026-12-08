# =============================================================================
# utils.R
# Helper functions shared by the analysis scripts.
# =============================================================================

# ---- Data --------------------------------------------------------------------

#' Load daily OHLC prices as xts.
#' Reads data/<name>.csv if present, otherwise downloads from Yahoo Finance
#' and caches the file, so that every run uses the same snapshot of the data.
load_prices <- function(symbol, name = gsub("[^A-Za-z0-9]", "", symbol),
                        from, to) {
  file <- file.path(DIR_DATA, paste0(name, ".csv"))
  if (!file.exists(file)) {
    message("Downloading ", symbol, " from Yahoo Finance -> ", file)
    x <- getSymbols(symbol, src = "yahoo", from = from, to = to,
                    auto.assign = FALSE)
    write.zoo(x, file = file, sep = ",", index.name = "Date")
  }
  x <- read.zoo(file, header = TRUE, sep = ",", format = "%Y-%m-%d")
  x <- as.xts(x)
  x[paste0(from, "/", to)]
}

#' Daily log-returns r_t = log(P_t) - log(P_{t-1}) from the adjusted close.
log_returns <- function(prices) {
  adj <- prices[, grep("Adjusted$", colnames(prices))]
  r <- na.omit(diff(log(adj)))
  colnames(r) <- "r"
  r
}

# ---- Plotting ----------------------------------------------------------------

save_fig <- function(plot, name, width = 8, height = 4.5) {
  ggsave(file.path(DIR_FIGURES, paste0(name, ".png")), plot,
         width = width, height = height, dpi = 150, bg = "white")
  invisible(plot)
}

#' ggplot correlogram with +/- 1.96/sqrt(n) bands and an optional annotation.
acf_plot <- function(x, lag_max = 30, title = "ACF", label = NULL) {
  x  <- as.numeric(na.omit(x))
  a  <- acf(x, lag.max = lag_max, plot = FALSE)
  df <- data.frame(lag = a$lag[-1], acf = a$acf[-1])
  ci <- 1.96 / sqrt(length(x))
  p <- ggplot(df, aes(lag, acf)) +
    geom_hline(yintercept = 0) +
    geom_segment(aes(xend = lag, yend = 0), colour = "steelblue", linewidth = 0.8) +
    geom_hline(yintercept = c(-ci, ci), linetype = "dashed", colour = "red") +
    labs(title = title, x = "Lag", y = "ACF")
  if (!is.null(label)) {
    p <- p + annotate("text", x = Inf, y = Inf, label = label,
                      hjust = 1.05, vjust = 1.5, size = 3.8)
  }
  p
}

#' Histogram with fitted normal density, skewness, excess kurtosis and JB p-value.
hist_normal_plot <- function(x, title, bins = 60) {
  x  <- as.numeric(na.omit(x))
  jb <- jarque.bera.test(x)$p.value
  lab <- sprintf("Skewness = %.2f\nExcess kurtosis = %.2f\nJarque-Bera p = %.3g",
                 skewness(x), kurtosis(x) - 3, jb)
  ggplot(data.frame(x = x), aes(x)) +
    geom_histogram(aes(y = after_stat(density)), bins = bins,
                   fill = "steelblue", colour = "white", alpha = 0.8) +
    stat_function(fun = dnorm, args = list(mean = mean(x), sd = sd(x)),
                  colour = "red", linewidth = 1) +
    annotate("text", x = -Inf, y = Inf, label = lab,
             hjust = -0.05, vjust = 1.1, size = 3.8) +
    labs(title = title, x = NULL, y = "Density")
}

#' Normal QQ-plot with the interquartile reference line.
qq_plot <- function(x, title) {
  x <- as.numeric(na.omit(x))
  q_theo <- qnorm(c(0.25, 0.75))
  q_samp <- quantile(x, c(0.25, 0.75))
  slope  <- diff(q_samp) / diff(q_theo)
  ggplot(data.frame(x = x), aes(sample = x)) +
    stat_qq(colour = "steelblue", alpha = 0.6) +
    geom_abline(slope = slope, intercept = q_samp[1] - slope * q_theo[1],
                colour = "red", linewidth = 1) +
    labs(title = title, x = "Theoretical quantiles (normal)",
         y = "Sample quantiles")
}

#' Proxy |r_t| (light dashed grey) vs model volatilities over a date window.
plot_vol <- function(vol_long, title, from = NULL, to = NULL) {
  d <- vol_long
  if (!is.null(from)) d <- filter(d, Date >= as.Date(from))
  if (!is.null(to))   d <- filter(d, Date <= as.Date(to))
  ggplot() +
    geom_line(data = filter(d, Model == "Proxy"), aes(Date, Volatility),
              colour = "grey70", linetype = "dashed", linewidth = 0.5) +
    geom_line(data = filter(d, Model != "Proxy"),
              aes(Date, Volatility, colour = Model), linewidth = 0.9, alpha = 0.85) +
    scale_colour_manual(values = MODEL_COLOURS) +
    labs(title = title, x = NULL, y = "Conditional volatility", colour = NULL)
}

# ---- Models ------------------------------------------------------------------

#' Specification helper for ARMA(p,q) + {sGARCH, gjrGARCH, eGARCH}(r,s).
garch_spec <- function(model = "sGARCH", garch_order = c(1, 1),
                       arma_order = c(1, 1), dist = "sstd") {
  ugarchspec(
    variance.model     = list(model = model, garchOrder = garch_order),
    mean.model         = list(armaOrder = arma_order, include.mean = TRUE),
    distribution.model = dist
  )
}

#' Grid search over ARMA(p,q)-GARCH(r,s) orders, selecting by AIC or BIC.
auto_arma_garch <- function(series,
                            max_p = 2, max_q = 2,
                            max_r = 2, max_s = 2,
                            distribution = c("norm", "std", "sstd"),
                            criterion = c("AIC", "BIC")) {
  distribution <- match.arg(distribution)
  criterion    <- match.arg(criterion)

  best <- list(ic = Inf, fit = NULL, order = rep(NA, 4))
  for (p in 0:max_p) for (q in 0:max_q) for (r in 1:max_r) for (s in 1:max_s) {
    spec <- garch_spec("sGARCH", c(r, s), c(p, q), distribution)
    fit  <- tryCatch(
      ugarchfit(spec, data = series, solver = "hybrid"),
      error = function(e) NULL
    )
    if (is.null(fit) || fit@fit$convergence != 0) next
    ic <- infocriteria(fit)[ifelse(criterion == "AIC", 1, 2)]
    if (ic < best$ic) best <- list(ic = ic, fit = fit, order = c(p, q, r, s))
  }
  message(sprintf("[%s] best by %s: ARMA(%d,%d)-GARCH(%d,%d), %s = %.4f",
                  distribution, criterion, best$order[1], best$order[2],
                  best$order[3], best$order[4], criterion, best$ic))
  best
}

#' Tidy coefficient table (estimate, s.e., t, p) from a uGARCHfit.
coef_table <- function(fit, robust = FALSE) {
  m <- if (robust) fit@fit$robust.matcoef else fit@fit$matcoef
  data.frame(parameter = rownames(m), estimate = m[, 1], std_error = m[, 2],
             t_value = m[, 3], p_value = m[, 4], row.names = NULL)
}

# ---- News impact curves (Pagan & Schwert, 1990) -----------------------------
# Variance response sigma^2_t to a shock eps_{t-1}, with the lagged variance
# fixed at its unconditional level sigma2_bar.

nic_sgarch <- function(cf, eps, sigma2_bar) {
  cf["omega"] + cf["alpha1"] * eps^2 + cf["beta1"] * sigma2_bar
}

nic_gjr <- function(cf, eps, sigma2_bar) {
  cf["omega"] + (cf["alpha1"] + cf["gamma1"] * (eps < 0)) * eps^2 +
    cf["beta1"] * sigma2_bar
}

# rugarch eGARCH: log s2_t = w + a*z + g*(|z| - E|z|) + b*log s2_{t-1}
nic_egarch <- function(cf, eps, sigma2_bar) {
  z <- eps / sqrt(sigma2_bar)
  exp(cf["omega"] + cf["alpha1"] * z + cf["gamma1"] * (abs(z) - sqrt(2 / pi)) +
        cf["beta1"] * log(sigma2_bar))
}

# ---- Forecast evaluation -----------------------------------------------------

#' Per-observation volatility losses, proxy = squared daily return.
#'  * MSE_vol : (|r_t| - sigma_hat_t)^2            (on volatility)
#'  * MSE_var : (r_t^2 - sigma_hat_t^2)^2          (on variance, Patton-robust)
#'  * QLIKE   : log(sigma_hat_t^2) + r_t^2 / sigma_hat_t^2  (Patton-robust)
#'  * QLIKE_sigma : log(sigma_hat_t) + |r_t| / sigma_hat_t
#'                  (QLIKE applied to volatilities instead of variances: this is
#'                   what the thesis' out-of-sample table reports, see README)
vol_losses <- function(r, sigma_hat) {
  r <- as.numeric(r); s <- as.numeric(sigma_hat)
  data.frame(
    MSE_vol     = (abs(r) - s)^2,
    MSE_var     = (r^2 - s^2)^2,
    QLIKE       = log(s^2) + r^2 / s^2,
    QLIKE_sigma = log(s) + abs(r) / s
  )
}

#' Diebold-Mariano test on two loss series, with the Harvey-Leybourne-Newbold
#' small-sample correction (same statistic as forecast::dm.test).
#' Negative statistic => model 1 has lower expected loss.
dm_test <- function(loss1, loss2, h = 1) {
  d <- loss1 - loss2
  n <- length(d)
  gamma <- acf(d, lag.max = h - 1, type = "covariance", plot = FALSE)$acf[, 1, 1]
  v <- (gamma[1] + 2 * sum(gamma[-1])) / n
  k <- sqrt((n + 1 - 2 * h + h * (h - 1) / n) / n)
  stat <- k * mean(d) / sqrt(v)
  c(DM = stat, p_value = 2 * pt(-abs(stat), df = n - 1))
}
