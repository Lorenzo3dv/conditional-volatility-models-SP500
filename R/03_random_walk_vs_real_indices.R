# =============================================================================
# 03_random_walk_vs_real_indices.R  -  Chapter 1, Section 1.2.3
# Geometric random walk hypothesis: S&P 500 and FTSE MIB (2000-2024) compared
# with two simulated GRW paths (mu = 1e-4, sigma = 0.009).
#   * prices rebased to 100
#   * ADF test on log-prices (unit root in all four series)
#   * log-returns: real series show volatility clustering, simulated do not
#   * ACF of squared returns and Engle's ARCH-LM test (10 lags)
#
# NOTE: this script was rewritten for the repository; the original analysis
# was run interactively and not saved, so the simulated paths will differ
# from the ones shown in the thesis (the conclusions do not).
# =============================================================================

source(here::here("R", "00_setup.R"))
set.seed(2024)

from <- "2000-01-01"; to <- "2024-12-31"
mu <- 1e-4; sigma <- 0.009

real <- merge(
  `S&P 500`  = Ad(load_prices("^GSPC", "GSPC", from, to)),
  `FTSE MIB` = Ad(load_prices("FTSEMIB.MI", "FTSEMIB", from, to)),
  all = FALSE
)
real <- na.omit(real)
colnames(real) <- c("S&P 500", "FTSE MIB")
n <- nrow(real)

# Log-prices: real series rebased to log(100), GRW paths p_t = p_0 + sum r_i
logp <- cbind(
  sweep(log(coredata(real)), 2, log(coredata(real)[1, ])) + log(100),
  `Sim 1` = log(100) + cumsum(c(0, rnorm(n - 1, mu, sigma))),
  `Sim 2` = log(100) + cumsum(c(0, rnorm(n - 1, mu, sigma)))
)
logp <- xts(logp, order.by = index(real))

to_long <- function(x, value) {
  data.frame(Date = index(x), coredata(x), check.names = FALSE) |>
    pivot_longer(-Date, names_to = "Series", values_to = value)
}

p_prices <- ggplot(to_long(exp(logp), "Price"), aes(Date, Price, colour = Series)) +
  geom_line(linewidth = 0.5) +
  labs(title = "Real indices vs simulated geometric random walks (base 100)",
       x = NULL, y = NULL, colour = NULL)
save_fig(p_prices, "ch1_grw_prices", 9, 4.5)

# ---- Unit-root test on log-prices --------------------------------------------
adf <- sapply(colnames(logp), function(s) suppressWarnings(
  adf.test(as.numeric(logp[, s]))$p.value))

# ---- Log-returns -------------------------------------------------------------
rets <- na.omit(diff(logp))

p_rets <- ggplot(to_long(rets, "r"), aes(Date, r)) +
  geom_line(linewidth = 0.25, colour = "steelblue") +
  facet_wrap(~ Series, ncol = 2) +
  labs(title = "Log-returns: real vs simulated", x = NULL, y = expression(r[t]))
save_fig(p_rets, "ch1_grw_returns", 10, 6)

acf_sq <- lapply(colnames(rets), function(s)
  acf_plot(rets[, s]^2, 30, paste0(s, ": ACF of r^2")))
save_fig(wrap_plots(acf_sq, ncol = 2), "ch1_grw_acf_squared", 10, 6)

arch <- sapply(colnames(rets), function(s)
  ArchTest(as.numeric(rets[, s]), lags = 10)$p.value)

tests <- data.frame(series = names(adf), adf_p_value = round(adf, 3),
                    arch_lm10_p_value = signif(arch, 3), row.names = NULL)
print(tests)
write.csv(tests, file.path(DIR_OUTPUT, "ch1_grw_tests.csv"), row.names = FALSE)
