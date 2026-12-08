# =============================================================================
# 02_stylized_facts_aapl.R  -  Chapter 1, Section 1.2
# Stylized facts of financial returns on Apple (AAPL), 2005-2024:
# price, log-returns, ACF + Ljung-Box, histogram vs normal, QQ-plot.
# =============================================================================

source(here::here("R", "00_setup.R"))

aapl <- load_prices("AAPL", from = "2005-01-01", to = "2024-12-31")
r    <- log_returns(aapl)

price_df <- data.frame(Date = index(aapl), Close = as.numeric(Cl(aapl)))
ret_df   <- data.frame(Date = index(r), r = as.numeric(r))

p_price <- ggplot(price_df, aes(Date, Close)) +
  geom_line(linewidth = 0.4) +
  labs(title = "Apple (AAPL) - daily close", x = NULL, y = "USD")

p_ret <- ggplot(ret_df, aes(Date, r)) +
  geom_line(linewidth = 0.3, colour = "steelblue") +
  labs(title = "Apple (AAPL) - daily log-returns", x = NULL, y = expression(r[t]))

lb <- Box.test(r, lag = 30, type = "Ljung-Box")
p_acf <- acf_plot(r, 30, "ACF of AAPL log-returns",
                  label = sprintf("Ljung-Box(30) p = %.3g", lb$p.value))

save_fig(p_price, "ch1_aapl_price")
save_fig(p_ret | p_acf, "ch1_aapl_returns_acf", 11, 4)
save_fig(hist_normal_plot(r, "AAPL log-returns vs normal density") |
           qq_plot(r, "AAPL log-returns - QQ-plot"),
         "ch1_aapl_distribution", 11, 4.5)
