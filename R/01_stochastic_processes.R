# =============================================================================
# 01_stochastic_processes.R  -  Chapter 1, Section 1.1
# Simulated Gaussian white noise, random walk with / without drift and their
# first differences, each with its correlogram.
# =============================================================================

source(here::here("R", "00_setup.R"))
set.seed(123)

n <- 100

# ---- Gaussian white noise ----------------------------------------------------
eps <- rnorm(n, mean = 0, sd = 0.3)

p_wn <- ggplot(data.frame(t = 1:n, x = eps), aes(t, x)) +
  geom_line(colour = "steelblue", linewidth = 0.8) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "red") +
  labs(title = "Gaussian white noise", x = "t", y = expression(epsilon[t]))

save_fig(p_wn | acf_plot(eps, 20, "ACF"), "ch1_white_noise", 10, 4)

# ---- Random walk without / with drift ---------------------------------------
sigma <- 0.4
mu    <- 0.2

rw_nodrift <- cumsum(c(0, rnorm(n - 1, mean = 0,  sd = sigma)))
rw_drift   <- cumsum(c(mu, rnorm(n - 1, mean = mu, sd = sigma)))

line_plot <- function(y, title, ylab, hline = NULL) {
  p <- ggplot(data.frame(t = seq_along(y), y = y), aes(t, y)) +
    geom_line(colour = "steelblue", linewidth = 0.8) +
    labs(title = title, x = "t", y = ylab)
  if (!is.null(hline)) p <- p + geom_hline(yintercept = hline,
                                           linetype = "dashed", colour = "red")
  p
}

save_fig(
  (line_plot(rw_nodrift, "Random walk without drift", expression(Y[t])) |
     acf_plot(rw_nodrift, 20, "ACF")) /
  (line_plot(rw_drift, "Random walk with drift", expression(Y[t])) |
     acf_plot(rw_drift, 20, "ACF")),
  "ch1_random_walks", 10, 7
)

# ---- First differences: back to (shifted) white noise ------------------------
d_nodrift <- diff(rw_nodrift)
d_drift   <- diff(rw_drift)

save_fig(
  (line_plot(d_nodrift, "First difference - RW without drift",
             expression(Y[t] - Y[t - 1]), hline = 0) |
     acf_plot(d_nodrift, 20, "ACF")) /
  (line_plot(d_drift, "First difference - RW with drift",
             expression(Y[t] - Y[t - 1]), hline = mu) |
     acf_plot(d_drift, 20, "ACF")),
  "ch1_random_walks_differenced", 10, 7
)
