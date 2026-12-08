# =============================================================================
# 04_arch_garch_simulation.R  -  Chapter 2, Sections 2.2-2.3
# Monte Carlo simulation of ARCH(1), ARCH(4) and GARCH(1,1) processes with
# Gaussian innovations, showing that they reproduce volatility clustering,
# fat tails (excess kurtosis) and autocorrelation in squared returns.
# =============================================================================

source(here::here("R", "00_setup.R"))

#' Simulate r_t = sigma_t * z_t, z_t ~ N(0,1), with
#' sigma_t^2 = omega + sum_i alpha_i r_{t-i}^2 + sum_j beta_j sigma_{t-j}^2.
#' The recursion is started at the unconditional variance.
simulate_garch <- function(n, omega, alpha, beta = numeric(0)) {
  q <- length(alpha); p <- length(beta)
  m <- max(q, p, 1)
  s2_bar <- omega / (1 - sum(alpha) - sum(beta))
  z  <- rnorm(n)
  s2 <- rep(s2_bar, n)
  r  <- z * sqrt(s2)
  for (t in (m + 1):n) {
    s2[t] <- omega + sum(alpha * r[t - seq_len(q)]^2) +
      sum(beta * s2[t - seq_len(p)])
    r[t] <- z[t] * sqrt(s2[t])
  }
  data.frame(t = 1:n, r = r, sigma = sqrt(s2))
}

diagnostics <- function(sim, label) {
  p_r <- ggplot(sim, aes(t, r)) + geom_line(colour = "steelblue", linewidth = 0.3) +
    labs(title = paste0(label, ": simulated r_t"), x = NULL, y = expression(r[t]))
  p_s <- ggplot(sim, aes(t, sigma)) + geom_line(colour = "steelblue", linewidth = 0.4) +
    labs(title = paste0(label, ": conditional volatility"), x = NULL,
         y = expression(sigma[t]))
  list(
    series = p_r / p_s,
    dependence = acf_plot(sim$r, 40, paste0(label, ": ACF of r_t")) |
      acf_plot(sim$r^2, 40, paste0(label, ": ACF of r_t^2")),
    distribution = hist_normal_plot(sim$r, paste0(label, ": histogram"), bins = 70) |
      qq_plot(sim$r, paste0(label, ": QQ-plot"))
  )
}

sims <- list()

set.seed(20)
sims[["ARCH(1)"]] <- simulate_garch(800, omega = 0.4, alpha = 0.27)

set.seed(20)
sims[["ARCH(4)"]] <- simulate_garch(800, omega = 0.04,
                                    alpha = c(0.5, 0.2, 0.1, 0.06))

set.seed(213)
sims[["GARCH(1,1)"]] <- simulate_garch(1000, omega = 0.04, alpha = 0.4, beta = 0.5)

for (m in names(sims)) {
  tag   <- tolower(gsub("[^A-Za-z0-9]", "", m))
  plots <- diagnostics(sims[[m]], m)
  save_fig(plots$series,       paste0("ch2_sim_", tag, "_series"), 9, 6)
  save_fig(plots$dependence,   paste0("ch2_sim_", tag, "_acf"), 10, 4)
  save_fig(plots$distribution, paste0("ch2_sim_", tag, "_distribution"), 10, 4.5)
}

summary_tbl <- do.call(rbind, lapply(names(sims), function(m) {
  r <- sims[[m]]$r
  data.frame(model = m, excess_kurtosis = round(kurtosis(r) - 3, 2),
             jarque_bera_p = signif(jarque.bera.test(r)$p.value, 3),
             arch_lm10_p = signif(ArchTest(r, lags = 10)$p.value, 3),
             row.names = NULL)
}))
print(summary_tbl)
write.csv(summary_tbl, file.path(DIR_OUTPUT, "ch2_simulation_summary.csv"),
          row.names = FALSE)
