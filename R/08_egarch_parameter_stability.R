# =============================================================================
# 08_egarch_parameter_stability.R  -  Chapter 3, Section 3.2.2 (final part)
# The Nyblom test flags gamma1, skew and shape as unstable. To check this the
# ARMA(1,1)-EGARCH(1,1) skew-t model is re-estimated year by year
# (1999-2024) and the estimates are plotted with 95% bands built from
# robust (QML) standard errors.
# =============================================================================

source(here::here("R", "00_setup.R"))

r <- log_returns(load_prices("^GSPC", "GSPC", SAMPLE_START, SAMPLE_END))
spec <- garch_spec("eGARCH", c(1, 1), c(1, 1), "sstd")

years <- unique(format(index(r), "%Y"))

yearly <- lapply(years, function(y) {
  ry <- r[y]
  if (nrow(ry) <= 100) return(NULL)
  fit <- tryCatch(ugarchfit(spec, ry, solver = "hybrid"), error = function(e) NULL)
  if (is.null(fit) || fit@fit$convergence != 0) {
    message("Year ", y, ": estimation failed"); return(NULL)
  }
  ct <- coef_table(fit, robust = TRUE)
  data.frame(year = as.integer(y), parameter = ct$parameter,
             estimate = ct$estimate, se = ct$std_error)
})
params <- do.call(rbind, yearly) |>
  mutate(lo = estimate - 1.96 * se, hi = estimate + 1.96 * se)

write.csv(params, file.path(DIR_OUTPUT, "ch3_egarch_yearly_parameters.csv"),
          row.names = FALSE)

param_plot <- function(par, colour, ylim = NULL) {
  p <- ggplot(filter(params, parameter == par), aes(year, estimate)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = colour, alpha = 0.15) +
    geom_line(colour = colour, linewidth = 0.9) +
    geom_point(colour = colour, size = 1.8) +
    labs(title = par, x = NULL, y = NULL)
  if (par == "gamma1") p <- p + geom_hline(yintercept = 0, linetype = "dashed")
  if (!is.null(ylim))  p <- p + coord_cartesian(ylim = ylim)
  p
}

p <- (param_plot("gamma1", "steelblue") /
        param_plot("skew", "darkorange", ylim = c(0.5, 1.5)) /
        param_plot("shape", "forestgreen")) +
  plot_annotation(title = "EGARCH(1,1) parameters estimated year by year (95% robust CI)")
save_fig(p, "ch3_egarch_yearly_parameters", 9, 9)

p_all <- ggplot(filter(params, !parameter %in% c("skew", "shape")),
                aes(year, estimate)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15) +
  geom_line() + geom_point(size = 1.2) +
  facet_wrap(~ parameter, scales = "free_y", ncol = 2) +
  labs(title = "EGARCH(1,1): all mean/variance parameters by year", x = NULL, y = NULL)
save_fig(p_all, "ch3_egarch_yearly_all_parameters", 10, 8)
