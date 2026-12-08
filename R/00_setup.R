# =============================================================================
# 00_setup.R
# Packages, paths, plotting theme and shared settings.
# Sourced at the top of every analysis script.
# =============================================================================

suppressPackageStartupMessages({
  library(here)       # project-relative paths
  library(quantmod)   # market data (Yahoo Finance)
  library(xts)
  library(zoo)
  library(rugarch)    # ARCH / GARCH / GJR-GARCH / EGARCH estimation
  library(forecast)   # auto.arima
  library(FinTS)      # ArchTest (Engle's LM test)
  library(tseries)    # jarque.bera.test, adf.test
  library(moments)    # skewness, kurtosis
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

source(here("R", "utils.R"))

# ---- Paths ------------------------------------------------------------------
DIR_DATA    <- here("data")
DIR_FIGURES <- here("figures")
DIR_OUTPUT  <- here("output")
dir.create(DIR_FIGURES, showWarnings = FALSE)
dir.create(DIR_OUTPUT,  showWarnings = FALSE)

# ---- Sample used in the empirical chapter ------------------------------------
SAMPLE_START <- as.Date("1999-01-22")  # first date available on Yahoo for ^GSPC
SAMPLE_END   <- as.Date("2024-12-31")

# ---- Out-of-sample backtest settings (Chapter 3, Section 3.3.2) -------------
N_OUT_OF_SAMPLE <- 1257   # 2020-01-02 -> 2024-12-30 (five years of trading days)
REFIT_EVERY     <- 25     # re-estimate parameters every 25 trading days
WINDOW_SIZE     <- 2500   # moving estimation window (the thesis text says 2000,
                          # the results were produced with 2500: see README)

# ---- Plot theme ---------------------------------------------------------------
theme_thesis <- function(base_size = 12) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title       = element_text(face = "bold"),
      legend.position  = "top",
      panel.grid.minor = element_blank()
    )
}
theme_set(theme_thesis())

MODEL_COLOURS <- c(
  "sGARCH"    = "#1B9E77",
  "GJR-GARCH" = "#D95F02",
  "EGARCH"    = "#7570B3"
)

# Crisis periods highlighted in some figures
CRISES <- data.frame(
  event = c("Dot-com bubble", "Global Financial Crisis", "COVID-19"),
  start = as.Date(c("2000-03-01", "2007-10-01", "2020-01-01")),
  end   = as.Date(c("2002-10-01", "2009-03-01", "2020-12-30"))
)
