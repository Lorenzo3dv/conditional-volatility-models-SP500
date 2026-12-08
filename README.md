# Conditional Volatility Models for the S&P 500

**ARCH · GARCH · GJR-GARCH · EGARCH — estimation, model selection and forecast evaluation in R**

Code and thesis for my BSc dissertation in *Statistics and Computer Science for Business, Finance and Insurance* (Università di Trieste, A.Y. 2024–2025, supervisor Prof. Giovanni Millo):

> **Volatilità condizionata nei mercati finanziari: modelli, evidenze ed applicazioni**
> *(Conditional volatility in financial markets: models, evidence and applications)* — [full thesis, PDF, Italian](thesis/Lorenzo_Da_Villa_BSc_thesis.pdf)

The thesis starts from the stylized facts of financial returns, builds the ARCH/GARCH family from first principles with simulations, and then applies it to 26 years of daily S&P 500 returns (1999–2024): joint ARMA-GARCH estimation, diagnostics, parameter-stability analysis and an in-sample / out-of-sample comparison of symmetric and asymmetric models with MSE, QLIKE and Diebold–Mariano tests.

![In-sample conditional volatility](figures/ch3_in_sample_volatility.png)

---

## Main results

**Data.** S&P 500 (`^GSPC`, Yahoo Finance), 22/01/1999 – 31/12/2024, 6,526 daily log-returns. Excess kurtosis ≈ 10, negative skewness, Jarque–Bera p ≈ 0, strong ARCH effects (Engle LM test p < 2.2e-16).

**Estimation (full sample).** All models with ARMA(1,1) conditional mean.

| Model | Innovations | Log-lik | AIC | BIC |
|---|---|---:|---:|---:|
| GARCH(1,1) | Student-t | 21176.95 | -6.4879 | -6.4806 |
| GJR-GARCH(1,1) | skew-t | 21317.99 | -6.5305 | -6.5211 |
| **EGARCH(1,1)** | skew-t | **21338.23** | **-6.5367** | **-6.5273** |

- A BIC grid search over ARMA(p,q)-GARCH(r,s), p,q,r,s ≤ 2, selects ARMA(1,1)-GARCH(2,1) for normal, Student-t and skew-t innovations, with only a marginal gain over GARCH(1,1).
- Asymmetric models capture the **leverage effect**: negative shocks raise future volatility more than positive ones (see the news impact curves below). Some sign bias remains in the standardized residuals.
- The **Nyblom test** rejects stability of `gamma1`, `skew` and `shape` in the EGARCH. Re-estimating the model year by year confirms that these parameters change considerably over time (structural change).

<p align="center">
  <img src="figures/ch2_nic_comparison_2014.png" width="49%">
  <img src="figures/ch3_egarch_yearly_parameters.png" width="40%">
</p>

**In-sample fit (1999–2024).** Proxy for the variance: r²ₜ.

| Model | MSE | QLIKE |
|---|---:|---:|
| GARCH | 6.934e-05 | -8.2846 |
| GJR-GARCH | 6.645e-05 | -8.3120 |
| **EGARCH** | **6.354e-05** | **-8.3147** |

**Out-of-sample (2020–2024, 1,257 days).** One-step-ahead forecasts, moving estimation window, parameters re-estimated every 25 days.

| Model | MSE | QLIKE |
|---|---:|---:|
| GARCH | 7.965e-05 | -3.8096 |
| GJR-GARCH | 7.882e-05 | -3.8230 |
| **EGARCH** | **7.306e-05** | **-3.8241** |

Diebold–Mariano tests:

| Comparison | DM (MSE) | p-value | DM (QLIKE) | p-value |
|---|---:|---:|---:|---:|
| GARCH vs EGARCH | -0.159 | 0.874 | -5.264 | 1.7e-07 |
| GJR-GARCH vs GARCH | 0.833 | 0.405 | 5.151 | 3.0e-07 |
| GJR-GARCH vs EGARCH | 0.226 | 0.821 | -0.960 | 0.337 |

Under MSE the three models are statistically equivalent; under QLIKE, the loss preferred for risk management, both asymmetric models significantly outperform the symmetric GARCH, while GJR-GARCH and EGARCH are not distinguishable. Accounting for the leverage effect improves volatility forecasts.

![Out-of-sample forecasts](figures/ch3_oos_forecasts_2020.png)

---

## Repository structure

```
├── thesis/                         full thesis (PDF, Italian)
├── data/                           Yahoo Finance snapshots used in the thesis
│   ├── GSPC.csv                    S&P 500, 1999-01-22 → 2024-12-30
│   ├── AAPL.csv                    Apple, 2005 → 2024 (Chapter 1)
│   └── FTSEMIB.csv                 FTSE MIB, 2000 → 2024 (Chapter 1)
├── R/
│   ├── 00_setup.R                  packages, paths, settings, plot theme
│   ├── utils.R                     data loading, plots, order search, NIC, losses, DM test
│   ├── 01_stochastic_processes.R   white noise, random walks          (Ch. 1.1)
│   ├── 02_stylized_facts_aapl.R    stylized facts of returns          (Ch. 1.2)
│   ├── 03_random_walk_vs_real_indices.R  GRW vs S&P 500 / FTSE MIB  (Ch. 1.2.3)
│   ├── 04_arch_garch_simulation.R  simulated ARCH(1), ARCH(4), GARCH(1,1) (Ch. 2)
│   ├── 05_news_impact_curves_2014.R  conditional vs historical vol, NICs (Ch. 2)
│   ├── 06_sp500_eda_mean_model.R   EDA, auto.arima, ARCH-LM test      (Ch. 3.1–3.2.1)
│   ├── 07_sp500_garch_estimation.R ARCH/GARCH/GJR/EGARCH, order search, Nyblom (Ch. 3.2.2)
│   ├── 08_egarch_parameter_stability.R  year-by-year EGARCH          (Ch. 3.2.2)
│   ├── 09_in_sample_evaluation.R   in-sample MSE / QLIKE              (Ch. 3.3.1)
│   └── 10_out_of_sample_backtest.R rolling forecasts + Diebold–Mariano (Ch. 3.3.2)
├── figures/                        all figures (generated)
├── output/                         tables as CSV + full rugarch reports (generated)
└── run_all.R
```

## How to run

Requires R ≥ 4.1 and:

```r
install.packages(c("here", "quantmod", "xts", "zoo", "rugarch", "forecast", "FinTS",
                   "tseries", "moments", "dplyr", "tidyr", "ggplot2", "patchwork"))
```

From the project root (or open `conditional-volatility-models-SP500.Rproj` in RStudio):

```bash
Rscript run_all.R
```

Each script can also be run on its own; script 09 uses the models saved by script 07. Data are read from `data/` so results do not change when Yahoo revises its history; delete a CSV to download it again. The full run takes roughly 20–30 minutes, mostly the order search in script 07 (`RUN_ORDER_SEARCH <- FALSE` skips it) and the rolling backtest.

## Methods in brief

- **Mean model:** `auto.arima` (AIC) on returns → MA(1); residuals uncorrelated but strongly heteroskedastic (Ljung–Box on squared residuals, Engle's LM test also implemented by hand).
- **Variance models** (`rugarch`): sGARCH, GJR-GARCH (Glosten, Jagannathan & Runkle, 1993), EGARCH (Nelson, 1991), estimated jointly with the mean by maximum likelihood with normal, Student-t and skew-t innovations.
- **Diagnostics:** weighted Ljung–Box and ARCH-LM tests on standardized residuals, sign-bias test, adjusted Pearson goodness of fit, Nyblom stability test (full output in `output/ch3_model_reports.txt`).
- **Forecast evaluation:** r²ₜ as volatility proxy, MSE and QLIKE losses (Patton, 2011), rolling-window backtest with `ugarchroll`, Diebold–Mariano tests (Diebold & Mariano, 1995).

## References

- Bollerslev, T. (1986). Generalized autoregressive conditional heteroskedasticity. *Journal of Econometrics*.
- Diebold, F. X. & Mariano, R. S. (1995). Comparing predictive accuracy. *Journal of Business & Economic Statistics*.
- Engle, R. F. (1982). Autoregressive conditional heteroscedasticity with estimates of the variance of United Kingdom inflation. *Econometrica*.
- Glosten, L. R., Jagannathan, R. & Runkle, D. E. (1993). On the relation between the expected value and the volatility of the nominal excess return on stocks. *Journal of Finance*.
- Nelson, D. B. (1991). Conditional heteroskedasticity in asset returns: a new approach. *Econometrica*.
- Pagan, A. R. & Schwert, G. W. (1990). Alternative models for conditional stock volatility. *Journal of Econometrics*.
- Patton, A. J. (2011). Volatility forecast comparison using imperfect volatility proxies. *Journal of Econometrics*.

## Author

**Lorenzo Da Villa**. Code released under the MIT License; data from Yahoo Finance.
