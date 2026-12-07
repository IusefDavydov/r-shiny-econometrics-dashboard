# R Shiny Econometrics Dashboard

An interactive R Shiny web application for macroeconomic and financial time series analysis, econometric modeling, and EViews-style hypothesis testing.

## Features

- **Time Series Visualization:** Interactive `plotly` charts (line, area, scatter, bar), series transformations (level, log return, percentage change, first difference), moving averages, ACF/PACF plots, and PNG/PDF export.
- **Descriptive Statistics:** Summary metrics (mean, median, SD, min, max, skewness, kurtosis, Jarque-Bera) with Excel and PDF export.
- **Correlation & Autocorrelation:** Pearson correlation heatmap, significance table, and ACF/PACF diagnostics.
- **Unit Root Tests:** ADF, KPSS, Zivot-Andrews (structural break), and Fourier ADF tests.
- **OLS Regression & Diagnostics:** Linear regression with optional log transformation, deterministic terms, White robust standard errors, Breusch-Godfrey, Breusch-Pagan, VIF, Jarque-Bera, and Word/PDF/Excel/TXT report exports.
- **ARIMA Forecasting:** Automatic (`auto.arima`) and manual ARIMA modeling with interactive forecasts and prediction intervals.
- **Cointegration & Causality (EViews Panel):**
  - VAR lag order selection criteria (`LogL`, `LR`, `FPE`, `AIC`, `SC`, `HQ`) and Pairwise Granger Causality tests.
  - Two-stage Johansen cointegration analysis (`Trace` and `Maximum Eigenvalue`).
  - Long-run estimation via **DOLS** and **FMOLS** with Bartlett / Newey-West long-run variance.

## Required R Packages

```r
install.packages(c(
  "shiny", "bslib", "readxl", "writexl", "gridExtra", "grid",
  "ggplot2", "plotly", "dplyr", "psych", "tseries", "lmtest",
  "car", "sandwich", "DT", "officer", "flextable", "forecast",
  "zoo", "urca", "fUnitRoots", "vars"
))
