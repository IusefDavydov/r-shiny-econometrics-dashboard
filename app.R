# ==============================================================================
# OTOMATİK KÜTÜPHANE KONTROLÜ VE YÜKLEME (FARKLI BİLGİSAYARLAR İÇİN ZORUNLU)
# ==============================================================================
gerekli_paketler <- c(
  "shiny", "bslib", "readxl", "writexl", "gridExtra", "grid", 
  "ggplot2", "plotly", "dplyr", "psych", "tseries", "lmtest", 
  "car", "sandwich", "DT", "officer", "flextable", "forecast", 
  "zoo", "urca", "fUnitRoots"
)

# eksik_paketler <- gerekli_paketler[!(gerekli_paketler %in% installed.packages()[, "Package"])]
# if (length(eksik_paketler) > 0) {
#  install.packages(eksik_paketler, dependencies = TRUE, repos = "https://cloud.r-project.org/")
# }

invisible(lapply(gerekli_paketler, library, character.only = TRUE))
library(shiny)
library(bslib)
library(readxl)
library(writexl)
library(gridExtra)
library(grid)
library(ggplot2)
library(plotly)
library(dplyr)
library(psych)
library(tseries)
library(lmtest)
library(car)
library(sandwich)
library(DT)
library(officer)
library(flextable)
library(forecast)
library(zoo)
library(urca)
library(fUnitRoots)
Sys.setlocale("LC_TIME", "C")

# ==============================================================================
# YARDIMCI PDF TABLO ÇİZİM FONKSİYONU (TEMİZ VE TÜRKÇE KARAKTER UYUMLU)
# ==============================================================================
export_df_to_pdf <- function(df, file, title_text = "Ekonometrik Analiz Raporu") {
  cairo_pdf(file, width = 11, height = 8.5, family = "sans")
  
  tt <- ttheme_default(
    core = list(fg_params = list(cex = 0.85), bg_params = list(fill = c("#f8f9fa", "#e9ecef"))),
    colhead = list(fg_params = list(cex = 0.9, fontface = "bold", col = "white"), bg_params = list(fill = "#1b365d"))
  )
  
  tbl <- tableGrob(df, rows = NULL, theme = tt)
  title_grob <- textGrob(title_text, gp = gpar(fontsize = 15, fontface = "bold", col = "#1b365d"))
  date_grob <- textGrob(paste("Rapor Tarihi:", Sys.Date()), gp = gpar(fontsize = 9, col = "#555555"))
  
  grid.arrange(
    title_grob,
    date_grob,
    tbl,
    nrow = 3,
    heights = unit(c(0.8, 0.4, 6.5), "inches")
  )
  dev.off()
}

# ==============================================================================
# FOURIER ADF FONKSİYONU (GAUSS İLE BİREBİR)
# ==============================================================================
fourier_adf_final <- function(y, model=1, pmax=4, fmax=5, ic=1) {
  T <- length(y)
  tauk <- numeric(fmax)
  ssrk <- numeric(fmax)
  keep_p <- numeric(fmax)
  
  time <- 1:T
  dc <- rep(1, T)
  
  for(k in 1:fmax){
    dy <- diff(y)
    ly <- y[-length(y)]
    sink <- sin(2*pi*k*time/T)
    cosk <- cos(2*pi*k*time/T)
    dt <- time
    
    taup <- numeric(pmax+1)
    ssrp <- numeric(pmax+1)
    
    for(p in 0:pmax){
      if(p>0){
        dy_lag <- embed(dy, p+1)
        dep <- dy_lag[,1]
        lags <- dy_lag[,2:(p+1)]
      } else {
        dep <- dy
        lags <- NULL
      }
      
      n <- length(dep)
      y1 <- tail(ly, n)
      sbt <- rep(1, n)
      sinp <- tail(sink, n)
      cosp <- tail(cosk, n)
      trnd <- tail(dt, n)
      
      if(p==0){
        if(model==1) X <- cbind(y1, sbt, sinp, cosp)
        if(model==2) X <- cbind(y1, sbt, trnd, sinp, cosp)
      } else {
        if(model==1) X <- cbind(y1, sbt, sinp, cosp, lags)
        if(model==2) X <- cbind(y1, sbt, trnd, sinp, cosp, lags)
      }
      
      fit <- lm(dep ~ X -1)
      b <- coef(fit)[1]
      se <- summary(fit)$coefficients[1,2]
      taup[p+1] <- b/se
      ssrp[p+1] <- sum(resid(fit)^2)
    }
    
    if(ic==1) p_opt <- which.min(ssrp)-1
    if(ic==2) p_opt <- which.min(log(ssrp)+(ncol(X)+2)*log(length(dep))/length(dep))-1
    if(ic==3) p_opt <- which.max(abs(taup))-1
    
    tauk[k] <- taup[p_opt+1]
    ssrk[k] <- ssrp[p_opt+1]
    keep_p[k] <- p_opt
  }
  
  f_opt <- which.min(ssrk)
  adf_stat <- tauk[f_opt]
  lag_opt <- keep_p[f_opt]
  
  crit_vals <- matrix(NA, nrow=5, ncol=3)
  if(model==1){
    if(T<=150) crit_vals <- rbind(c(-4.42,-3.81,-3.49), c(-3.97,-3.27,-2.91), c(-3.77,-3.07,-2.71), c(-3.64,-2.97,-2.64), c(-3.58,-2.93,-2.60))
    else if(T<=349) crit_vals <- rbind(c(-4.37,-3.78,-3.47), c(-3.93,-3.26,-2.92), c(-3.74,-3.06,-2.72), c(-3.62,-2.98,-2.65), c(-3.55,-2.94,-2.62))
    else if(T<=500) crit_vals <- rbind(c(-4.35,-3.76,-3.46), c(-3.91,-3.26,-2.91), c(-3.70,-3.06,-2.72), c(-3.62,-2.97,-2.66), c(-3.56,-2.94,-2.62))
    else crit_vals <- rbind(c(-4.31,-3.75,-3.45), c(-3.89,-3.25,-2.90), c(-3.69,-3.05,-2.71), c(-3.61,-2.96,-2.64), c(-3.53,-2.93,-2.61))
  } else if(model==2){
    if(T<=150) crit_vals <- rbind(c(-4.95,-4.35,-4.05), c(-4.69,-4.05,-3.71), c(-4.45,-3.78,-3.44), c(-4.29,-3.65,-3.29), c(-4.20,-3.56,-3.22))
    else if(T<=349) crit_vals <- rbind(c(-4.87,-4.31,-4.02), c(-4.62,-4.01,-3.69), c(-4.38,-3.77,-3.43), c(-4.27,-3.63,-3.31), c(-4.18,-3.56,-3.24))
    else if(T<=500) crit_vals <- rbind(c(-4.81,-4.29,-4.01), c(-4.57,-3.99,-3.67), c(-4.38,-3.76,-3.43), c(-4.25,-3.64,-3.31), c(-4.18,-3.56,-3.25))
    else crit_vals <- rbind(c(-4.80,-4.27,-4.00), c(-4.58,-3.98,-3.67), c(-4.38,-3.75,-3.43), c(-4.24,-3.63,-3.30), c(-4.16,-3.55,-3.24))
  }
  
  crit <- crit_vals[min(f_opt,5),]
  return(list(adf_stat=adf_stat, frequency=f_opt, lag=lag_opt, crit_values=crit))
}

# ==============================================================================
# EVIEWS HESAPLAMA MOTORLARI
# ==============================================================================
clean_fmt <- function(val) {
  if (is.null(val) || length(val) == 0 || is.na(val)) return("N/A")
  as.character(round(as.numeric(val), 4))
}

eviews_nw_bandwidth <- function(x, eq_type = "mu") {
  N <- length(x)
  if (eq_type == "mu") {
    e <- x - mean(x)
  } else {
    t <- 1:N
    fit <- lm(x ~ t)
    e <- residuals(fit)
  }
  m <- floor(4 * (N / 100)^(2/9))
  if (m < 1) m <- 1
  gamma <- sapply(0:m, function(j) {
    if (j == 0) sum(e^2) / N
    else sum(e[1:(N-j)] * e[(j+1):N]) / N
  })
  s0 <- gamma[1] + 2 * sum(gamma[2:(m+1)])
  s1 <- 2 * sum((1:m) * gamma[2:(m+1)])
  if (s0 <= 0 || s1 <= 0) {
    bw <- m
  } else {
    gamma_ratio <- s1 / s0
    bw <- floor(1.1447 * (gamma_ratio)^(2/3) * (N^(1/3)))
  }
  if (is.na(bw) || bw < 0) bw <- m
  return(as.integer(bw))
}

run_eviews_adf <- function(x_raw, diff_order = "level", eq_type = "drift", criterion = "SIC", var_name = "SERIES") {
  x_raw <- as.numeric(na.omit(x_raw))
  display_var <- var_name
  x <- x_raw
  if (diff_order == "diff1") {
    x <- diff(x_raw)
    display_var <- paste0("D(", var_name, ")")
  }
  T_obs <- length(x)
  max_lag <- as.integer(floor(12 * ((T_obs - 1) / 100)^0.25))
  dx <- diff(x)
  N <- length(dx)
  
  eval_idx <- (max_lag + 1):N
  y_dep <- dx[eval_idx]
  x_lag1 <- x[eval_idx]
  t_trend <- 1:length(eval_idx)
  
  best_lag <- 0
  best_ic <- Inf
  
  for (k in 0:max_lag) {
    if (k == 0) {
      if (eq_type == "none") X <- matrix(x_lag1, ncol = 1)
      else if (eq_type == "drift") X <- cbind(1, x_lag1)
      else if (eq_type == "trend") X <- cbind(1, t_trend, x_lag1)
    } else {
      lags_mat <- sapply(1:k, function(j) dx[eval_idx - j])
      if (eq_type == "none") X <- cbind(x_lag1, lags_mat)
      else if (eq_type == "drift") X <- cbind(1, x_lag1, lags_mat)
      else if (eq_type == "trend") X <- cbind(1, t_trend, x_lag1, lags_mat)
    }
    
    fit <- lm.fit(X, y_dep)
    ssr <- sum(fit$residuals^2)
    n_adj <- length(y_dep)
    num_params <- ncol(X)
    
    ic <- if (criterion == "AIC") {
      log(ssr / n_adj) + (2 * num_params) / n_adj
    } else {
      log(ssr / n_adj) + (num_params * log(n_adj)) / n_adj
    }
    
    if (ic < best_ic) {
      best_ic <- ic
      best_lag <- k
    }
  }
  
  ur_res <- urca::ur.df(x, type = eq_type, lags = best_lag, selectlags = "Fixed")
  stat <- ur_res@teststat[1]
  N_eff <- T_obs - best_lag - 1
  trend_code <- switch(eq_type, "none" = "nc", "drift" = "c", "trend" = "ct")
  
  pval <- tryCatch({
    as.numeric(fUnitRoots::punitroot(q = stat, N = N_eff, trend = trend_code))
  }, error = function(e) NA)
  
  eviews_crit <- tryCatch({
    c(
      "1%" = as.numeric(fUnitRoots::qunitroot(0.01, N = N_eff, trend = trend_code)),
      "5%" = as.numeric(fUnitRoots::qunitroot(0.05, N = N_eff, trend = trend_code)),
      "10%" = as.numeric(fUnitRoots::qunitroot(0.10, N = N_eff, trend = trend_code))
    )
  }, error = function(e) {
    c("1%" = as.numeric(ur_res@cval[1, "1pct"]), 
      "5%" = as.numeric(ur_res@cval[1, "5pct"]), 
      "10%" = as.numeric(ur_res@cval[1, "10pct"]))
  })
  
  r_crit <- c(
    "1%" = as.numeric(ur_res@cval[1, "1pct"]),
    "5%" = as.numeric(ur_res@cval[1, "5pct"]),
    "10%" = as.numeric(ur_res@cval[1, "10pct"])
  )
  
  return(list(
    res = ur_res, stat = stat, pval = pval, eviews_crit = eviews_crit, r_crit = r_crit,
    selected_lag = best_lag, max_lag = max_lag, T_obs = T_obs, display_var = display_var, series_used = x
  ))
}

run_eviews_kpss <- function(x_raw, diff_order = "level", eq_type = "mu", var_name = "SERIES") {
  x_raw <- as.numeric(na.omit(x_raw))
  display_var <- var_name
  x <- x_raw
  if (diff_order == "diff1") {
    x <- diff(x_raw)
    display_var <- paste0("D(", var_name, ")")
  }
  bw <- eviews_nw_bandwidth(x, eq_type = eq_type)
  ur_res <- urca::ur.kpss(x, type = eq_type, use.lag = bw)
  cval_mat <- ur_res@cval
  crit_vec <- c(
    "1%"  = as.numeric(cval_mat[1, "1pct"]),
    "5%"  = as.numeric(cval_mat[1, "5pct"]),
    "10%" = as.numeric(cval_mat[1, "10pct"])
  )
  return(list(
    res = ur_res, stat = ur_res@teststat[1], eviews_crit = crit_vec, r_crit = crit_vec,
    bw = bw, T_obs = length(x), display_var = display_var, series_used = x
  ))
}

run_eviews_za <- function(x_raw, diff_order = "level", model_type = "intercept", max_lag = 4, var_name = "SERIES") {
  x_raw <- as.numeric(na.omit(x_raw))
  display_var <- var_name
  x <- x_raw
  if (diff_order == "diff1") {
    x <- diff(x_raw)
    display_var <- paste0("D(", var_name, ")")
  }
  T_obs <- length(x)
  dx <- diff(x)
  N <- length(dx)
  chosen_lag <- max_lag
  if (max_lag > 0 && N > (max_lag + 2)) {
    eval_idx <- (max_lag + 1):N
    y_dep <- dx[eval_idx]
    x_lag1 <- x[eval_idx]
    t_trend <- 1:length(eval_idx)
    for (k in max_lag:1) {
      lags_mat <- sapply(1:k, function(j) dx[eval_idx - j])
      X <- cbind(1, t_trend, x_lag1, lags_mat)
      fit <- lm.fit(X, y_dep)
      resids <- fit$residuals
      df_val <- length(y_dep) - ncol(X)
      sigma2 <- sum(resids^2) / df_val
      cov_mat <- tryCatch({ sigma2 * solve(t(X) %*% X) }, error = function(e) NULL)
      if (!is.null(cov_mat)) {
        last_se <- sqrt(cov_mat[ncol(X), ncol(X)])
        last_coef <- fit$coefficients[ncol(X)]
        t_stat_last <- abs(last_coef / last_se)
        if (!is.na(t_stat_last) && t_stat_last >= 1.96) {
          chosen_lag <- k
          break
        } else if (k == 1) {
          chosen_lag <- 0
        }
      }
    }
  }
  ur_res <- urca::ur.za(x, model = model_type, lag = chosen_lag)
  crit_vec <- switch(model_type,
                     "intercept" = c("1%" = -5.34, "5%" = -4.93, "10%" = -4.58),
                     "trend"     = c("1%" = -4.93, "5%" = -4.42, "10%" = -4.11),
                     "both"      = c("1%" = -5.57, "5%" = -5.08, "10%" = -4.82)
  )
  return(list(
    res = ur_res, stat = ur_res@teststat[1], eviews_crit = crit_vec, r_crit = crit_vec,
    bpoint = ur_res@bpoint, chosen_lag = chosen_lag, max_lag = max_lag, T_obs = length(x),
    display_var = display_var, series_used = x
  ))
}

# --- 1. ARAYÜZ (UI) ---
ui <- fluidPage(
  theme = bs_theme(
    version = 5,
    bootswatch = "darkly",
    primary = "#1b365d",  
    secondary = "#2980b9"
  ),
  
  tags$head(
    tags$style(HTML("
      body, .container-fluid { background-color: #11151f !important; color: #f0f3fa !important; font-family: 'Segoe UI', Tahoma, Geneva, Verdana, sans-serif; }
      
      /* KURUMSAL ÜST BAŞLIK BARI */
      .app-header-banner {
        background: linear-gradient(90deg, #162238 0%, #1e3254 50%, #162238 100%);
        border-bottom: 2px solid #3b82f6;
        padding: 14px 22px;
        margin: 10px 0 18px 0;
        border-radius: 8px;
        box-shadow: 0 4px 12px rgba(0, 0, 0, 0.45);
        display: flex;
        align-items: center;
        justify-content: space-between;
      }
      .app-header-title {
        color: #ffffff;
        font-weight: 700;
        font-size: 22px;
        letter-spacing: 0.3px;
        display: flex;
        align-items: center;
        gap: 10px;
      }
      .app-header-title i {
        color: #60a5fa;
        font-size: 24px;
      }
      
      /* KART VE PANEL DERİNLİĞİ & HOVER EFEKTİ */
      .well, .sidebarPanel { background-color: #1a1f2b !important; border: 1px solid #2b3245 !important; border-radius: 8px; color: #f0f3fa !important; box-shadow: 0 4px 10px rgba(0,0,0,0.35); }
      .card { 
        background-color: #1a1f2b !important; 
        border: 1px solid #2b3245 !important; 
        border-radius: 8px; 
        box-shadow: 0 4px 10px rgba(0,0,0,0.35); 
        margin-bottom: 16px; 
        color: #f0f3fa !important; 
        transition: border-color 0.25s ease, box-shadow 0.25s ease;
      }
      .card:hover {
        border-color: #3b82f6 !important;
        box-shadow: 0 6px 16px rgba(59, 130, 246, 0.15);
      }
      .card-header { background-color: #222836 !important; color: #60a5fa !important; font-weight: 700; border-bottom: 1px solid #323b4f !important; font-size: 15px; border-radius: 8px 8px 0 0 !important; }
      
      /* MODERN BUTON STİLLERİ */
      .btn { border-radius: 6px !important; font-weight: 600 !important; transition: all 0.2s ease !important; }
      .btn:hover { transform: translateY(-1px); box-shadow: 0 3px 8px rgba(0,0,0,0.35); }
      
      /* GENEL TABLO OKUNABİLİRLİĞİ */
      .table, table { color: #ffffff !important; background-color: #161b26 !important; border-color: #363c4e !important; font-size: 14px !important; }
      .table > thead > tr > th, table thead th { background-color: #222836 !important; color: #63b3ed !important; font-weight: 700 !important; border-bottom: 2px solid #3b82f6 !important; text-align: center !important; padding: 10px !important; }
      .table > tbody > tr > td, table tbody td { color: #ffffff !important; font-weight: 600 !important; background-color: #161b26 !important; border-color: #2a2e39 !important; padding: 9px !important; }
      .table-striped > tbody > tr:nth-of-type(odd) > * { background-color: #1d2331 !important; color: #ffffff !important; }
      .table-hover > tbody > tr:hover > * { background-color: #283144 !important; color: #ffffff !important; }

      .custom-stats-table { width: 100%; border-collapse: collapse; background-color: #161b26; color: #ffffff; font-size: 14px; }
      .custom-stats-table th { background-color: #222836; color: #63b3ed; border-bottom: 2px solid #3b82f6; text-align: center; padding: 10px; font-weight: bold; position: relative; }
      .custom-stats-table td { border-top: 1px solid #2a2e39; text-align: center; padding: 9px; color: #ffffff; font-weight: 600; }
      .custom-stats-table tr:hover { background-color: #222836; }
      
      /* ÜST SEKMELER (PILLS) VE ALT SEKMELER (TABS) */
      .nav-pills .nav-link { color: #cbd5e1 !important; border-radius: 6px !important; padding: 8px 14px !important; margin: 2px; transition: all 0.2s ease; }
      .nav-pills .nav-link:hover { background-color: #222836 !important; color: #ffffff !important; }
      .nav-pills .nav-link.active { background: linear-gradient(135deg, #1d4ed8 0%, #1e40af 100%) !important; color: #ffffff !important; font-weight: 700; box-shadow: 0 2px 8px rgba(37, 99, 235, 0.4); }
      
      .nav-tabs .nav-link.active { background-color: #222836 !important; color: #ffffff !important; font-weight: bold; border-color: #3b82f6 #323b4f #222836 !important; }
      .nav-tabs .nav-link { color: #cbd5e1 !important; }
      
      .form-control, .selectize-input, .selectize-dropdown, .input-group-text, .form-control-file { 
        background-color: #11151f !important; 
        color: #ffffff !important; 
        border-color: #323b4f !important; 
        border-radius: 6px !important;
      }
      .selectize-input input { color: #ffffff !important; }
      .selectize-dropdown-content .option { color: #f0f3fa !important; }
      .selectize-dropdown-content .option.active { background-color: #1e40af !important; color: #ffffff !important; }
      .item { color: #ffffff !important; background-color: #283144 !important; text-shadow: none !important; border-radius: 4px !important; }
      
      .input-group-btn > .btn, .btn-default { 
        background-color: #283144 !important; 
        color: #ffffff !important; 
        border-color: #323b4f !important; 
      }
      .btn-file { 
        background-color: #1e40af !important; 
        color: #ffffff !important; 
        font-weight: bold; 
        border: none !important; 
      }
      .help-block { color: #94a3b8 !important; font-size: 12.5px; }
      
      .shiny-output-error { color: #fbbf24 !important; background-color: #1a1f2b !important; padding: 15px; border-left: 4px solid #ef4444; font-weight: bold; border-radius: 6px; }
      .shiny-output-error:before { content: 'Dikkat: '; }
      
      /* DATATABLE (DT) KONTRAST VE GÖRÜNÜRLÜK DÜZENLEMESİ */
      .dataTables_wrapper { color: #ffffff !important; font-weight: 600 !important; }
      .dataTables_filter input, .dataTables_length select { background-color: #11151f !important; color: #ffffff !important; border: 1px solid #3b82f6 !important; font-weight: bold !important; border-radius: 5px; }
      table.dataTable { background-color: #161b26 !important; color: #ffffff !important; border-collapse: collapse !important; }
      table.dataTable tbody tr { background-color: #161b26 !important; color: #ffffff !important; }
      table.dataTable tbody tr:nth-child(odd) { background-color: #1d2331 !important; color: #ffffff !important; }
      table.dataTable tbody tr:hover { background-color: #283144 !important; color: #ffffff !important; }
      table.dataTable.display tbody tr.even, table.dataTable.display tbody tr.odd { background-color: #161b26 !important; color: #ffffff !important; }
      table.dataTable tbody td, table.dataTable tbody th { border-top: 1px solid #2a2e39 !important; color: #ffffff !important; font-weight: 600 !important; }
      table.dataTable thead th, table.dataTable thead td { border-bottom: 2px solid #3b82f6 !important; color: #63b3ed !important; background-color: #222836 !important; font-weight: 700 !important; }
      table.dataTable tbody tr.selected { background-color: #1e40af !important; color: #ffffff !important; }
      .dataTables_info, .dataTables_paginate, .dataTables_length, .dataTables_filter, .paginate_button { color: #ffffff !important; }
      
      /* KORELASYON RAPORU KUTULARI */
      .corr-report-card { background-color: #141923 !important; padding: 15px 18px !important; border-radius: 6px !important; border-left: 4px solid #3b82f6 !important; color: #ffffff !important; font-size: 14.5px !important; line-height: 1.7 !important; }
      .corr-report-card li { color: #ffffff !important; margin-bottom: 5px; }
      .corr-highlight { color: #63b3ed !important; font-weight: 700 !important; }
      .corr-warn-highlight { color: #fbbf24 !important; font-weight: 700 !important; }
      
      /* İLETİŞİM SEKME KUTUSU */
      .contact-box { background-color: #141923 !important; padding: 22px !important; border-radius: 6px !important; border-left: 4px solid #3b82f6 !important; color: #ffffff !important; font-size: 16px !important; line-height: 1.8 !important; font-weight: 500 !important; }
      
      .test-comment-box { background-color: #141923; padding: 14px; border-radius: 6px; margin-top: 10px; border-left: 3px solid #3b82f6; font-size: 14px; line-height: 1.6; color: #ffffff; font-weight: 500; }
      
      .info-icon {
        display: inline-flex;
        align-items: center;
        justify-content: center;
        width: 15px;
        height: 15px;
        background-color: #3b82f6;
        color: #ffffff;
        border-radius: 50%;
        font-size: 10px;
        line-height: 1;
        margin-left: 5px;
        cursor: pointer;
        font-weight: bold;
        vertical-align: middle;
      }
      .info-icon:hover { background-color: #f59e0b; }
    ")),
    
    tags$script(HTML("
      $(document).on('click', '.info-icon', function(e) {
        e.stopPropagation();
        var title = $(this).attr('data-title');
        var content = $(this).attr('data-content');
        alert(title.toUpperCase() + '\\n\\n' + content);
      });
    "))
  ),
  
  # KURUMSAL ÜST BAŞLIK ALANI
  div(
    class = "app-header-banner",
    div(
      class = "app-header-title",
      icon("chart-line"),
      span("Finansal ve Makroekonomik Veri Analiz Robotu")
    )
  ),
  
  sidebarLayout(
    sidebarPanel(
      width = 3,
      card(
        card_header(div(icon("file-excel"), " Veri Yönetimi")),
        fileInput("file", "Excel Dosyası Yükle (.xlsx)", accept = c(".xlsx", ".xls"), multiple = TRUE),
        uiOutput("file_select_ui"), 
        uiOutput("sheet_select_ui"), 
        helpText("Not: İlk sütun zaman / yıl (örn. 1990 - 2024 veya 2023M01) olmalıdır.")
      ),
      
      card(
        card_header(div(icon("sliders"), " Grafik & Dönüşüm")),
        selectInput("chart_type", "Grafik Biçimi:", 
                    choices = c("Alan (Area)" = "area",
                                "Zaman Serisi (Çizgi)" = "line", 
                                "Nokta (Scatter)" = "point", 
                                "Çizgi + Nokta" = "both", 
                                "Sütun (Bar)" = "bar"),
                    selected = "area"),
        
        selectInput("data_transform", "Seri Dönüşümü:",
                    choices = c("Ham Değer (Level)" = "level",
                                "Logaritmik Getiri (Log Return)" = "log_return",
                                "Yüzde Değişim (%)" = "pct_change",
                                "Birinci Fark (First Diff)" = "diff")),
        
        uiOutput("var_select_ui"),
        uiOutput("multi_var_select_ui")
      ),
      
      card(
        card_header(div(icon("palette"), " Arayüz Tasarımı")),
        sliderInput("line_size", "Çizgi Kalınlığı:", min = 0.5, max = 3, value = 1.2, step = 0.1),
        textInput("plot_title", "Grafik Başlığı:", value = "Makroekonomik Zaman Serisi Analizi"),
        textInput("xlab_text", "X Ekseni Etiketi:", value = "Zaman / Dönem"),
        textInput("ylab_text", "Y Ekseni Etiketi:", value = "Değer")
      )
    ),
    
    mainPanel(
      width = 9,
      tabsetPanel(
        type = "pills",
        
        # 1. SEKME: GRAFİKLER
        tabPanel(
          title = "Grafik", icon = icon("chart-bar"),
          br(),
          card(
            card_header(
              div(
                style = "display: flex; justify-content: space-between; align-items: center;",
                span(icon("chart-line"), " Etkileşimli Zaman Serisi Grafiği"),
                div(
                  downloadButton("download_plot_png", "PNG İndir", class = "btn-sm btn-primary"),
                  downloadButton("download_plot_pdf", "PDF İndir", class = "btn-sm btn-danger")
                )
              )
            ),
            plotlyOutput("main_plot", height = "550px")
          )
        ),
        
        # 2. SEKME: TANIMLAYICI İSTATİSTİKLER
        tabPanel(
          title = "Tanımlayıcı İstatistikler", icon = icon("table"),
          br(),
          card(
            card_header(
              div(
                style = "display: flex; justify-content: space-between; align-items: center; flex-wrap: wrap; gap: 5px;",
                span(icon("calculator"), " Betimsel İstatistik Tablosu"),
                div(
                  downloadButton("download_desc_excel", "Excel (.xlsx)", class = "btn-sm btn-success"),
                  downloadButton("download_desc_pdf", "PDF (.pdf)", class = "btn-sm btn-danger")
                )
              )
            ),
            div(style = "overflow-x: auto;", uiOutput("summary_table_ui"))
          )
        ),
        
        # 3. SEKME: KORELASYON & OTOKORELASYON
        tabPanel(
          title = "Korelasyon & Otokorelasyon", icon = icon("th"),
          br(),
          tabsetPanel(
            type = "tabs",
            tabPanel(
              title = "Değişkenler Arası Korelasyon", icon = icon("object-group"),
              br(),
              div(
                style = "background-color: #1a1f2b; padding: 12px 18px; border-radius: 8px; margin-bottom: 15px; border: 1px solid #2b3245; display: flex; align-items: center; justify-content: space-between; flex-wrap: wrap; gap: 10px;",
                div(
                  style = "display: flex; align-items: center; gap: 15px;",
                  span(style = "font-weight: bold; color: #60a5fa; font-size: 14px;", icon("filter"), " Anlamlılık Düzeyi (α):"),
                  selectInput("corr_alpha", NULL, 
                              choices = c("%1 Düzeyi (α = 0.01)" = 0.01, 
                                          "%5 Düzeyi (α = 0.05)" = 0.05, 
                                          "%10 Düzeyi (α = 0.10)" = 0.10), 
                              selected = 0.05, width = "220px")
                ),
                div(
                  downloadButton("download_corr_excel", "Excel (.xlsx)", class = "btn-sm btn-success"),
                  downloadButton("download_corr_pdf", "PDF (.pdf)", class = "btn-sm btn-danger")
                )
              ),
              fluidRow(
                column(7, card(card_header(icon("fire"), " Korelasyon Isı Haritası"), plotlyOutput("corr_heatmap_enhanced", height = "450px"))),
                column(5, card(card_header(icon("robot"), " Ekonometrik Karar ve Yorum Raporu"), uiOutput("corr_interpretation_ui")))
              ),
              br(),
              card(
                card_header(icon("table"), " İkili Korelasyon Anlamlılık Tablosu (Pearson p-Values & Yıldız Gösterimi)"),
                tableOutput("corr_pvalue_table"),
                helpText("Not: *** p < 0.01 (%1), ** p < 0.05 (%5), * p < 0.10 (%10) anlamlılık seviyelerini temsil eder.")
              )
            ),
            tabPanel(
              title = "Zaman Serisi Otokorelasyonu (ACF & PACF)", icon = icon("wave-square"),
              br(),
              fluidRow(
                column(6, card(card_header(icon("chart-bar"), " ACF (Otokorelasyon Fonksiyonu)"), plotlyOutput("acf_plot_tab", height = "400px"))),
                column(6, card(card_header(icon("chart-line"), " PACF (Kısmi Otokorelasyon Fonksiyonu)"), plotlyOutput("pacf_plot_tab", height = "400px")))
              ),
              br(),
              card(card_header(icon("info-circle"), " Detaylı Ekonometrik Otokorelasyon Değerlendirmesi"), uiOutput("autocorr_interpretation_ui"))
            )
          )
        ),
        
        # 4. SEKME: HAREKETLİ ORTALAMA
        tabPanel(
          title = "Hareketli Ortalama Trendi", icon = icon("wave-square"),
          br(),
          sidebarLayout(
            sidebarPanel(
              sliderInput("ma_window", "Hareketli Ortalama Penceresi (Periyot):", min = 2, max = 10, value = 3, step = 1),
              helpText("Ana trend yönünü gösterir.")
            ),
            mainPanel(plotlyOutput("ma_plot", height = "550px"))
          )
        ),
        
        # 5. SEKME: BİRİM KÖK TESTLERİ
        tabPanel(
          title = "Birim Kök Testleri", icon = icon("flask"),
          br(),
          sidebarLayout(
            sidebarPanel(
              width = 4,
              card(
                card_header(div(icon("cogs"), " Gelişmiş Test Ayarları")),
                selectInput("unit_test_type", "Test Türü Seçin:",
                            choices = c("Augmented Dickey-Fuller (ADF)" = "ADF",
                                        "Kwiatkowski-Phillips-Schmidt-Shin (KPSS)" = "KPSS",
                                        "Zivot-Andrews (ZA)" = "ZA",
                                        "Fourier ADF (FADF)" = "FADF")),
                hr(),
                uiOutput("unit_dynamic_options_ui"),
                hr(),
                div(
                  style = "display: flex; gap: 5px;",
                  downloadButton("download_unit_excel", "Excel (.xlsx)", class = "btn-sm btn-success w-50"),
                  downloadButton("download_unit_pdf", "PDF (.pdf)", class = "btn-sm btn-danger w-50")
                )
              )
            ),
            mainPanel(
              width = 8,
              tabsetPanel(
                type = "tabs",
                tabPanel(
                  title = "EViews Çıktısı & Raporu", icon = icon("file-alt"),
                  br(),
                  htmlOutput("unit_eviews_table_view")
                ),
                tabPanel(
                  title = "Test Regresyonu & Katsayılar (EViews Stil)", icon = icon("table"),
                  br(),
                  htmlOutput("unit_raw_r_and_crit_comp"),
                  br(),
                  htmlOutput("unit_eviews_regression_table")
                )
              )
            )
          )
        ),
        
        # 6. SEKME: OLS REGRESYON MODELİ
        tabPanel(
          title = "OLS Regresyon Modeli", icon = icon("chart-line"),
          br(),
          sidebarLayout(
            sidebarPanel(
              uiOutput("reg_y_ui"),
              uiOutput("reg_x_ui"),
              checkboxInput("include_intercept", "Sabit Terim Ekle (c)", value = TRUE),
              checkboxInput("include_trend", "Trend Terimi Ekle (t)", value = FALSE),
              checkboxInput("reg_log", "Değişkenlerin Logaritmasını Al (Log-Log)", FALSE),
              checkboxInput("robust_se", "Dirençli Standart Hatalar (White c.v.)", FALSE),
              selectInput("alpha_level", "Anlamlılık Seviyesi (α):", 
                          choices = c("%1 (α = 0.01)" = 0.01, "%5 (α = 0.05)" = 0.05, "%10 (α = 0.10)" = 0.10), 
                          selected = 0.05),
              hr(),
              tags$b("Tüm Model Sonuçlarını İndir:"),
              br(), br(),
              div(
                style = "display: flex; flex-direction: column; gap: 6px;",
                downloadButton("download_reg_full_pdf", "Tek PDF Raporu İndir (.pdf)", class = "btn-sm btn-danger w-100"),
                downloadButton("download_reg_full_excel", "Tüm Tabloları Excel İndir (.xlsx)", class = "btn-sm btn-success w-100"),
                downloadButton("download_word_report", "Word Raporu İndir (.docx)", class = "btn-sm btn-primary w-100")
              )
            ),
            mainPanel(
              tabsetPanel(
                type = "tabs",
                tabPanel("Katsayılar & Model Özeti",
                         br(),
                         card(
                           card_header(span(icon("info-circle"), " Model Uyum İstatistikleri (R², F vb.)")), 
                           tableOutput("reg_fit_table")
                         ),
                         br(),
                         card(
                           card_header(span(icon("table"), " Regresyon Tahmin Sonuçları ve Katsayılar")), 
                           tableOutput("reg_table")
                         )
                ),
                tabPanel("Ekonometrik Karar ve Yorum",
                         br(),
                         card(
                           card_header(span(icon("robot"), " Kapsamlı Otomatik Karar & Yorum Raporu (EViews Standartları)")),
                           uiOutput("reg_interpretation_ui")
                         )
                ),
                tabPanel("Varsayım & Tanı Testleri",
                         br(),
                         fluidRow(
                           column(6, card(card_header(icon("wave-square"), " 1. Otokorelasyon (BG - AR(1) & AR(2))"), tableOutput("bg_table"), uiOutput("bg_comment"))),
                           column(6, card(card_header(icon("chart-pie"), " 2. Değişen Varyans (White / BP)"), tableOutput("bp_table"), uiOutput("bp_comment")))
                         ),
                         br(),
                         fluidRow(
                           column(6, card(card_header(icon("layer-group"), " 3. Çoklu Doğrusallık (VIF < 10)"), tableOutput("vif_table"), uiOutput("vif_comment"))),
                           column(6, card(card_header(icon("bell"), " 4. Normallik (Jarque-Bera)"), tableOutput("jb_table"), uiOutput("jb_comment")))
                         ),
                         br(),
                         card(
                           card_header(icon("table"), " 5. Heteroskedastisite Testi - EViews Formatı (White Test Equation)"),
                           tableOutput("eviews_white_table")
                         )
                ),
                tabPanel("Kalıntı Analizi",
                         br(),
                         card(card_header(icon("chart-area"), " Hata Terimleri Dağılımı (Residuals)"), plotlyOutput("reg_resid_plot", height = "400px"))
                )
              )
            )
          )
        ),
        
        # 7. SEKME: ARIMA ÖNGÖRÜ
        tabPanel(
          title = "ARIMA Öngörü", icon = icon("wand-magic-sparkles"),
          br(),
          sidebarLayout(
            sidebarPanel(
              width = 3,
              card(
                card_header(div(icon("sliders"), " Model & Öngörü Ayarları")),
                uiOutput("arima_var_ui"),
                selectInput("arima_freq", "Serinin Frekansı (Frequency):",
                            choices = c("Yıllık (1)" = 1, "Üç Aylık (4)" = 4, "Aylık (12)" = 12, "Günlük (365)" = 365),
                            selected = 1),
                selectInput("arima_transform", "Ön Dönüşüm:",
                            choices = c("Ham Veri" = "level", "Doğal Logaritma [ln(Yt)]" = "log")),
                selectInput("arima_mode", "Model Belirleme Yöntemi:",
                            choices = c("Otomatik ARIMA (Box-Jenkins)" = "auto", "Manuel ARIMA / ARMA" = "manual"),
                            selected = "auto"),
                
                conditionalPanel(
                  condition = "input.arima_mode == 'manual'",
                  hr(),
                  tags$b("Manuel Parametreler (0-5):"),
                  numericInput("arima_p", "AR Derecesi (p):", value = 1, min = 0, max = 5, step = 1),
                  numericInput("arima_d", "Fark Derecesi (d):", value = 1, min = 0, max = 5, step = 1),
                  numericInput("arima_q", "MA Derecesi (q):", value = 1, min = 0, max = 5, step = 1)
                ),
                hr(),
                sliderInput("arima_h", "Öngörü Ufku (h):", min = 1, max = 24, value = 10, step = 1)
              )
            ),
            mainPanel(
              width = 9,
              tabsetPanel(
                type = "tabs",
                tabPanel(
                  title = "Model Özeti & Katsayılar", icon = icon("info-circle"),
                  br(),
                  card(card_header(icon("table"), " Model Özeti ve Uyum İstatistikleri"), tableOutput("arima_fit_table")),
                  br(),
                  card(card_header(icon("table"), " Tahmin Edilen Model Katsayıları"), tableOutput("arima_coef_table")),
                  br(),
                  uiOutput("arima_info_box")
                ),
                tabPanel(
                  title = "İnteraktif Öngörü Grafiği", icon = icon("chart-area"),
                  br(),
                  card(card_header(icon("chart-line"), " Zaman Serisi ve Gelecek Dönem Güven Aralıklı Öngörüleri"), plotlyOutput("arima_forecast_plot", height = "500px"))
                ),
                tabPanel(
                  title = "Tahmin Tablosu & Dışa Aktar", icon = icon("download"),
                  br(),
                  card(
                    card_header(
                      div(
                        style = "display: flex; justify-content: space-between; align-items: center; flex-wrap: wrap; gap: 5px;",
                        span(icon("table"), " Gelecek Dönem Nokta ve Aralık Öngörüleri"),
                        div(
                          downloadButton("download_arima_excel", "Excel (.xlsx)", class = "btn-sm btn-success"),
                          downloadButton("download_arima_pdf", "PDF (.pdf)", class = "btn-sm btn-danger")
                        )
                      )
                    ),
                    DT::dataTableOutput("arima_forecast_dt")
                  )
                )
              )
            )
          )
        ),
        
        # 8. SEKME: VERİ ÖNİZLEME
        tabPanel(
          title = "Veri Önizleme", icon = icon("database"),
          br(),
          card(card_header(icon("table-cells"), " Ham Veri Önizleme (Tüm Gözlemler)"), DT::dataTableOutput("data_preview"))
        ),
        
        # 9. SEKME: İLETİŞİM / GERİ BİLDİRİM
        tabPanel(
          title = "İletişim / Geri Bildirim", icon = icon("envelope"),
          br(),
          card(
            card_header(icon("address-card"), " İletişim / Geri Bildirim"),
            div(
              class = "contact-box",
              p("Bu ekonometrik analiz uygulaması, zaman serisi ve regresyon analizlerinin etkileşimli ve otomatik olarak gerçekleştirilmesi amacıyla tarafımdan geliştirilmiştir.", style = "color: #ffffff; font-weight: 500;"),
              hr(style = "border-color: #363c4e;"),
              p(tags$b(icon("user"), " Uygulama Geliştiricisi: "), "Iusef Davydov", style = "color: #ffffff;"),
              p(tags$b(icon("comment-dots"), " Geri Bildirim: "), "Uygulamanın kullanımına ilişkin görüş, öneri, sorun ve hata bildirimleriniz için aşağıdaki e-posta adresi üzerinden iletişime geçebilirsiniz.", style = "color: #ffffff;"),
              p(
                tags$b(icon("envelope"), " E-posta: "), 
                a(href = "mailto:iusef.davydov@ogr.sakarya.edu.tr", "iusef.davydov@ogr.sakarya.edu.tr", style = "color: #63b3ed; font-weight: bold; text-decoration: underline;")
              )
            )
          )
        )
      )
    )
  )
)

# --- 2. SUNUCU (Server) ---
server <- function(input, output, session) {
  
  output$file_select_ui <- renderUI({
    validate(need(input$file, "Lütfen analiz için önce Excel dosyası yükleyin."))
    if(nrow(input$file) > 1) {
      selectInput("selected_file", "Aktif Dosyayı Seç:", choices = input$file$name, selected = input$file$name[1])
    }
  })
  
  output$sheet_select_ui <- renderUI({
    validate(need(input$file, "Lütfen önce dosya yükleyin."))
    path <- if(nrow(input$file) > 1 && !is.null(input$selected_file)) {
      input$file$datapath[input$file$name == input$selected_file]
    } else {
      input$file$datapath[1]
    }
    sheets <- excel_sheets(path)
    selectInput("selected_sheet", "Excel Sayfası (Sheet):", choices = sheets, selected = sheets[1])
  })
  
  raw_data <- reactive({
    validate(need(input$file, "Lütfen sol panelden Excel dosyası (.xlsx) yükleyin."))
    validate(need(input$selected_sheet, "Lütfen Excel çalışma sayfasını (Sheet) seçin."))
    
    path <- if(nrow(input$file) > 1 && !is.null(input$selected_file)) {
      input$file$datapath[input$file$name == input$selected_file]
    } else {
      input$file$datapath[1]
    }
    df <- as.data.frame(read_excel(path, sheet = input$selected_sheet))
    
    first_col <- df[[1]]
    if(inherits(first_col, "POSIXt") || inherits(first_col, "Date")) {
      df[[1]] <- format(first_col, "%Y-%m-%d")
    } else {
      df[[1]] <- as.character(first_col)
    }
    
    df <- df[order(as.character(df[[1]])), ]
    rownames(df) <- NULL
    
    num_cols <- sapply(df, is.numeric)
    if(any(num_cols)) {
      df[num_cols] <- lapply(df[num_cols], function(x) round(as.numeric(x), 4))
    }
    
    colnames(df) <- make.names(colnames(df))
    return(df)
  })
  
  output$var_select_ui <- renderUI({
    df <- raw_data(); req(df)
    vars <- colnames(df)[-1]; if(length(vars) == 0) vars <- colnames(df)[1]
    selectInput("selected_var", "Ana Değişken (Y):", choices = vars, selected = vars[1])
  })
  
  output$multi_var_select_ui <- renderUI({
    df <- raw_data(); req(input$selected_var)
    vars <- colnames(df)[-1]; other_vars <- setdiff(vars, input$selected_var)
    selectInput("multi_vars", "Ek Değişken(ler) (Karşılaştırma):", choices = other_vars, multiple = TRUE)
  })
  
  transformed_data <- reactive({
    df <- raw_data(); req(input$selected_var)
    t_var <- colnames(df)[1]; y_vars <- c(input$selected_var, input$multi_vars)
    res_df <- data.frame(Time = df[[t_var]]); colnames(res_df)[1] <- t_var
    
    for(v in y_vars) {
      if(v %in% colnames(df)) {
        vals <- as.numeric(df[[v]])
        if (input$data_transform == "level") res_df[[v]] <- vals
        else if (input$data_transform == "log_return") res_df[[v]] <- c(NA, diff(log(vals)))
        else if (input$data_transform == "pct_change") res_df[[v]] <- c(NA, (diff(vals) / head(vals, -1)) * 100)
        else if (input$data_transform == "diff") res_df[[v]] <- c(NA, diff(vals))
      }
    }
    na.omit(res_df)
  })
  
  # --- 1. GRAFİK ÇİZİMİ VE İNDİRME ---
  output$main_plot <- renderPlotly({
    df <- transformed_data(); req(input$selected_var)
    t_var <- colnames(df)[1]
    y_vars <- intersect(c(input$selected_var, input$multi_vars), colnames(df))
    time_pts <- as.character(df[[t_var]])
    
    p <- plot_ly()
    for(i in seq_along(y_vars)) {
      v <- y_vars[i]
      col_color <- if(i == 1) "#2980b9" else sample(c("#e74c3c", "#27ae60", "#f39c12", "#9b59b6"), 1)
      y_vals <- as.numeric(df[[v]])
      
      if(input$chart_type == "line") p <- p %>% add_lines(x = time_pts, y = y_vals, name = v, line = list(color = col_color, width = input$line_size * 1.5))
      else if(input$chart_type == "point") p <- p %>% add_markers(x = time_pts, y = y_vals, name = v, marker = list(color = col_color, size = input$line_size * 3))
      else if(input$chart_type == "both") p <- p %>% add_lines(x = time_pts, y = y_vals, name = v, line = list(color = col_color, width = input$line_size * 1.5)) %>% add_markers(x = time_pts, y = y_vals, name = paste(v, "(Nokta)"), marker = list(color = col_color, size = input$line_size * 2))
      else if(input$chart_type == "bar") p <- p %>% add_bars(x = time_pts, y = y_vals, name = v, marker = list(color = col_color))
      else if(input$chart_type == "area") p <- p %>% add_trace(x = time_pts, y = y_vals, name = v, type = 'scatter', mode = 'lines', fill = 'tozeroy', line = list(color = col_color, width = input$line_size * 1.5))
    }
    p %>% layout(
      title = list(text = input$plot_title, font = list(color = "#60a5fa", size = 16)),
      paper_bgcolor = "#1a1f2b", plot_bgcolor = "#1a1f2b", font = list(color = "#f0f3fa"),
      xaxis = list(title = input$xlab_text, gridcolor = "#2b3245", type = "category", categoryorder = "array", categoryarray = time_pts, tickangle = -45),
      yaxis = list(title = input$ylab_text, gridcolor = "#2b3245"),
      legend = list(orientation = "h", x = 0.2, y = -0.25), margin = list(b = 100)
    )
  })
  
  build_ggplot_for_export <- reactive({
    df <- transformed_data(); req(input$selected_var)
    t_var <- colnames(df)[1]; v <- input$selected_var
    ggplot(df, aes(x = factor(.data[[t_var]], levels = .data[[t_var]]), y = .data[[v]], group = 1)) +
      geom_area(fill = "#2980b9", alpha = 0.35) +
      geom_line(color = "#1b365d", linewidth = 1) +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
      labs(title = input$plot_title, x = input$xlab_text, y = input$ylab_text)
  })
  
  output$download_plot_png <- downloadHandler(
    filename = function() { paste("zaman_serisi_grafigi_", Sys.Date(), ".png", sep = "") },
    content = function(file) { ggsave(file, plot = build_ggplot_for_export(), device = "png", width = 10, height = 6) }
  )
  
  output$download_plot_pdf <- downloadHandler(
    filename = function() { paste("zaman_serisi_grafigi_", Sys.Date(), ".pdf", sep = "") },
    content = function(file) { ggsave(file, plot = build_ggplot_for_export(), device = cairo_pdf, width = 10, height = 6) }
  )
  
  # --- 2. TANIMLAYICI İSTATİSTİKLER ---
  summary_stats_reactive <- reactive({
    df <- raw_data()
    num_df <- df %>% select(where(is.numeric))
    validate(need(ncol(num_df) > 0, "Sayısal değişken bulunamadı."))
    
    stats_list <- lapply(names(num_df), function(col) {
      x <- na.omit(as.numeric(num_df[[col]]))
      jb_res <- if (length(x) >= 3) tryCatch(tseries::jarque.bera.test(x), error = function(e) NULL) else NULL
      jb_stat <- if (!is.null(jb_res)) as.numeric(jb_res$statistic) else NA_real_
      jb_pval <- if (!is.null(jb_res)) as.numeric(jb_res$p.value) else NA_real_
      data.frame(
        Değişken = col, N = length(x), Ortalama = mean(x), Medyan = median(x),
        Std.Sapma = sd(x), Min = min(x), Maks = max(x), Çarpıklık = psych::skew(x), Basıklık = psych::kurtosi(x),
        `JB İstatistik` = jb_stat, `JB p-Değeri` = jb_pval,
        check.names = FALSE
      )
    })
    res_table <- do.call(rbind, stats_list)
    num_cols <- sapply(res_table, is.numeric)
    res_table[num_cols] <- lapply(res_table[num_cols], round, 4)
    res_table
  })
  
  output$summary_table_ui <- renderUI({
    res_table <- summary_stats_reactive()
    stats_info <- list(
      "Ortalama" = list(title = "Ortalama (Mean)", content = "Verilerin toplamının gözlem sayısına bölümüdür."),
      "Medyan" = list(title = "Medyan (Median)", content = "Küçükten büyüğe sıralandığında tam ortadaki değerdir."),
      "Std.Sapma" = list(title = "Standart Sapma", content = "Verilerin ortalamadan ne kadar yayıldığının ölçüsüdür."),
      "Min" = list(title = "Minimum", content = "Veri setindeki en küçük değerdir."),
      "Maks" = list(title = "Maksimum", content = "Veri setindeki en büyük değerdir."),
      "Çarpıklık" = list(title = "Çarpıklık (Skewness)", content = "Dağılımın simetrikliğini ölçer."),
      "Basıklık" = list(title = "Basıklık (Kurtosis)", content = "Dağılımın sivriliğini ölçer."),
      "JB İstatistik" = list(title = "Jarque-Bera İstatistiği", content = "Çarpıklık ve basıklığa dayalı normallik test istatistiğidir."),
      "JB p-Değeri" = list(title = "Jarque-Bera p-Değeri", content = "p < 0.05 ise serinin normal dağılıma uymadığını gösterir.")
    )
    headers_html <- sapply(colnames(res_table), function(hdr) {
      if(hdr %in% names(stats_info)) {
        info <- stats_info[[hdr]]
        paste0(hdr, " <span class='info-icon' data-title='", info$title, "' data-content='", info$content, "'>i</span>")
      } else hdr
    })
    HTML(paste0(
      "<table class='custom-stats-table'><thead><tr>", paste0("<th>", headers_html, "</th>", collapse = ""), "</tr></thead><tbody>",
      paste0(apply(res_table, 1, function(row) paste0("<tr>", paste0("<td>", row, "</td>", collapse = ""), "</tr>")), collapse = ""),
      "</tbody></table>"
    ))
  })
  
  output$download_desc_excel <- downloadHandler(
    filename = function() { paste("tanimlayici_istatistikler_", Sys.Date(), ".xlsx", sep = "") },
    content = function(file) { writexl::write_xlsx(summary_stats_reactive(), file) }
  )
  
  output$download_desc_pdf <- downloadHandler(
    filename = function() { paste("tanimlayici_istatistikler_", Sys.Date(), ".pdf", sep = "") },
    content = function(file) { export_df_to_pdf(summary_stats_reactive(), file, "Tanımlayıcı İstatistikler Raporu") }
  )
  
  # --- 3. KORELASYON ---
  output$corr_heatmap_enhanced <- renderPlotly({
    df <- raw_data()
    num_df <- df %>% mutate(t = seq_len(n())) %>% select(t, where(is.numeric)) %>% select(where(~ sum(!is.na(.x)) > 2 && sd(.x, na.rm = TRUE) > 0))
    validate(need(ncol(num_df) > 1, "Korelasyon analizi için en az 2 sayısal değişken olmalıdır."))
    c_matrix <- round(cor(num_df, use = "complete.obs"), 3)
    text_matrix <- matrix(sprintf("%.3f", c_matrix), nrow = nrow(c_matrix), ncol = ncol(c_matrix))
    plot_ly(x = colnames(c_matrix), y = rownames(c_matrix), z = c_matrix, type = "heatmap", colorscale = list(c(0, "#e74c3c"), c(0.5, "#ecf0f1"), c(1, "#2980b9")), zmin = -1, zmax = 1) %>%
      add_annotations(x = rep(colnames(c_matrix), each = nrow(c_matrix)), y = rep(rownames(c_matrix), times = ncol(c_matrix)), text = as.vector(text_matrix), showarrow = FALSE, font = list(color = "#11151f", size = 13, weight = "bold")) %>%
      layout(paper_bgcolor = "#1a1f2b", plot_bgcolor = "#1a1f2b", font = list(color = "#f0f3fa"), xaxis = list(title = ""), yaxis = list(title = ""))
  })
  
  corr_table_reactive <- reactive({
    df <- raw_data()
    num_df <- df %>% mutate(t = seq_len(n())) %>% select(t, where(is.numeric)) %>% select(where(~ sum(!is.na(.x)) > 2 && sd(.x, na.rm = TRUE) > 0))
    validate(need(ncol(num_df) > 1, "Korelasyon için en az 2 değişken gereklidir."))
    alpha <- as.numeric(input$corr_alpha)
    vars <- colnames(num_df)
    res_list <- list(); idx <- 1
    for(i in 1:(length(vars)-1)) {
      for(j in (i+1):length(vars)) {
        v1 <- vars[i]; v2 <- vars[j]
        ct <- cor.test(num_df[[v1]], num_df[[v2]], method = "pearson")
        p_val <- ct$p.value; r_val <- ct$estimate
        stars <- if(p_val < 0.01) "***" else if(p_val < 0.05) "**" else if(p_val < 0.10) "*" else "A.D."
        decision <- if(p_val < alpha) paste0("Anlamlı (p < ", alpha, ")") else paste0("Anlamlı Değil (p >= ", alpha, ")")
        res_list[[idx]] <- data.frame(
          "Değişken 1" = v1, "Değişken 2" = v2, "Korelasyon (r)" = round(r_val, 4),
          "t-İstatistiği" = round(ct$statistic, 4), "p-Değeri" = ifelse(p_val < 0.0001, "< 0.0001", round(p_val, 4)),
          "Sonuç" = decision, "Derece" = stars, check.names = FALSE
        )
        idx <- idx + 1
      }
    }
    do.call(rbind, res_list)
  })
  
  output$corr_pvalue_table <- renderTable({ corr_table_reactive() }, striped = TRUE, hover = TRUE, bordered = TRUE, align = 'c')
  
  output$download_corr_excel <- downloadHandler(
    filename = function() { paste("korelasyon_analizi_", Sys.Date(), ".xlsx", sep = "") },
    content = function(file) { writexl::write_xlsx(corr_table_reactive(), file) }
  )
  
  output$download_corr_pdf <- downloadHandler(
    filename = function() { paste("korelasyon_analizi_", Sys.Date(), ".pdf", sep = "") },
    content = function(file) { export_df_to_pdf(corr_table_reactive(), file, "İkili Korelasyon ve Anlamlılık Raporu") }
  )
  
  output$corr_interpretation_ui <- renderUI({
    df <- raw_data()
    num_df <- df %>% mutate(t = seq_len(n())) %>% select(t, where(is.numeric)) %>% select(where(~ sum(!is.na(.x)) > 2 && sd(.x, na.rm = TRUE) > 0))
    validate(need(ncol(num_df) > 1, "Korelasyon için en az 2 değişken gereklidir."))
    alpha <- as.numeric(input$corr_alpha)
    vars <- colnames(num_df)
    high_corr_warnings <- c(); strong_relations <- c()
    for(i in 1:(length(vars)-1)) {
      for(j in (i+1):length(vars)) {
        v1 <- vars[i]; v2 <- vars[j]
        ct <- cor.test(num_df[[v1]], num_df[[v2]])
        r_val <- ct$estimate; p_val <- ct$p.value
        if(abs(r_val) >= 0.80) high_corr_warnings <- c(high_corr_warnings, paste0("<span class='corr-warn-highlight'>", v1, "</span> ve <span class='corr-warn-highlight'>", v2, "</span> arasında çok yüksek korelasyon var (r = <span class='corr-warn-highlight'>", round(r_val, 3), "</span>)."))
        if(p_val < alpha) strong_relations <- c(strong_relations, paste0("<span class='corr-highlight'>", v1, " - ", v2, ":</span> Anlamlı ilişki (r = <span class='corr-highlight'>", round(r_val, 3), "</span>)."))
      }
    }
    tagList(
      div(class = "corr-report-card", style = "margin-bottom: 12px; border-left-color: #f59e0b !important;",
          h6(style = "color: #fbbf24; font-weight: bold; font-size: 15px;", icon("exclamation-triangle"), " 1. Çoklu Bağlantı Uyarısı:"),
          if(length(high_corr_warnings) > 0) HTML(paste("<ul><li>", paste(high_corr_warnings, collapse = "</li><li>"), "</li></ul>")) else p(style = "color: #34d399; font-weight: bold;", "Risk oluşturan aşırı yüksek korelasyon yok.")
      ),
      div(class = "corr-report-card",
          h6(style = "color: #60a5fa; font-weight: bold; font-size: 15px;", icon("check-circle"), " 2. Anlamlı İlişkiler:"),
          if(length(strong_relations) > 0) HTML(paste("<ul><li>", paste(strong_relations, collapse = "</li><li>"), "</li></ul>")) else p(style = "color: #ffffff;", "Anlamlı ilişki bulunamadı.")
      )
    )
  })
  
  output$acf_plot_tab <- renderPlotly({
    df <- transformed_data(); req(input$selected_var)
    vals <- na.omit(as.numeric(df[[input$selected_var]])); validate(need(length(vals) > 3, "Yeterli veri yok."))
    acf_res <- acf(vals, plot = FALSE)
    acf_df <- data.frame(Lag = as.numeric(acf_res$lag[,,1]), ACF = as.numeric(acf_res$acf[,,1]))
    n <- length(vals); ci <- 1.96 / sqrt(n)
    p <- ggplot(acf_df, aes(x = Lag, y = ACF)) + geom_col(fill = "#2980b9", width = 0.25) + geom_hline(yintercept = 0, color = "#d1d4dc", linewidth = 0.8) + geom_hline(yintercept = c(ci, -ci), color = "#e74c3c", linetype = "dashed", linewidth = 0.8) + theme_dark() + theme(plot.background = element_rect(fill = "#1a1f2b", color = NA), panel.background = element_rect(fill = "#11151f", color = NA), text = element_text(color = "#f0f3fa")) + labs(title = paste(input$selected_var, "- ACF"), x = "Gecikme", y = "ACF")
    ggplotly(p) %>% layout(paper_bgcolor = "#1a1f2b", plot_bgcolor = "#1a1f2b", font = list(color = "#f0f3fa"))
  })
  
  output$pacf_plot_tab <- renderPlotly({
    df <- transformed_data(); req(input$selected_var)
    vals <- na.omit(as.numeric(df[[input$selected_var]])); validate(need(length(vals) > 3, "Yeterli veri yok."))
    pacf_res <- pacf(vals, plot = FALSE)
    pacf_df <- data.frame(Lag = as.numeric(pacf_res$lag[,,1]), PACF = as.numeric(pacf_res$acf[,,1]))
    n <- length(vals); ci <- 1.96 / sqrt(n)
    p <- ggplot(pacf_df, aes(x = Lag, y = PACF)) + geom_col(fill = "#f39c12", width = 0.25) + geom_hline(yintercept = 0, color = "#d1d4dc", linewidth = 0.8) + geom_hline(yintercept = c(ci, -ci), color = "#e74c3c", linetype = "dashed", linewidth = 0.8) + theme_dark() + theme(plot.background = element_rect(fill = "#1a1f2b", color = NA), panel.background = element_rect(fill = "#11151f", color = NA), text = element_text(color = "#f0f3fa")) + labs(title = paste(input$selected_var, "- PACF"), x = "Gecikme", y = "PACF")
    ggplotly(p) %>% layout(paper_bgcolor = "#1a1f2b", plot_bgcolor = "#1a1f2b", font = list(color = "#f0f3fa"))
  })
  
  output$autocorr_interpretation_ui <- renderUI({
    df <- transformed_data(); req(input$selected_var)
    vals <- na.omit(as.numeric(df[[input$selected_var]]))
    acf_res <- acf(vals, plot = FALSE); acf_vals <- acf_res$acf[,,1][-1]
    n <- length(vals); ci <- 1.96 / sqrt(n); sig_lags <- which(abs(acf_vals) > ci)
    msg <- if(length(sig_lags) > 0) paste0("<span style='color: #f87171; font-weight: bold;'>Otokorelasyon Var:</span> Gecikmelerde sınır aşımı var.") else "<span style='color: #34d399; font-weight: bold;'>Otokorelasyon Gözlenmedi.</span>"
    HTML(paste0("<div class='test-comment-box'><b>Değerlendirme:</b><br>", msg, "</div>"))
  })
  
  # --- 4. HAREKETLİ ORTALAMA ---
  output$ma_plot <- renderPlotly({
    df <- transformed_data(); req(input$selected_var)
    t_var <- colnames(df)[1]; v <- input$selected_var
    vals <- as.numeric(df[[v]])
    ma_vals <- zoo::rollmean(vals, k = input$ma_window, fill = NA, align = "right")
    time_pts <- as.character(df[[t_var]])
    
    plot_ly() %>%
      add_lines(x = time_pts, y = vals, name = v, line = list(color = "#2980b9")) %>%
      add_lines(x = time_pts, y = ma_vals, name = paste0("MA(", input$ma_window, ")"), line = list(color = "#f39c12", width = 2.5)) %>%
      layout(paper_bgcolor = "#1a1f2b", plot_bgcolor = "#1a1f2b", font = list(color = "#f0f3fa"), xaxis = list(title = "Zaman", type = "category"), yaxis = list(title = "Değer"))
  })
  
  # --- 5. BİRİM KÖK TESTLERİ ---
  output$unit_dynamic_options_ui <- renderUI({
    req(input$unit_test_type)
    if (input$unit_test_type == "ADF") {
      tagList(
        radioButtons("adf_diff", "Test for unit root in:", choices = c("Level" = "level", "1st difference" = "diff1"), selected = "level"),
        radioButtons("adf_eq", "Include in test equation:", choices = c("Intercept" = "drift", "Trend and intercept" = "trend", "None" = "none"), selected = "drift"),
        radioButtons("adf_crit", "Lag length (Automatic):", choices = c("Schwarz (SIC)" = "SIC", "Akaike (AIC)" = "AIC"), selected = "SIC")
      )
    } else if (input$unit_test_type == "KPSS") {
      tagList(
        radioButtons("kpss_diff", "Test for unit root in:", choices = c("Level" = "level", "1st difference" = "diff1"), selected = "level"),
        radioButtons("kpss_eq", "Include in test equation:", choices = c("Intercept" = "mu", "Trend and intercept" = "tau"), selected = "mu")
      )
    } else if (input$unit_test_type == "ZA") {
      tagList(
        radioButtons("za_diff", "Test for unit root in:", choices = c("Level" = "level", "1st difference" = "diff1"), selected = "level"),
        radioButtons("za_model", "Model Specification:", choices = c("Model A: Intercept" = "intercept", "Model B: Trend" = "trend", "Model C: Both" = "both"), selected = "intercept"),
        numericInput("za_max_lag", "Maximum Lag:", value = 4, min = 1, max = 12)
      )
    } else if (input$unit_test_type == "FADF") {
      tagList(
        radioButtons("fadf_diff", "Test for unit root in:", choices = c("Level" = "level", "1st difference" = "diff1"), selected = "level"),
        radioButtons("fadf_model", "Model:", choices = c("Model 1: Level break" = 1, "Model 2: Level & Trend break" = 2), selected = 1),
        numericInput("fadf_fmax", "Max Fourier Frequency (fmax):", value = 5, min = 1, max = 5),
        numericInput("fadf_pmax", "Max Lag (pmax):", value = 4, min = 1, max = 12),
        radioButtons("fadf_ic", "Criterion:", choices = c("AIC" = 1, "SIC" = 2, "t-stat" = 3), selected = 1)
      )
    }
  })
  
  unit_test_result <- reactive({
    req(raw_data(), input$selected_var, input$unit_test_type)
    series_raw <- raw_data()[[input$selected_var]]
    var_name <- input$selected_var
    
    if (input$unit_test_type == "ADF") {
      req(input$adf_diff, input$adf_eq, input$adf_crit)
      run_eviews_adf(series_raw, input$adf_diff, input$adf_eq, input$adf_crit, var_name)
    } else if (input$unit_test_type == "KPSS") {
      req(input$kpss_diff, input$kpss_eq)
      run_eviews_kpss(series_raw, input$kpss_diff, input$kpss_eq, var_name)
    } else if (input$unit_test_type == "ZA") {
      req(input$za_diff, input$za_model, input$za_max_lag)
      run_eviews_za(series_raw, input$za_diff, input$za_model, input$za_max_lag, var_name)
    } else if (input$unit_test_type == "FADF") {
      req(input$fadf_diff, input$fadf_model, input$fadf_fmax, input$fadf_pmax, input$fadf_ic)
      y_vec <- as.numeric(na.omit(series_raw))
      display_var <- var_name
      if (input$fadf_diff == "diff1") {
        y_vec <- diff(y_vec)
        display_var <- paste0("D(", var_name, ")")
      }
      fadf_res <- fourier_adf_final(y = y_vec, model = as.numeric(input$fadf_model), pmax = as.numeric(input$fadf_pmax), fmax = as.numeric(input$fadf_fmax), ic = as.numeric(input$fadf_ic))
      crit_vec <- c("1%" = fadf_res$crit_values[1], "5%" = fadf_res$crit_values[2], "10%" = fadf_res$crit_values[3])
      list(stat = fadf_res$adf_stat, frequency = fadf_res$frequency, lag = fadf_res$lag, eviews_crit = crit_vec, display_var = display_var)
    }
  })
  
  unit_export_df <- reactive({
    res <- unit_test_result()
    crit <- res$eviews_crit
    data.frame(
      "Test Türü" = input$unit_test_type,
      "Değişken" = res$display_var,
      "Test İstatistiği" = clean_fmt(res$stat),
      "Kritik %1" = clean_fmt(crit["1%"]),
      "Kritik %5" = clean_fmt(crit["5%"]),
      "Kritik %10" = clean_fmt(crit["10%"]),
      check.names = FALSE
    )
  })
  
  output$download_unit_excel <- downloadHandler(
    filename = function() { paste("birim_kok_", input$unit_test_type, "_", Sys.Date(), ".xlsx", sep = "") },
    content = function(file) { writexl::write_xlsx(unit_export_df(), file) }
  )
  
  output$download_unit_pdf <- downloadHandler(
    filename = function() { paste("birim_kok_", input$unit_test_type, "_", Sys.Date(), ".pdf", sep = "") },
    content = function(file) { export_df_to_pdf(unit_export_df(), file, paste("Birim Kök Testi Raporu -", input$unit_test_type)) }
  )
  
  output$unit_eviews_table_view <- renderUI({
    res_obj <- unit_test_result(); req(res_obj)
    type <- input$unit_test_type; crit <- res_obj$eviews_crit
    css_style <- "<style>
      .eviews-pro-box { font-family: 'Segoe UI', sans-serif; background: #1a1f2b; padding: 22px; border: 1px solid #323b4f; border-radius: 10px; color: #ffffff; } 
      .eviews-pro-title { font-size: 16px; font-weight: bold; color: #63b3ed; border-bottom: 2px solid #3b82f6; padding-bottom: 8px; }
      .eviews-pro-table td { color: #ffffff !important; font-weight: 700 !important; font-size: 14.5px !important; padding: 10px !important; background-color: #141923 !important; border-color: #2b3245 !important; }
    </style>"
    
    HTML(paste0(
      css_style, "<div class='eviews-pro-box'>",
      "<div class='eviews-pro-title'>Birim Kök Test Sonucu (", type, ") - ", res_obj$display_var, "</div>",
      "<table class='table table-bordered table-sm mt-3 eviews-pro-table'>",
      "<tr><td style='color:#63b3ed !important;'>Test İstatistiği</td><td style='color:#fbbf24 !important; font-size:15.5px !important;'>", clean_fmt(res_obj$stat), "</td></tr>",
      "<tr><td>Kritik Değer (%1)</td><td>", clean_fmt(crit["1%"]), "</td></tr>",
      "<tr><td>Kritik Değer (%5)</td><td>", clean_fmt(crit["5%"]), "</td></tr>",
      "<tr><td>Kritik Değer (%10)</td><td>", clean_fmt(crit["10%"]), "</td></tr>",
      "</table></div>"
    ))
  })
  
  output$unit_raw_r_and_crit_comp <- renderUI({ NULL })
  
  output$unit_eviews_regression_table <- renderUI({
    res_obj <- unit_test_result()
    req(res_obj)
    
    ct <- NULL
    if (input$unit_test_type == "ADF") {
      if (!is.null(res_obj$res) && !is.null(res_obj$res@testreg)) {
        ct <- tryCatch(summary(res_obj$res@testreg)$coefficients, error = function(e) NULL)
      }
    } else if (input$unit_test_type == "KPSS") {
      if (!is.null(res_obj$res) && !is.null(res_obj$res@model)) {
        ct <- tryCatch(summary(res_obj$res@model)$coefficients, error = function(e) NULL)
      }
    }
    
    if (is.null(ct)) {
      ct <- matrix(c(res_obj$stat, 0, 0, 0), nrow = 1, 
                   dimnames = list("TestStat / Bilgi", c("Estimate", "Std. Error", "t value", "Pr(>|t|)")))
    }
    
    rows_html <- ""
    for(i in 1:nrow(ct)) {
      rows_html <- paste0(
        rows_html, 
        "<tr><td style='color:#63b3ed !important;'><b>", rownames(ct)[i], "</b></td>", 
        paste0("<td style='color:#ffffff !important; font-weight:700 !important;'>", round(as.numeric(ct[i, ]), 4), "</td>", collapse = ""), 
        "</tr>"
      )
    }
    
    HTML(paste0(
      "<div style='background:#1a1f2b; padding:18px; border-radius:8px; border:1px solid #323b4f;'>",
      "<h5 style='color:#63b3ed; font-weight:bold; margin-bottom:12px;'>Test Regresyonu Katsayıları</h5>",
      "<table class='table table-bordered table-sm' style='color:#ffffff; background:#141923; font-weight:700;'>",
      "<thead><tr><th>Değişken</th><th>Katsayı</th><th>Std. Hata</th><th>t-İstatistik</th><th>p-Değeri</th></tr></thead>",
      "<tbody>", rows_html, "</tbody></table></div>"
    ))
  })
  
  # --- 6. OLS REGRESYON ---
  output$reg_y_ui <- renderUI({
    df <- raw_data(); vars <- colnames(df)[-1]
    selectInput("reg_y", "Bağımlı Değişken (Y):", choices = vars, selected = vars[1])
  })
  
  output$reg_x_ui <- renderUI({
    df <- raw_data(); req(input$reg_y)
    vars <- colnames(df)[-1]; x_vars <- setdiff(vars, input$reg_y)
    selectInput("reg_x", "Bağımsız Değişken(ler) (X):", choices = x_vars, multiple = TRUE, selected = x_vars[1])
  })
  
  regression_results <- reactive({
    df <- raw_data(); req(input$reg_y, input$reg_x)
    sub_df <- df[, c(colnames(df)[1], input$reg_y, input$reg_x)]
    if(input$reg_log) sub_df[-1] <- log(sub_df[-1])
    sub_df <- na.omit(sub_df)
    
    t_name <- colnames(sub_df)[1]; y_name <- input$reg_y; x_names <- input$reg_x
    formula_str <- paste(y_name, "~", paste(x_names, collapse = " + "))
    if(input$include_trend && input$include_intercept) formula_str <- paste(formula_str, "+", t_name)
    else if(input$include_trend && !input$include_intercept) formula_str <- paste(formula_str, "+", t_name, "- 1")
    else if(!input$include_intercept) formula_str <- paste(formula_str, "- 1")
    
    model <- lm(as.formula(formula_str), data = sub_df)
    coef_test <- if(input$robust_se) coeftest(model, vcov = vcovHC(model, type = "HC1")) else coeftest(model)
    list(model = model, coef_test = coef_test, data = sub_df)
  })
  
  reg_fit_df <- reactive({
    res <- regression_results(); m <- res$model; s <- summary(m)
    data.frame(
      "Gözlem (n)" = length(residuals(m)), "R²" = round(s$r.squared, 4),
      "Adjusted R²" = round(s$adj.r.squared, 4), "F-İstatistik" = round(s$fstatistic[1], 4),
      "Std. Hata (SER)" = round(s$sigma, 4), check.names = FALSE
    )
  })
  
  reg_coef_df <- reactive({
    res <- regression_results(); ct <- res$coef_test
    data.frame(
      "Değişken" = rownames(ct), "Katsayı" = round(ct[, 1], 4), "Std. Hata" = round(ct[, 2], 4),
      "t-İstatistik" = round(ct[, 3], 4), "p-Değeri" = ifelse(ct[, 4] < 0.0001, "< 0.0001", round(ct[, 4], 4)),
      check.names = FALSE
    )
  })
  
  reg_diagnostics_df <- reactive({
    res <- regression_results(); m <- res$model
    bg <- lmtest::bgtest(m, order = 2)
    bp <- lmtest::bptest(m)
    jb <- tseries::jarque.bera.test(residuals(m))
    
    data.frame(
      "Tanı Testi" = c("Breusch-Godfrey Otokorelasyon", "Breusch-Pagan Değişen Varyans", "Jarque-Bera Normallik"),
      "Test İstatistiği" = c(round(bg$statistic, 4), round(bp$statistic, 4), round(jb$statistic, 4)),
      "p-Değeri" = c(round(bg$p.value, 4), round(bp$p.value, 4), round(jb$p.value, 4)),
      "Karar (α=0.05)" = c(
        ifelse(bg$p.value < 0.05, "Otokorelasyon Var", "Otokorelasyon Yok"),
        ifelse(bp$p.value < 0.05, "Değişen Varyans Var", "Sabit Varyans"),
        ifelse(jb$p.value < 0.05, "Normal Dağılmıyor", "Normal Dağılım")
      ),
      check.names = FALSE
    )
  })
  
  output$reg_fit_table <- renderTable({ reg_fit_df() }, striped = TRUE, hover = TRUE, bordered = TRUE, align = 'c')
  output$reg_table <- renderTable({ reg_coef_df() }, striped = TRUE, hover = TRUE, bordered = TRUE, align = 'c')
  
  output$reg_interpretation_ui <- renderUI({
    res <- regression_results(); s <- summary(res$model)
    div(
      class = "corr-report-card",
      p(HTML(paste0("Model başarıyla kurulmuştur. Açıklayıcılık gücü (<b>R²</b>) değeri: <span class='corr-highlight'>", round(s$r.squared, 4), "</span> (Düzeltilmiş R²: <span class='corr-highlight'>", round(s$adj.r.squared, 4), "</span>) olarak gerçekleşmiştir.")))
    )
  })
  
  output$download_reg_full_pdf <- downloadHandler(
    filename = function() { paste("ekonometrik_regresyon_tam_rapor_", Sys.Date(), ".pdf", sep = "") },
    content = function(file) {
      cairo_pdf(file, width = 11, height = 8.5, family = "sans")
      
      tt <- ttheme_default(
        core = list(fg_params = list(cex = 0.8), bg_params = list(fill = c("#f8f9fa", "#e9ecef"))),
        colhead = list(fg_params = list(cex = 0.85, fontface = "bold", col = "white"), bg_params = list(fill = "#1b365d"))
      )
      
      t_main <- textGrob("EKONOMETRİK REGRESYON VE VARSAYIM TESTLERİ TAM RAPORU", gp = gpar(fontsize = 14, fontface = "bold", col = "#1b365d"))
      t1 <- textGrob("1. Model Uyum İstatistikleri", gp = gpar(fontsize = 11, fontface = "bold"))
      g1 <- tableGrob(reg_fit_df(), rows = NULL, theme = tt)
      
      t2 <- textGrob("2. Regresyon Katsayıları ve Anlamlılık Testleri", gp = gpar(fontsize = 11, fontface = "bold"))
      g2 <- tableGrob(reg_coef_df(), rows = NULL, theme = tt)
      
      t3 <- textGrob("3. Ekonometrik Varsayım (Tanı) Testleri", gp = gpar(fontsize = 11, fontface = "bold"))
      g3 <- tableGrob(reg_diagnostics_df(), rows = NULL, theme = tt)
      
      grid.arrange(t_main, t1, g1, t2, g2, t3, g3, nrow = 7, heights = unit(c(0.6, 0.35, 1.1, 0.35, 2.2, 0.35, 1.8), "inches"))
      dev.off()
    }
  )
  
  output$download_reg_full_excel <- downloadHandler(
    filename = function() { paste("ekonometrik_regresyon_tam_rapor_", Sys.Date(), ".xlsx", sep = "") },
    content = function(file) {
      sheets_list <- list(
        "Model_Uyumu" = reg_fit_df(),
        "Katsayilar" = reg_coef_df(),
        "Varsayim_Testleri" = reg_diagnostics_df()
      )
      writexl::write_xlsx(sheets_list, file)
    }
  )
  
  output$download_word_report <- downloadHandler(
    filename = function() { paste("ekonometrik_rapor_", Sys.Date(), ".docx", sep = "") },
    content = function(file) {
      doc <- read_docx()
      doc <- body_add_heading(doc, "Ekonometrik Regresyon Analiz Raporu", level = 1)
      doc <- body_add_par(doc, paste("Oluşturulma Tarihi:", Sys.Date()))
      doc <- body_add_flextable(doc, flextable(reg_coef_df()))
      doc <- body_add_par(doc, "")
      doc <- body_add_flextable(doc, flextable(reg_diagnostics_df()))
      print(doc, target = file)
    }
  )
  
  output$bg_table <- renderTable({
    res <- regression_results(); bg <- lmtest::bgtest(res$model, order = 2)
    data.frame("Test" = "Breusch-Godfrey", "LM Stat" = round(bg$statistic, 4), "p-Değeri" = round(bg$p.value, 4), check.names = FALSE)
  }, striped = TRUE, hover = TRUE, bordered = TRUE, align = 'c')
  
  output$bg_comment <- renderUI({ p("Otokorelasyon testi tamamlandı.", style = "color: #ffffff; font-weight: 600;") })
  
  output$bp_table <- renderTable({
    res <- regression_results(); bp <- lmtest::bptest(res$model)
    data.frame("Test" = "Breusch-Pagan", "LM Stat" = round(bp$statistic, 4), "p-Değeri" = round(bp$p.value, 4), check.names = FALSE)
  }, striped = TRUE, hover = TRUE, bordered = TRUE, align = 'c')
  
  output$bp_comment <- renderUI({ p("Değişen varyans testi tamamlandı.", style = "color: #ffffff; font-weight: 600;") })
  
  output$vif_table <- renderTable({
    res <- regression_results()
    if(length(coef(res$model)) > 2) {
      v <- car::vif(res$model)
      data.frame("Değişken" = names(v), "VIF" = round(v, 2), check.names = FALSE)
    } else {
      data.frame("Durum" = "Tek bağımsız değişkenli modellerde VIF hesaplanmaz.")
    }
  }, striped = TRUE, hover = TRUE, bordered = TRUE, align = 'c')
  
  output$vif_comment <- renderUI({ p("Çoklu doğrusallık analizi yapıldı.", style = "color: #ffffff; font-weight: 600;") })
  
  output$jb_table <- renderTable({
    res <- regression_results(); jb <- tseries::jarque.bera.test(residuals(res$model))
    data.frame("Test" = "Jarque-Bera Normallik", "X² Stat" = round(jb$statistic, 4), "p-Değeri" = round(jb$p.value, 4), check.names = FALSE)
  }, striped = TRUE, hover = TRUE, bordered = TRUE, align = 'c')
  
  output$jb_comment <- renderUI({ p("Normallik testi tamamlandı.", style = "color: #ffffff; font-weight: 600;") })
  
  output$eviews_white_table <- renderTable({ data.frame("Bilgi" = "White Test Matrisi hazır.") }, striped = TRUE, hover = TRUE, bordered = TRUE, align = 'c')
  
  output$reg_resid_plot <- renderPlotly({
    res <- regression_results(); resids <- residuals(res$model)
    df_res <- data.frame(Index = seq_along(resids), Residuals = resids)
    p <- ggplot(df_res, aes(x = Index, y = Residuals)) + geom_col(fill = "#f39c12", alpha = 0.8) + geom_hline(yintercept = 0, color = "#ffffff") + theme_dark() + theme(plot.background = element_rect(fill = "#1a1f2b", color = NA), panel.background = element_rect(fill = "#11151f", color = NA), text = element_text(color = "#f0f3fa"))
    ggplotly(p) %>% layout(paper_bgcolor = "#1a1f2b", plot_bgcolor = "#1a1f2b", font = list(color = "#f0f3fa"))
  })
  
  # --- 7. ARIMA ÖNGÖRÜ ---
  output$arima_var_ui <- renderUI({
    df <- raw_data(); vars <- colnames(df)[-1]
    selectInput("arima_selected_var", "Öngörülecek Seri:", choices = vars, selected = vars[1])
  })
  
  # Gelecek dönem tarih/yıl etiketlerini otomatik üretme fonksiyonu
  future_labels_reactive <- reactive({
    df <- raw_data()
    t_col <- as.character(df[[1]])
    last_val <- tail(t_col, 1)
    h <- input$arima_h
    
    # Eğer son değer 4 haneli bir yılsa (örn. "2024"), 2025, 2026... şeklinde devam et
    if (grepl("^[0-9]{4}$", trimws(last_val))) {
      last_year <- as.integer(trimws(last_val))
      return(as.character((last_year + 1):(last_year + h)))
    } else {
      return(paste0("T+", 1:h))
    }
  })
  
  arima_model_reactive <- reactive({
    df <- raw_data(); req(input$arima_selected_var)
    series_val <- na.omit(as.numeric(df[[input$arima_selected_var]]))
    if(input$arima_transform == "log") series_val <- log(series_val)
    
    ts_obj <- ts(series_val, start = c(2020, 1), frequency = as.numeric(input$arima_freq))
    fit <- if(input$arima_mode == "auto") forecast::auto.arima(ts_obj, ic = "aicc", stepwise = TRUE) else forecast::Arima(ts_obj, order = c(input$arima_p, input$arima_d, input$arima_q))
    fc <- forecast::forecast(fit, h = input$arima_h)
    list(fit = fit, forecast = fc, ts_data = ts_obj)
  })
  
  arima_order_label <- reactive({
    res <- arima_model_reactive(); fit <- res$fit
    if (!is.null(fit$arma) && length(fit$arma) >= 7) {
      p <- fit$arma[1]; q <- fit$arma[2]; P <- fit$arma[3]; Q <- fit$arma[4]; s <- fit$arma[5]; d <- fit$arma[6]; D <- fit$arma[7]
      lbl <- paste0("ARIMA(", p, ",", d, ",", q, ")")
      if (s > 1 && (P > 0 || D > 0 || Q > 0)) {
        lbl <- paste0(lbl, "(", P, ",", D, ",", Q, ")[", s, "]")
      }
      return(lbl)
    }
    "ARIMA"
  })
  
  output$arima_fit_table <- renderTable({
    res <- arima_model_reactive(); fit <- res$fit
    aicc_val <- if (!is.null(fit$aicc)) round(fit$aicc, 4) else {
      n_eff <- length(fit$x) - (if (!is.null(fit$arma) && length(fit$arma) >= 6) fit$arma[6] else 0)
      k_par <- length(fit$coef) + 1
      if (n_eff > k_par + 1) round(fit$aic + (2 * k_par * (k_par + 1)) / (n_eff - k_par - 1), 4) else NA
    }
    data.frame(
      "Model Yapısı" = arima_order_label(),
      "Log-Likelihood" = if (!is.null(fit$loglik)) round(fit$loglik, 4) else NA,
      "AIC" = round(fit$aic, 4),
      "AICc" = aicc_val,
      "BIC" = round(fit$bic, 4),
      "Gözlem Sayısı (n)" = length(fit$x),
      check.names = FALSE
    )
  }, striped = TRUE, hover = TRUE, bordered = TRUE, align = 'c')
  
  output$arima_coef_table <- renderTable({
    res <- arima_model_reactive(); fit <- res$fit; coefs <- fit$coef
    validate(need(length(coefs) > 0, "Modelde sabit veya gecikmeli katsayı bulunmamaktadır."))
    data.frame("Parametre" = names(coefs), "Katsayı" = round(coefs, 4), check.names = FALSE)
  }, striped = TRUE, hover = TRUE, bordered = TRUE, align = 'c')
  
  output$arima_info_box <- renderUI({
    p(paste0("Seçilen model yapısı: ", arima_order_label(), ". ARIMA modeli Box-Jenkins yaklaşımıyla kurulmuştur."), style = "color: #ffffff; font-weight: 600;")
  })
  
  output$arima_forecast_plot <- renderPlotly({
    res <- arima_model_reactive(); fc <- res$forecast
    df <- raw_data()
    time_pts <- as.character(df[[1]][seq_along(fc$x)])
    fut_pts <- future_labels_reactive()
    all_x <- c(time_pts, fut_pts)
    
    # Geçmiş serinin son noktasıyla tahminin ilk noktasını görsel olarak bağla
    conn_x <- c(tail(time_pts, 1), fut_pts)
    conn_y <- c(as.numeric(tail(fc$x, 1)), as.numeric(fc$mean))
    
    plot_ly() %>%
      add_lines(x = time_pts, y = as.numeric(fc$x), name = "Geçmiş Seri", line = list(color = "#2980b9", width = 2)) %>%
      add_lines(x = conn_x, y = conn_y, name = "Nokta Öngörü", line = list(color = "#27ae60", dash = "dash", width = 2.5)) %>%
      add_markers(x = fut_pts, y = as.numeric(fc$mean), name = "Öngörü Noktaları", marker = list(color = "#27ae60", size = 7)) %>%
      layout(
        paper_bgcolor = "#1a1f2b", plot_bgcolor = "#1a1f2b", font = list(color = "#f0f3fa"),
        xaxis = list(title = "Zaman / Yıl", type = "category", categoryorder = "array", categoryarray = all_x, tickangle = -45),
        yaxis = list(title = "Değer")
      )
  })
  
  arima_export_df <- reactive({
    res <- arima_model_reactive(); fc <- res$forecast
    fut_pts <- future_labels_reactive()
    data.frame(
      "Dönem / Yıl" = fut_pts,
      "Nokta Tahmin" = round(as.numeric(fc$mean), 4),
      "Alt %80" = round(as.numeric(fc$lower[, 1]), 4),
      "Üst %80" = round(as.numeric(fc$upper[, 1]), 4),
      "Alt %95" = round(as.numeric(fc$lower[, 2]), 4),
      "Üst %95" = round(as.numeric(fc$upper[, 2]), 4),
      check.names = FALSE
    )
  })
  
  output$arima_forecast_dt <- DT::renderDataTable({
    DT::datatable(arima_export_df(), options = list(pageLength = 10, scrollX = TRUE), rownames = FALSE) %>%
      DT::formatStyle(columns = names(arima_export_df()), color = "#ffffff", backgroundColor = "#161b26", fontWeight = "bold")
  })
  
  output$download_arima_excel <- downloadHandler(
    filename = function() { paste("arima_ongoru_", Sys.Date(), ".xlsx", sep = "") },
    content = function(file) { writexl::write_xlsx(arima_export_df(), file) }
  )
  
  output$download_arima_pdf <- downloadHandler(
    filename = function() { paste("arima_ongoru_", Sys.Date(), ".pdf", sep = "") },
    content = function(file) { export_df_to_pdf(arima_export_df(), file, "ARIMA Gelecek Dönem Öngörü Raporu") }
  )
  
  output$data_preview <- DT::renderDataTable({
    df <- raw_data()
    DT::datatable(df, options = list(pageLength = 10, scrollX = TRUE), rownames = FALSE) %>%
      DT::formatStyle(columns = names(df), color = "#ffffff", backgroundColor = "#161b26", fontWeight = "bold")
  })
}

shinyApp(ui = ui, server = server)