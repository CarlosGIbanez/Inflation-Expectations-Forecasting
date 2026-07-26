# =============================================================================
# Proyecto Final Eco 2
#
# Integrantes: Carlos (VAR), Jonathan (ARIMA/ARIMAX), Raymundo (DL/ADL/ARDL),
#          José Luis "Pepe" (SARIMA + cambio estructural)
#
# Secciones:
#   0. Libraries
#   1. Data Loading & Preprocessing
#   2. Stationarity & Unit Root Tests
#   3. Carlos: VAR Models + DCC-GARCH + Rolling Window
#   4. Jonathan: ARIMA & ARIMAX + Rolling Window
#   5. Raymundo: DL / ADL / ARDL + Rolling Windows
#   6. Pepe: SARIMA & Structural Break
#   7. Model Comparison (Rolling Window Summary)
#   8. Forecasts (Top 5 Models)
# =============================================================================


# =============================================================================
# SECTION 0 — Libraries
# =============================================================================

paquetes <- c(
  "urca", "tseries", "forecast", "ggplot2", "dplyr", "tidyr", "lubridate",
  "vars", "rmgarch", "FinTS", "lmtest", "dynlm", "ARDL", "car", "sandwich",
  "strucchange"
)

for (pkg in paquetes) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cran.r-project.org")
    library(pkg, character.only = TRUE)
  }
}


# =============================================================================
# SECTION 1 — Data Loading & Preprocessing
# =============================================================================

# Load CSV using project-relative path (no setwd, no file.choose)
datos <- read.csv("Data/DATOS.csv", stringsAsFactors = FALSE)

# Parse date
datos$Fecha <- as.Date(datos$Fecha, format = "%d/%m/%Y")

# Row 301 (2026-05-01) has TIIE but no media or Inflacion — drop it
datos <- datos[!is.na(datos$media), ]

# Primera diferencia de la TIIE; prepend 0 to keep length = n
datos$dTIIE <- c(0, diff(datos$TIIE))

# Sample size after cleaning
n <- nrow(datos)   # 300

# ── Structural break dummies (Bai-Perron result, obs 49 and 244 in original) ──
# prim_quiebre: step dummy, 0 before obs 49, 1 from obs 49 onward
# segu_quiebre: step dummy, 0 before obs 244, 1 from obs 244 onward
prim_quiebre <- ifelse(seq_len(n) >= 49,  1L, 0L)
segu_quiebre <- ifelse(seq_len(n) >= 244, 1L, 0L)

# ── Univariate ts objects ──────────────────────────────────────────────────
ts_expected  <- ts(datos$media,     start = c(2001, 5), frequency = 12)
ts_inflation <- ts(datos$Inflacion, start = c(2001, 5), frequency = 12)
ts_TIIE      <- ts(datos$TIIE,      start = c(2001, 5), frequency = 12)
ts_dTIIE     <- ts(datos$dTIIE,     start = c(2001, 5), frequency = 12)

# ── Multivariate ts for Carlos (VAR) ──────────────────────────────────────
var_data <- cbind(
  Expected  = ts_expected,
  Inflation = ts_inflation,
  TIIE      = ts_TIIE,
  dTIIE     = ts_dTIIE
)

# ── Multivariate ts for Raymundo (DL/ADL/ARDL) ────────────────────────────
ts_Ray <- ts(
  data.frame(exp = datos$media, inf = datos$Inflacion, tasa = datos$TIIE),
  start = c(2001, 5),
  frequency = 12
)

# ── Exogenous dummy matrix for Carlos's VAR-with-dummies ─────────────────
d_2003  <- rep(0, n); d_2003[1:20]    <- 1   # inflation targeting
d_2008  <- rep(0, n); d_2008[75:104]  <- 1   # housing crisis
d_covid <- rep(0, n); d_covid[225:260] <- 1  # COVID

exo <- cbind(d_2003, d_2008, d_covid)

cat("=== Section 1 complete: n =", n, "observations (May 2001 – Apr 2026) ===\n")


# =============================================================================
# SECTION 2 — Stationarity & Unit Root Tests
# =============================================================================

evaluar_estacionariedad <- function(serie, nombre) {
  cat("\n──────────────────────────────────────────\n")
  cat("Serie:", nombre, "\n")

  # ADF (H0: raiz unitaria)
  adf_res <- ur.df(serie, type = "drift", selectlags = "AIC")
  tau <- adf_res@teststat[1]
  cv  <- adf_res@cval[1, ]   # 1%, 5%, 10%
  cat("ADF (ur.df) - estadistico tau:", round(tau, 3), "\n")
  cat("  Valores criticos: 1%=", cv[1], " 5%=", cv[2], " 10%=", cv[3], "\n")
  es_estacionaria_adf <- tau < cv[2]
  cat("  Conclusion ADF (5%): ",
      ifelse(es_estacionaria_adf, "Estacionaria I(0)", "NO estacionaria I(1)"), "\n")

  # KPSS (H0: estacionaria)
  kpss_res <- ur.kpss(serie, type = "mu", lags = "short")
  kstat <- kpss_res@teststat
  kcv   <- kpss_res@cval   # 10%, 5%, 2.5%, 1%
  cat("KPSS (ur.kpss) - estadistico:", round(kstat, 3), "\n")
  cat("  Valores criticos: 10%=", kcv[1], " 5%=", kcv[2],
      " 2.5%=", kcv[3], " 1%=", kcv[4], "\n")
  es_estacionaria_kpss <- kstat < kcv[2]
  cat("  Conclusion KPSS (5%): ",
      ifelse(es_estacionaria_kpss, "Estacionaria I(0)", "NO estacionaria I(1)"), "\n")

  cat(">>> Resumen:", nombre,
      "| ADF:", ifelse(es_estacionaria_adf, "I(0)", "I(1)"),
      "| KPSS:", ifelse(es_estacionaria_kpss, "I(0)", "I(1)"), "\n")
}

cat("\n=== SECTION 2: Stationarity & Unit Root Tests ===\n")
evaluar_estacionariedad(ts_expected,  "Expected (media)")
evaluar_estacionariedad(ts_inflation, "Inflation (Inflacion)")
evaluar_estacionariedad(ts_TIIE,      "TIIE")
evaluar_estacionariedad(ts_dTIIE,     "dTIIE (primera diferencia)")
# Expected: I(0); Inflation: I(0); TIIE: I(1); dTIIE: I(0)


# =============================================================================
# SECTION 3 — Carlos: VAR Models + DCC-GARCH + Rolling Window
# =============================================================================

cat("\n=== SECTION 3: Carlos — VAR Models ===\n")

# ── Helper functions ──────────────────────────────────────────────────────

plot_acf <- function(data) {
  for (i in seq_len(ncol(data))) {
    acf(data[, i],  main = colnames(data)[i], lag.max = 48)
    pacf(data[, i], main = "")
  }
}

model_tests <- function(model, data, lags, cause) {
  print(summary(model))
  cat("\n--- Portmanteau test (serial autocorrelation) ---\n")
  print(serial.test(model, lags.pt = lags, type = "PT.asymptotic"))
  plot_acf(data)
  cat("\n--- Multivariate ARCH-LM test ---\n")
  print(arch.test(model, lags.multi = 5))
  for (i in seq_len(ncol(data))) {
    plot(residuals(model)[, i]^2,
         type = "l",
         main = colnames(data)[i],
         ylab = "Squared residuals")
  }
  cat("\n--- Granger causality (cause =", cause, ") ---\n")
  print(causality(model, cause = cause))
}

# ── 3b. VAR with dTIIE (stationary specification) ─────────────────────────
cat("\n--- 3b. VAR(dTIIE) — stationary specification ---\n")
var_data_stat <- var_data[, c("Expected", "Inflation", "dTIIE")]

lag_sel_stat <- VARselect(var_data_stat, lag.max = 12, type = "const")
cat("Lag selection criteria:\n")
print(lag_sel_stat$selection)

var_stat <- VAR(var_data_stat, p = 12, type = "const")
model_tests(var_stat, var_data_stat, lags = 20, cause = "dTIIE")

# ── 3c. VAR with TIIE levels ───────────────────────────────────────────────
cat("\n--- 3c. VAR(TIIE levels) ---\n")
var_data_lev <- var_data[, c("Expected", "Inflation", "TIIE")]

lag_sel_lev <- VARselect(var_data_lev, lag.max = 12, type = "const")
cat("Lag selection criteria:\n")
print(lag_sel_lev$selection)

var_lev <- VAR(var_data_lev, p = 4, type = "const")
model_tests(var_lev, var_data_lev, lags = 20, cause = "TIIE")

# ── 3d. VAR with structural dummies (best VAR specification) ───────────────
cat("\n--- 3d. VAR+dummies (p=8, best specification) ---\n")
var_dum <- VAR(var_data_lev, p = 8, type = "const", exogen = exo)
model_tests(var_dum, var_data_lev, lags = 20, cause = "TIIE")

# ── 3e. DCC-GARCH on VAR residuals ────────────────────────────────────────
cat("\n--- 3e. DCC-GARCH on VAR+dummies residuals ---\n")
garch_spec <- ugarchspec(
  variance.model     = list(model = "sGARCH", garchOrder = c(1, 1)),
  mean.model         = list(armaOrder = c(0, 0), include.mean = FALSE),
  distribution.model = "norm"
)

dcc_spec <- dccspec(
  uspec        = multispec(replicate(3, garch_spec)),
  dccOrder     = c(1, 1),
  distribution = "mvnorm"
)

var_resid <- residuals(var_dum)
dcc_fit   <- dccfit(dcc_spec, data = var_resid)
show(dcc_fit)

par(mfrow = c(3, 1))
plot(dcc_fit, which = 2)   # conditional variances
par(mfrow = c(1, 1))
plot(dcc_fit, which = 4)   # dynamic correlations

std_resid <- residuals(dcc_fit)
cat("\nARCH-LM on DCC standardized residuals:\n")
for (i in 1:3) {
  test <- ArchTest(std_resid[, i], lags = 5)
  cat(colnames(var_data_lev)[i], "— p-value:", round(test$p.value, 4), "\n")
}

# ── 3f. Rolling Window — VAR+dummies (re-fitted correctly inside loop) ────

cat("\n--- 3f. Rolling Window — VAR+dummies (ventana=200, h=1) ---\n")
# Point forecasts only (no DCC re-fitting per step) for the global comparison.
# DCC-GARCH is used for full-sample inference in section 3e above.

ventana_var <- 200
h_var       <- 1
n_pasos_var <- n - ventana_var

real_var     <- numeric(n_pasos_var)
pred_var_dum <- numeric(n_pasos_var)

cat("VAR rolling window —", n_pasos_var, "steps\n")

for (i in seq_len(n_pasos_var)) {
  if (i %% 20 == 0) cat("Step", i, "of", n_pasos_var, "\n")

  end_i      <- ventana_var + i - 1
  y_train    <- var_data_lev[1:end_i, ]
  exo_train  <- exo[1:end_i, , drop = FALSE]
  exo_future <- exo[(end_i + 1):(end_i + h_var), , drop = FALSE]

  real_var[i] <- var_data_lev[end_i + h_var, "Expected"]

  fit_rw <- tryCatch(
    VAR(y_train, p = 8, type = "const", exogen = exo_train),
    error = function(e) NULL
  )
  if (is.null(fit_rw)) { pred_var_dum[i] <- NA; next }

  fcast_rw       <- predict(fit_rw, n.ahead = h_var, dumvar = exo_future)
  pred_var_dum[i] <- fcast_rw$fcst$Expected[h_var, "fcst"]
}

rmse_fn  <- function(r, p) sqrt(mean((r - p)^2, na.rm = TRUE))
mae_fn   <- function(r, p) mean(abs(r - p), na.rm = TRUE)
mape_fn  <- function(r, p) mean(abs((r - p) / r) * 100, na.rm = TRUE)

cat("VAR+dummies rolling metrics:\n")
cat("RMSE:", round(rmse_fn(real_var, pred_var_dum), 4), "\n")
cat("MAE: ", round(mae_fn(real_var, pred_var_dum), 4), "\n")
cat("MAPE:", round(mape_fn(real_var, pred_var_dum), 4), "%\n")


# =============================================================================
# SECTION 4 — Jonathann: ARIMA & ARIMAX + Rolling Window
# =============================================================================

cat("\n=== SECTION 4: Jhonatan — ARIMA & ARIMAX ===\n")

# ── 4-A. Raw series plot ───────────────────────────────────────────────────
p_serie <- autoplot(ts_expected) +
  labs(title    = "Expectativas Privadas de Inflacion",
       subtitle = "Serie mensual de Mayo 2001 a Abril 2026",
       x = "Anio", y = "Expectativa de Inflacion (%)") +
  theme_minimal(base_size = 13)
print(p_serie)

# ── 4-B. ADF test + ACF/PACF at level and first difference ────────────────
cat("ADF test (nivel):\n")
print(adf.test(ts_expected, alternative = "stationary"))

# ACF/PACF en nivel
par(mfrow = c(1, 2))
acf(ts_expected,       lag.max = 36, main = "ACF - Nivel")
pacf(ts_expected,      lag.max = 36, main = "PACF - Nivel")
par(mfrow = c(1, 1))

# ACF/PACF en primera diferencia
par(mfrow = c(1, 2))
acf(diff(ts_expected),  lag.max = 36, main = "ACF - Primera diferencia")
pacf(diff(ts_expected), lag.max = 36, main = "PACF - Primera diferencia")
par(mfrow = c(1, 1))

# Exogenous matrix for full sample
xreg_full <- cbind(TIIE = datos$TIIE, Inflacion = datos$Inflacion)

# ── 4a. ARIMA model grid search ───────────────────────────────────────────
cat("\n--- 4a. ARIMA grid search ---\n")
combinaciones <- expand.grid(p = 0:3, d = c(0, 1), q = 0:2)

resultados_arima <- do.call(rbind, lapply(seq_len(nrow(combinaciones)), function(i) {
  p <- combinaciones$p[i]; d <- combinaciones$d[i]; q <- combinaciones$q[i]
  tryCatch({
    m <- Arima(ts_expected, order = c(p, d, q))
    data.frame(
      Modelo = paste0("ARIMA(", p, ",", d, ",", q, ")"),
      AIC    = round(AIC(m), 2),
      BIC    = round(BIC(m), 2),
      RMSE   = round(sqrt(mean(residuals(m)^2)), 4)
    )
  }, error = function(e) NULL)
}))

cat("ARIMA grid results (sorted by AIC):\n")
print(resultados_arima[order(resultados_arima$AIC), ])

# Best: ARIMA(2,1,2)
modelo_arima <- Arima(ts_expected, order = c(2, 1, 2))
summary(modelo_arima)

# ── 4b. ARIMAX model grid search ──────────────────────────────────────────
cat("\n--- 4b. ARIMAX grid search ---\n")

resultados_arimax <- do.call(rbind, lapply(seq_len(nrow(combinaciones)), function(i) {
  p <- combinaciones$p[i]; d <- combinaciones$d[i]; q <- combinaciones$q[i]
  tryCatch({
    m <- Arima(ts_expected, order = c(p, d, q), xreg = xreg_full)
    data.frame(
      Modelo = paste0("ARIMAX(", p, ",", d, ",", q, ")"),
      AIC    = round(AIC(m), 2),
      BIC    = round(BIC(m), 2),
      RMSE   = round(sqrt(mean(residuals(m)^2)), 4)
    )
  }, error = function(e) NULL)
}))

cat("ARIMAX grid results (sorted by AIC):\n")
print(resultados_arimax[order(resultados_arimax$AIC), ])

# Best: ARIMAX(3,0,2)
modelo_arimax <- Arima(ts_expected, order = c(3, 0, 2), xreg = xreg_full)
summary(modelo_arimax)

# ── 4c. Residual diagnostics ──────────────────────────────────────────────
cat("\n--- 4c. Residual diagnostics ---\n")
cat("ARIMA(2,1,2) residuals:\n")
checkresiduals(modelo_arima)
Box.test(residuals(modelo_arima), lag = 12, type = "Ljung-Box")

cat("\nARIMAX(3,0,2) residuals:\n")
checkresiduals(modelo_arimax)
Box.test(residuals(modelo_arimax), lag = 12, type = "Ljung-Box")

# ── 4d. Rolling Window — ARIMA & ARIMAX (ventana=200, h=1) ───────────────
cat("\n--- 4d. Rolling Window — ARIMA & ARIMAX ---\n")
ventana <- 200
h       <- 1
n_pasos <- n - ventana

real        <- numeric(n_pasos)
pred_arima  <- numeric(n_pasos)
pred_arimax <- numeric(n_pasos)

for (i in seq_len(n_pasos)) {
  ts_train    <- ts_expected[i:(ventana + i - 1)]
  datos_train <- datos[i:(ventana + i - 1), ]
  datos_test  <- datos[ventana + i, ]

  real[i] <- ts_expected[ventana + i]

  xreg_train <- cbind(TIIE      = datos_train$TIIE,
                      Inflacion = datos_train$Inflacion)
  xreg_test  <- matrix(c(datos_test$TIIE, datos_test$Inflacion),
                       nrow = 1,
                       dimnames = list(NULL, c("TIIE", "Inflacion")))

  tryCatch({
    m_arima      <- Arima(ts_train, order = c(2, 1, 2))
    pred_arima[i] <- forecast(m_arima, h = h)$mean[1]
  }, error = function(e) { pred_arima[i] <<- NA })

  tryCatch({
    m_arimax       <- Arima(ts_train, order = c(3, 0, 2), xreg = xreg_train)
    pred_arimax[i] <- forecast(m_arimax, xreg = xreg_test, h = h)$mean[1]
  }, error = function(e) { pred_arimax[i] <<- NA })
}

cat("ARIMA(2,1,2) rolling metrics:\n")
cat("RMSE:", round(rmse_fn(real, pred_arima), 4),
    "MAE:", round(mae_fn(real, pred_arima), 4),
    "MAPE:", round(mape_fn(real, pred_arima), 4), "%\n")

cat("ARIMAX(3,0,2) rolling metrics:\n")
cat("RMSE:", round(rmse_fn(real, pred_arimax), 4),
    "MAE:", round(mae_fn(real, pred_arimax), 4),
    "MAPE:", round(mape_fn(real, pred_arimax), 4), "%\n")

# Comparative plot — derive dates from ts index (avoids reliance on datos$Fecha)
fechas_test <- date_decimal(as.numeric(time(ts_expected))[(ventana + 1):n])

df_plot_jh <- data.frame(
  Fecha = rep(fechas_test, 3),
  Valor = c(real, pred_arima, pred_arimax),
  Serie = rep(c("Real", "ARIMA(2,1,2)", "ARIMAX(3,0,2)"), each = n_pasos)
)

print(
  ggplot(df_plot_jh, aes(x = Fecha, y = Valor, color = Serie, linetype = Serie)) +
    geom_line(linewidth = 0.8) +
    scale_color_manual(values = c("Real"          = "black",
                                  "ARIMA(2,1,2)"  = "steelblue",
                                  "ARIMAX(3,0,2)" = "darkred")) +
    scale_linetype_manual(values = c("Real"          = "solid",
                                     "ARIMA(2,1,2)"  = "dashed",
                                     "ARIMAX(3,0,2)" = "dashed")) +
    labs(title    = "Validacion Rolling Window — ARIMA vs ARIMAX",
         subtitle = paste("Ventana:", ventana, "meses | Horizonte: 1 mes"),
         x = "Anio", y = "Expectativa de Inflacion (%)") +
    theme_minimal(base_size = 13)
)

# ── 4-C. Final comparative table — ARIMA vs ARIMAX ────────────────────────
cat("\n--- Tabla comparativa final ARIMA vs ARIMAX ---\n")
print(data.frame(
  Modelo = c("ARIMA(2,1,2)", "ARIMAX(3,0,2)"),
  AIC    = round(c(AIC(modelo_arima),  AIC(modelo_arimax)),  2),
  BIC    = round(c(BIC(modelo_arima),  BIC(modelo_arimax)),  2),
  RMSE   = round(c(sqrt(mean(residuals(modelo_arima)^2)),
                   sqrt(mean(residuals(modelo_arimax)^2))), 4),
  LjungBox_p = round(c(
    Box.test(residuals(modelo_arima),  lag = 12, type = "Ljung-Box")$p.value,
    Box.test(residuals(modelo_arimax), lag = 12, type = "Ljung-Box")$p.value
  ), 6),
  JarqueBera_p = round(c(
    jarque.bera.test(residuals(modelo_arima))$p.value,
    jarque.bera.test(residuals(modelo_arimax))$p.value
  ), 6)
))


# =============================================================================
# SECTION 5 — Raymundo: DL / ADL / ARDL + Rolling Windows
# =============================================================================
# Uses ts_Ray (cols: exp, inf, tasa); ventana=200, h=1 for global comparison;
# K=12 for section-level diagnostics.

cat("\n=== SECTION 5: Raymundo — DL / ADL / ARDL ===\n")

# ── 5a. DL(6): exp ~ L(inf, 1..6) ────────────────────────────────────────
cat("\n--- 5a. DL(6) ---\n")
dl6 <- dynlm(exp ~ L(inf, 1) + L(inf, 2) + L(inf, 3) +
               L(inf, 4) + L(inf, 5) + L(inf, 6),
             data = ts_Ray)
summary(dl6)

cat("\nBreusch-Godfrey (autocorrelacion, lag 12):\n")
print(bgtest(dl6, order = 12))

cat("\nBreusch-Pagan (heterocedasticidad):\n")
print(bptest(dl6))

cat("\nCoeficientes HAC (Newey-West):\n")
print(coeftest(dl6, vcov = NeweyWest(dl6)))

# ── 5b. ADL(1,6): exp ~ L(exp,1) + L(inf,1..6) ───────────────────────────
cat("\n--- 5b. ADL(1,6) ---\n")
adl16 <- dynlm(exp ~ L(exp, 1) + L(inf, 1) + L(inf, 2) + L(inf, 3) +
                 L(inf, 4) + L(inf, 5) + L(inf, 6),
               data = ts_Ray)
summary(adl16)

cat("\nCoeficientes HAC (Newey-West):\n")
print(coeftest(adl16, vcov = NeweyWest(adl16)))

cat("\nTest F conjunto (HAC):\n")
print(linearHypothesis(
  adl16,
  c("L(exp, 1)=0", "L(inf, 1)=0", "L(inf, 2)=0",
    "L(inf, 3)=0", "L(inf, 4)=0", "L(inf, 5)=0", "L(inf, 6)=0"),
  vcov = NeweyWest(adl16)
))

cat("\nBreusch-Godfrey:\n"); print(bgtest(adl16, order = 12))
cat("\nBreusch-Pagan:\n");   print(bptest(adl16))

# ── 5c. ARDL(5,1) via auto_ardl + dynlm ───────────────────────────────────
cat("\n--- 5c. ARDL(5,1) ---\n")
ardl_sel <- auto_ardl(exp ~ inf,
                      data      = ts_Ray,
                      max_order = c(6, 6),
                      selection = "AIC")

cat("Optimal order (AIC):\n")
print(ardl_sel$top_orders)
cat("\nSelected model: ARDL(",
    ardl_sel$best_order[1], ",", ardl_sel$best_order[2], ")\n")

# Re-estimate via dynlm for consistency (plan says ARDL(5,1))
ardl51 <- dynlm(exp ~ L(exp, 1) + L(exp, 2) + L(exp, 3) +
                  L(exp, 4) + L(exp, 5) + L(inf, 1),
                data = ts_Ray)
summary(ardl51)

cat("\nCoeficientes HAC (Newey-West):\n")
print(coeftest(ardl51, vcov = NeweyWest(ardl51)))

cat("\nBreusch-Godfrey:\n"); print(bgtest(ardl51, order = 12))
cat("\nBreusch-Pagan:\n");   print(bptest(ardl51))

# ── 5d. ARDL(1,1,0) with tasa ─────────────────────────────────────────────
cat("\n--- 5d. ARDL(1,1,0) con tasa ---\n")

ardl_sel2 <- auto_ardl(exp ~ inf + tasa,
                        data      = ts_Ray,
                        max_order = c(5, 1, 2),
                        selection = "AIC")

cat("Orden optimo con tasa (AIC):\n")
print(ardl_sel2$top_orders)
cat("\nModelo seleccionado: ARDL(", ardl_sel2$best_order, ")\n")

ardl_tasa <- dynlm(exp ~ L(exp, 1) + L(inf, 1) + tasa, data = ts_Ray)
summary(ardl_tasa)

cat("\nBreusch-Godfrey:\n"); print(bgtest(ardl_tasa, order = 12))
cat("\nBreusch-Pagan:\n");   print(bptest(ardl_tasa))
cat("\nCoeficientes HAC (Newey-West):\n")
print(coeftest(ardl_tasa, vcov = NeweyWest(ardl_tasa)))

# Bounds test (cointegration, H0: no long-run relationship)
ardl_tasa_F <- ardl(exp ~ inf + tasa, data = ts_Ray, order = c(1, 1, 0))
bounds <- bounds_f_test(ardl_tasa_F, case = 3)
cat("\nBounds F-test (cointegration):\n"); print(bounds)

# AIC/BIC comparison: ARDL(5,1) vs ARDL(1,1) vs ARDL(1,1,0)
ardl11 <- dynlm(exp ~ L(exp, 1) + L(inf, 1), data = ts_Ray)
cat("\nAIC ARDL(5,1):", round(AIC(ardl51), 2),
    "| ARDL(1,1):", round(AIC(ardl11), 2),
    "| ARDL(1,1,0):", round(AIC(ardl_tasa), 2), "\n")
cat("BIC ARDL(5,1):", round(BIC(ardl51), 2),
    "| ARDL(1,1):", round(BIC(ardl11), 2),
    "| ARDL(1,1,0):", round(BIC(ardl_tasa), 2), "\n")

# Joint F-test: are extra lags in ARDL(5,1) justified?
cat("\nTest F conjunto — rezagos adicionales ARDL(5,1):\n")
print(linearHypothesis(ardl51,
  c("L(exp, 2)=0", "L(exp, 3)=0", "L(exp, 4)=0", "L(exp, 5)=0"),
  vcov = NeweyWest(ardl51)))

# ── 5e-a. Rolling Window K=12 (section-level diagnostics) ─────────────────
cat("\n--- 5e. Rolling Window K=12 (section diagnostics) ---\n")
n_ray <- nrow(ts_Ray)
K     <- 12
fechas_pred_ray <- date_decimal(as.numeric(time(ts_Ray))[(n_ray - K + 1):n_ray])

errores_dl6        <- numeric(K)
errores_adl16      <- numeric(K)
errores_ardl51     <- numeric(K)
errores_ardl_tasa  <- numeric(K)

for (i in seq_len(K)) {
  t_pred  <- n_ray - K + i
  ts_win  <- window(ts_Ray, end = time(ts_Ray)[t_pred - 1])

  # DL(6)
  mod_dl6 <- dynlm(exp ~ L(inf,1)+L(inf,2)+L(inf,3)+L(inf,4)+L(inf,5)+L(inf,6),
                   data = ts_win)
  b <- coef(mod_dl6)
  errores_dl6[i] <- ts_Ray[t_pred, "exp"] - (
    b["(Intercept)"] +
      b["L(inf, 1)"] * ts_Ray[t_pred - 1, "inf"] +
      b["L(inf, 2)"] * ts_Ray[t_pred - 2, "inf"] +
      b["L(inf, 3)"] * ts_Ray[t_pred - 3, "inf"] +
      b["L(inf, 4)"] * ts_Ray[t_pred - 4, "inf"] +
      b["L(inf, 5)"] * ts_Ray[t_pred - 5, "inf"] +
      b["L(inf, 6)"] * ts_Ray[t_pred - 6, "inf"]
  )

  # ADL(1,6)
  mod_adl16 <- dynlm(exp ~ L(exp,1)+L(inf,1)+L(inf,2)+L(inf,3)+L(inf,4)+L(inf,5)+L(inf,6),
                     data = ts_win)
  b <- coef(mod_adl16)
  errores_adl16[i] <- ts_Ray[t_pred, "exp"] - (
    b["(Intercept)"] +
      b["L(exp, 1)"] * ts_Ray[t_pred - 1, "exp"] +
      b["L(inf, 1)"] * ts_Ray[t_pred - 1, "inf"] +
      b["L(inf, 2)"] * ts_Ray[t_pred - 2, "inf"] +
      b["L(inf, 3)"] * ts_Ray[t_pred - 3, "inf"] +
      b["L(inf, 4)"] * ts_Ray[t_pred - 4, "inf"] +
      b["L(inf, 5)"] * ts_Ray[t_pred - 5, "inf"] +
      b["L(inf, 6)"] * ts_Ray[t_pred - 6, "inf"]
  )

  # ARDL(5,1)
  mod_ardl51 <- dynlm(exp ~ L(exp,1)+L(exp,2)+L(exp,3)+L(exp,4)+L(exp,5)+L(inf,1),
                      data = ts_win)
  b <- coef(mod_ardl51)
  errores_ardl51[i] <- ts_Ray[t_pred, "exp"] - (
    b["(Intercept)"] +
      b["L(exp, 1)"] * ts_Ray[t_pred - 1, "exp"] +
      b["L(exp, 2)"] * ts_Ray[t_pred - 2, "exp"] +
      b["L(exp, 3)"] * ts_Ray[t_pred - 3, "exp"] +
      b["L(exp, 4)"] * ts_Ray[t_pred - 4, "exp"] +
      b["L(exp, 5)"] * ts_Ray[t_pred - 5, "exp"] +
      b["L(inf, 1)"] * ts_Ray[t_pred - 1, "inf"]
  )

  # ARDL(1,1,0) — contemporaneous tasa
  mod_ardl_tasa <- dynlm(exp ~ L(exp, 1) + L(inf, 1) + tasa, data = ts_win)
  b <- coef(mod_ardl_tasa)
  errores_ardl_tasa[i] <- ts_Ray[t_pred, "exp"] - (
    b["(Intercept)"] +
    b["L(exp, 1)"] * ts_Ray[t_pred - 1, "exp"] +
    b["L(inf, 1)"] * ts_Ray[t_pred - 1, "inf"] +
    b["tasa"]       * ts_Ray[t_pred,     "tasa"]
  )
}

cat("\nDL(6) rolling K=12:    RMSE=", round(sqrt(mean(errores_dl6^2)),    4),
    "MAE=", round(mean(abs(errores_dl6)),    4), "\n")
cat("ADL(1,6) rolling K=12: RMSE=", round(sqrt(mean(errores_adl16^2)),   4),
    "MAE=", round(mean(abs(errores_adl16)),  4), "\n")
cat("ARDL(5,1) rolling K=12:RMSE=", round(sqrt(mean(errores_ardl51^2)),  4),
    "MAE=", round(mean(abs(errores_ardl51)), 4), "\n")
cat("ARDL(1,1,0) rolling K=12: RMSE=", round(sqrt(mean(errores_ardl_tasa^2)), 4),
    "MAE=", round(mean(abs(errores_ardl_tasa)), 4), "\n")

cat("\nBias test DL(6):\n");    print(t.test(errores_dl6,       mu = 0))
cat("\nBias test ADL(1,6):\n"); print(t.test(errores_adl16,     mu = 0))
cat("\nBias test ARDL(5,1):\n");print(t.test(errores_ardl51,    mu = 0))
cat("\nBias test ARDL(1,1,0):\n"); print(t.test(errores_ardl_tasa, mu = 0))

# Comparative plot K=12
reales_k12          <- as.numeric(ts_Ray[(n_ray - K + 1):n_ray, "exp"])
pred_dl6_k12        <- reales_k12 - errores_dl6
pred_adl16_k12      <- reales_k12 - errores_adl16
pred_ardl51_k12     <- reales_k12 - errores_ardl51
pred_ardl_tasa_k12  <- reales_k12 - errores_ardl_tasa

df_comp_ray <- data.frame(
  fecha      = fechas_pred_ray,
  Real       = reales_k12,
  DL6        = pred_dl6_k12,
  ADL16      = pred_adl16_k12,
  ARDL51     = pred_ardl51_k12,
  ARDLtasa   = pred_ardl_tasa_k12
) %>%
  tidyr::pivot_longer(cols = c(Real, DL6, ADL16, ARDL51, ARDLtasa),
                      names_to  = "modelo",
                      values_to = "valor")

print(
  ggplot(df_comp_ray, aes(x = fecha, y = valor, color = modelo, linetype = modelo)) +
    geom_line(linewidth = 0.9) + geom_point(size = 2) +
    scale_color_manual(values = c("Real"     = "darkblue",  "DL6"      = "darkred",
                                  "ADL16"    = "darkgreen", "ARDL51"   = "darkorange",
                                  "ARDLtasa" = "purple")) +
    scale_linetype_manual(values = c("Real" = "solid", "DL6"    = "dashed",
                                     "ADL16"= "dashed","ARDL51" = "dashed",
                                     "ARDLtasa" = "dashed")) +
    labs(title    = "Comparativa DL(6) vs ADL(1,6) vs ARDL(5,1) vs ARDL(1,1,0)",
         subtitle = "Expectativas de inflacion — ultimos 12 meses",
         x = "Fecha", y = "Expectativas (%)", color = NULL, linetype = NULL) +
    theme_minimal() + theme(legend.position = "bottom")
)

# ── 5e-b. Summary table — Raymundo K=12 metrics ───────────────────────────
calcular_metricas_ray <- function(errores, nombre) {
  data.frame(
    Modelo     = nombre,
    RMSE       = round(sqrt(mean(errores^2)), 4),
    MAE        = round(mean(abs(errores)), 4),
    MAPE       = round(mean(abs(errores) / abs(tail(ts_Ray[, "exp"], K))) * 100, 2),
    Sesgo      = round(mean(errores), 4),
    Sesgo_pval = round(t.test(errores, mu = 0)$p.value, 4)
  )
}

tabla_ray <- rbind(
  calcular_metricas_ray(errores_dl6,       "DL(6)"),
  calcular_metricas_ray(errores_adl16,     "ADL(1,6)"),
  calcular_metricas_ray(errores_ardl51,    "ARDL(5,1)"),
  calcular_metricas_ray(errores_ardl_tasa, "ARDL(1,1,0)")
)
cat("\nTabla comparativa Raymundo (K=12):\n")
print(tabla_ray, row.names = FALSE)

mejor_rmse_ray <- tabla_ray$Modelo[which.min(tabla_ray$RMSE)]
sin_sesgo_ray  <- tabla_ray$Modelo[tabla_ray$Sesgo_pval > 0.05]
cat("Mejor RMSE:", mejor_rmse_ray, "\n")
cat("Sin sesgo significativo:",
    ifelse(length(sin_sesgo_ray) > 0, paste(sin_sesgo_ray, collapse = ", "), "Ninguno"), "\n")

# ── 5f-a. Rolling Window ventana=200, h=1 (for global Section 7 comparison) ──
cat("\n--- 5f. Rolling Window ventana=200, h=1 (global comparison) ---\n")

n_pasos_ray      <- n - ventana   # 100 steps
real_ray         <- numeric(n_pasos_ray)
pred_dl6_g       <- numeric(n_pasos_ray)
pred_adl16_g     <- numeric(n_pasos_ray)
pred_ardl_g      <- numeric(n_pasos_ray)
pred_ardl_tasa_g <- numeric(n_pasos_ray)

for (i in seq_len(n_pasos_ray)) {
  t_pred_g <- ventana + i          # index in ts_Ray of the obs to predict
  ts_win_g <- window(ts_Ray, end = time(ts_Ray)[t_pred_g - 1])

  real_ray[i] <- ts_Ray[t_pred_g, "exp"]

  # DL(6)
  tryCatch({
    mod <- dynlm(exp ~ L(inf,1)+L(inf,2)+L(inf,3)+L(inf,4)+L(inf,5)+L(inf,6),
                 data = ts_win_g)
    b <- coef(mod)
    pred_dl6_g[i] <- b["(Intercept)"] +
      b["L(inf, 1)"] * ts_Ray[t_pred_g - 1, "inf"] +
      b["L(inf, 2)"] * ts_Ray[t_pred_g - 2, "inf"] +
      b["L(inf, 3)"] * ts_Ray[t_pred_g - 3, "inf"] +
      b["L(inf, 4)"] * ts_Ray[t_pred_g - 4, "inf"] +
      b["L(inf, 5)"] * ts_Ray[t_pred_g - 5, "inf"] +
      b["L(inf, 6)"] * ts_Ray[t_pred_g - 6, "inf"]
  }, error = function(e) { pred_dl6_g[i] <<- NA })

  # ADL(1,6)
  tryCatch({
    mod <- dynlm(exp ~ L(exp,1)+L(inf,1)+L(inf,2)+L(inf,3)+L(inf,4)+L(inf,5)+L(inf,6),
                 data = ts_win_g)
    b <- coef(mod)
    pred_adl16_g[i] <- b["(Intercept)"] +
      b["L(exp, 1)"] * ts_Ray[t_pred_g - 1, "exp"] +
      b["L(inf, 1)"] * ts_Ray[t_pred_g - 1, "inf"] +
      b["L(inf, 2)"] * ts_Ray[t_pred_g - 2, "inf"] +
      b["L(inf, 3)"] * ts_Ray[t_pred_g - 3, "inf"] +
      b["L(inf, 4)"] * ts_Ray[t_pred_g - 4, "inf"] +
      b["L(inf, 5)"] * ts_Ray[t_pred_g - 5, "inf"] +
      b["L(inf, 6)"] * ts_Ray[t_pred_g - 6, "inf"]
  }, error = function(e) { pred_adl16_g[i] <<- NA })

  # ARDL(5,1)
  tryCatch({
    mod <- dynlm(exp ~ L(exp,1)+L(exp,2)+L(exp,3)+L(exp,4)+L(exp,5)+L(inf,1),
                 data = ts_win_g)
    b <- coef(mod)
    pred_ardl_g[i] <- b["(Intercept)"] +
      b["L(exp, 1)"] * ts_Ray[t_pred_g - 1, "exp"] +
      b["L(exp, 2)"] * ts_Ray[t_pred_g - 2, "exp"] +
      b["L(exp, 3)"] * ts_Ray[t_pred_g - 3, "exp"] +
      b["L(exp, 4)"] * ts_Ray[t_pred_g - 4, "exp"] +
      b["L(exp, 5)"] * ts_Ray[t_pred_g - 5, "exp"] +
      b["L(inf, 1)"] * ts_Ray[t_pred_g - 1, "inf"]
  }, error = function(e) { pred_ardl_g[i] <<- NA })

  # ARDL(1,1,0) — contemporaneous tasa
  tryCatch({
    mod <- dynlm(exp ~ L(exp, 1) + L(inf, 1) + tasa, data = ts_win_g)
    b <- coef(mod)
    pred_ardl_tasa_g[i] <- b["(Intercept)"] +
      b["L(exp, 1)"] * ts_Ray[t_pred_g - 1, "exp"] +
      b["L(inf, 1)"] * ts_Ray[t_pred_g - 1, "inf"] +
      b["tasa"]       * ts_Ray[t_pred_g,     "tasa"]
  }, error = function(e) { pred_ardl_tasa_g[i] <<- NA })
}

cat("DL(6)    ventana=200 RMSE:", round(rmse_fn(real_ray, pred_dl6_g),        4), "\n")
cat("ADL(1,6) ventana=200 RMSE:", round(rmse_fn(real_ray, pred_adl16_g),      4), "\n")
cat("ARDL(5,1) ventana=200 RMSE:", round(rmse_fn(real_ray, pred_ardl_g),      4), "\n")
cat("ARDL(1,1,0) ventana=200 RMSE:", round(rmse_fn(real_ray, pred_ardl_tasa_g), 4), "\n")


# =============================================================================
# SECTION 6 — José Luis Fernández: SARIMA & Structural Break
# =============================================================================
cat("\n=== SECTION 6: Pepe — SARIMA & Structural Break ===\n")

# ── 6a. Differencing analysis ─────────────────────────────────────────────
cat("\n--- 6a. Differencing analysis ---\n")
dif_expectativas_normal <- diff(ts_expected)
dif_expectativas        <- diff(ts_expected, lag = 12)

cat("KPSS on diff(ts_expected):\n");     print(kpss.test(dif_expectativas_normal))
cat("PP on diff(ts_expected):\n");       print(pp.test(dif_expectativas_normal))
cat("KPSS on diff(ts_expected, 12):\n"); print(kpss.test(dif_expectativas))
cat("PP on diff(ts_expected, 12):\n");   print(pp.test(dif_expectativas))

par(mfrow = c(1, 2))
acf(dif_expectativas_normal,  main = "ACF diff(Expected)")
pacf(dif_expectativas_normal, main = "PACF diff(Expected)")
par(mfrow = c(1, 2))
acf(dif_expectativas,  main = "ACF diff(Expected, lag=12)")
pacf(dif_expectativas, main = "PACF diff(Expected, lag=12)")
par(mfrow = c(1, 1))

# ── 6b. SARIMA model search (7 candidates) ────────────────────────────────
cat("\n--- 6b. SARIMA candidate models (AIC comparison) ---\n")

sarima_candidates <- list(
  list(order = c(1,1,2), seasonal = list(order = c(1,1,1), period = 12)),
  list(order = c(1,1,3), seasonal = list(order = c(1,1,1), period = 12)),
  list(order = c(1,1,1), seasonal = list(order = c(1,1,1), period = 12)),
  list(order = c(2,1,1), seasonal = list(order = c(1,1,1), period = 12)),
  list(order = c(1,1,1), seasonal = list(order = c(2,1,1), period = 12)),
  list(order = c(1,1,1), seasonal = list(order = c(2,1,2), period = 12)),
  list(order = c(2,1,2), seasonal = list(order = c(2,1,2), period = 12))
)

sarima_labels <- c(
  "SARIMA(1,1,2)(1,1,1)[12]",
  "SARIMA(1,1,3)(1,1,1)[12]",
  "SARIMA(1,1,1)(1,1,1)[12]",
  "SARIMA(2,1,1)(1,1,1)[12]",
  "SARIMA(1,1,1)(2,1,1)[12]",
  "SARIMA(1,1,1)(2,1,2)[12]",
  "SARIMA(2,1,2)(2,1,2)[12]"
)

sarima_aic <- sapply(sarima_candidates, function(cfg) {
  m <- tryCatch(
    arima(ts_expected, cfg$order, seasonal = cfg$seasonal),
    error = function(e) NULL
  )
  if (is.null(m)) NA else AIC(m)
})

df_sarima_aic <- data.frame(Modelo = sarima_labels, AIC = round(sarima_aic, 2))
cat("SARIMA candidates:\n")
print(df_sarima_aic[order(df_sarima_aic$AIC), ])

# Winner: SARIMA(2,1,2)(2,1,2)[12], AIC ≈ -327.2
modelo7 <- arima(ts_expected, c(2, 1, 2),
                 seasonal = list(order = c(2, 1, 2), period = 12))
cat("\nWinner SARIMA(2,1,2)(2,1,2)[12] AIC =", round(AIC(modelo7), 2), "\n")

# ── 6c. SARIMA rolling window (ventana=200, h=1) ──────────────────────────
cat("\n--- 6c. SARIMA rolling window (ventana=200, h=1) ---\n")
real_sarima  <- numeric(n_pasos)
pred_sarima  <- numeric(n_pasos)

for (i in seq_len(n_pasos)) {
  ts_train_s <- ts_expected[i:(ventana + i - 1)]
  real_sarima[i] <- ts_expected[ventana + i]

  tryCatch({
    m_sarima      <- arima(ts_train_s, c(2, 1, 2),
                           seasonal = list(order = c(2, 1, 2), period = 12))
    pred_sarima[i] <- forecast(m_sarima, h = h)$mean[1]
  }, error = function(e) { pred_sarima[i] <<- NA })
}

cat("SARIMA(2,1,2)(2,1,2)[12] rolling metrics:\n")
cat("RMSE:", round(rmse_fn(real_sarima, pred_sarima), 4),
    "MAE:", round(mae_fn(real_sarima, pred_sarima), 4),
    "MAPE:", round(mape_fn(real_sarima, pred_sarima), 4), "%\n")

# ── 6d. Structural break model (Bai-Perron) ───────────────────────────────
cat("\n--- 6d. Structural Break Model ---\n")

# Build ts versions of dummies for tslm (need ts objects)
quiebre1_ts <- ts(prim_quiebre, start = c(2001, 5), frequency = 12)
quiebre2_ts <- ts(segu_quiebre, start = c(2001, 5), frequency = 12)

# datos_estructural: ts.intersect aligns all series (drops first obs of diffs)
datos_estructural <- ts.intersect(ts_expected, dif_expectativas_normal,
                                  quiebre1_ts, quiebre2_ts)

# Confirm breakpoints match expected obs 48/243 in intersected series
bp_modelo <- breakpoints(ts_expected ~ dif_expectativas_normal,
                         data = datos_estructural)
cat("Bai-Perron breakpoints (intersected series indices):\n")
print(summary(bp_modelo))

# Estimate structural break model
modelobp <- tslm(ts_expected ~ dif_expectativas_normal + quiebre1_ts + quiebre2_ts,
                 data = datos_estructural)
summary(modelobp)

# Manual forecast: E(y_{t+1}|I_t) = (β0 - β1*y_t + βq1 + βq2) / (1 - β1)
coef_bp <- coef(modelobp)
beta_0  <- coef_bp["(Intercept)"]
beta_1  <- coef_bp["dif_expectativas_normal"]
beta_q1 <- coef_bp["quiebre1_ts"]
beta_q2 <- coef_bp["quiebre2_ts"]

# Last observed value of ts_expected (dynamic — not hardcoded)
y_t <- tail(ts_expected, 1)
cat("Last observed Expected:", round(y_t, 6), "\n")

pronostico_bp <- (beta_0 - beta_1 * y_t + beta_q1 + beta_q2) / (1 - beta_1)

# 95% confidence interval: forecast ± t_{0.975, df} * sigma
df_bp       <- df.residual(modelobp)
t_alpha_2   <- qt(0.975, df = df_bp)
sigma_bp    <- sigma(modelobp)
lim_sup_bp  <- pronostico_bp + t_alpha_2 * sigma_bp
lim_inf_bp  <- pronostico_bp - t_alpha_2 * sigma_bp

cat("Structural break forecast (Mayo 2026):\n")
cat("  Punto:", round(pronostico_bp, 6), "\n")
cat("  IC 95%: [", round(lim_inf_bp, 6), ",", round(lim_sup_bp, 6), "]\n")


# =============================================================================
# SECTION 7 — Model Comparison (Rolling Window Summary)
# =============================================================================
# All models evaluated on the same 100-step window (obs 201–300, ventana=200).

cat("\n=== SECTION 7: Model Comparison — Rolling Window Summary ===\n")

# Align real vectors (all rolling windows share the same real values)
# real        = ARIMA/ARIMAX real values (from Section 4)
# real_sarima = SARIMA real values (same window, should be identical)
# real_ray    = Raymundo real values (same window)
# real_var    = VAR real values (same window)

metricas_globales <- data.frame(
  Modelo = c(
    "ARIMA(2,1,2)",
    "ARIMAX(3,0,2)",
    "VAR+dummies(p=8)",
    "DL(6)",
    "ADL(1,6)",
    "ARDL(5,1)",
    "SARIMA(2,1,2)(2,1,2)[12]",
    "ARDL(1,1,0)"
  ),
  RMSE = c(
    rmse_fn(real,        pred_arima),
    rmse_fn(real,        pred_arimax),
    rmse_fn(real_var,    pred_var_dum),
    rmse_fn(real_ray,    pred_dl6_g),
    rmse_fn(real_ray,    pred_adl16_g),
    rmse_fn(real_ray,    pred_ardl_g),
    rmse_fn(real_sarima, pred_sarima),
    rmse_fn(real_ray,    pred_ardl_tasa_g)
  ),
  MAE = c(
    mae_fn(real,        pred_arima),
    mae_fn(real,        pred_arimax),
    mae_fn(real_var,    pred_var_dum),
    mae_fn(real_ray,    pred_dl6_g),
    mae_fn(real_ray,    pred_adl16_g),
    mae_fn(real_ray,    pred_ardl_g),
    mae_fn(real_sarima, pred_sarima),
    mae_fn(real_ray,    pred_ardl_tasa_g)
  ),
  MAPE = c(
    mape_fn(real,        pred_arima),
    mape_fn(real,        pred_arimax),
    mape_fn(real_var,    pred_var_dum),
    mape_fn(real_ray,    pred_dl6_g),
    mape_fn(real_ray,    pred_adl16_g),
    mape_fn(real_ray,    pred_ardl_g),
    mape_fn(real_sarima, pred_sarima),
    mape_fn(real_ray,    pred_ardl_tasa_g)
  )
)

metricas_globales <- metricas_globales[order(metricas_globales$RMSE), ]
metricas_globales[, c("RMSE", "MAE", "MAPE")] <-
  round(metricas_globales[, c("RMSE", "MAE", "MAPE")], 4)

cat("\nComparative table (sorted by RMSE):\n")
print(metricas_globales, row.names = FALSE)

# Top 5 models for Section 8
top5_modelos <- metricas_globales$Modelo[1:5]
cat("\nTop 5 models proceeding to Section 8:\n")
print(top5_modelos)


# =============================================================================
# SECTION 8 — Forecasts (Top 5 Models)
# =============================================================================
# 12-month ahead forecast for univariate models; 3-month for VAR.

cat("\n=== SECTION 8: Forecasts — Top 5 Models ===\n")

# Helper: print and plot a forecast from the forecast package
plot_forecast <- function(fcast_obj, titulo) {
  print(fcast_obj)
  print(
    autoplot(fcast_obj) +
      labs(title    = titulo,
           subtitle = "Horizonte: 12 meses | Bandas 80% y 95%",
           x = "Anio", y = "Expectativa de Inflacion (%)") +
      theme_minimal(base_size = 13)
  )
}

# ── ARIMA(2,1,2) ─────────────────────────────────────────────────────────
if ("ARIMA(2,1,2)" %in% top5_modelos) {
  cat("\n--- ARIMA(2,1,2) 12-month forecast ---\n")
  fcast_arima <- forecast(modelo_arima, h = 12)
  plot_forecast(fcast_arima, "ARIMA(2,1,2) — Expectativas de Inflacion")
}

# ── ARIMAX(3,0,2) ────────────────────────────────────────────────────────
if ("ARIMAX(3,0,2)" %in% top5_modelos) {
  cat("\n--- ARIMAX(3,0,2) 12-month forecast ---\n")
  xreg_futuro <- matrix(
    c(rep(tail(datos$TIIE,     1), 12),
      rep(tail(datos$Inflacion, 1), 12)),
    nrow = 12, ncol = 2,
    dimnames = list(NULL, c("TIIE", "Inflacion"))
  )
  fcast_arimax <- forecast(modelo_arimax, xreg = xreg_futuro, h = 12)
  plot_forecast(fcast_arimax, "ARIMAX(3,0,2) — Expectativas de Inflacion")
}

# ── SARIMA(2,1,2)(2,1,2)[12] ─────────────────────────────────────────────
if ("SARIMA(2,1,2)(2,1,2)[12]" %in% top5_modelos) {
  cat("\n--- SARIMA(2,1,2)(2,1,2)[12] 12-month forecast ---\n")
  fcast_sarima <- forecast(modelo7, h = 12)
  plot_forecast(fcast_sarima, "SARIMA(2,1,2)(2,1,2)[12] — Expectativas de Inflacion")
}

# ── VAR+dummies (3-month ahead) ───────────────────────────────────────────
if ("VAR+dummies(p=8)" %in% top5_modelos) {
  cat("\n--- VAR+dummies(p=8) 3-month forecast ---\n")
  # Future exogenous: next 3 months — structural dummies remain at their
  # end-of-sample values (both breaks already active: 1, 1)
  exo_var_fut <- matrix(
    c(rep(tail(d_2003,  1), 3),
      rep(tail(d_2008,  1), 3),
      rep(tail(d_covid, 1), 3)),
    nrow = 3, ncol = 3,
    dimnames = list(NULL, c("d_2003", "d_2008", "d_covid"))
  )
  fcast_var <- predict(var_dum, n.ahead = 3, dumvar = exo_var_fut)
  cat("VAR+dummies Expected forecasts (h=1,2,3):\n")
  print(fcast_var$fcst$Expected)

  # Simple autoplot via vars::fanchart
  fanchart(fcast_var, variables = "Expected",
           main = "VAR+dummies(p=8) — Expected, 3-month horizon")
}

# ── DL(6) ────────────────────────────────────────────────────────────────
if ("DL(6)" %in% top5_modelos) {
  cat("\n--- DL(6) 1-step-ahead point forecast ---\n")
  b_dl6 <- coef(dl6)
  pred_dl6_1step <- b_dl6["(Intercept)"] +
    b_dl6["L(inf, 1)"] * tail(datos$Inflacion, 1) +
    b_dl6["L(inf, 2)"] * datos$Inflacion[n - 1] +
    b_dl6["L(inf, 3)"] * datos$Inflacion[n - 2] +
    b_dl6["L(inf, 4)"] * datos$Inflacion[n - 3] +
    b_dl6["L(inf, 5)"] * datos$Inflacion[n - 4] +
    b_dl6["L(inf, 6)"] * datos$Inflacion[n - 5]
  cat("DL(6) 1-step forecast:", round(pred_dl6_1step, 4), "\n")
}

# ── ADL(1,6) ─────────────────────────────────────────────────────────────
if ("ADL(1,6)" %in% top5_modelos) {
  cat("\n--- ADL(1,6) 1-step-ahead point forecast ---\n")
  b_adl <- coef(adl16)
  pred_adl16_1step <- b_adl["(Intercept)"] +
    b_adl["L(exp, 1)"] * tail(datos$media, 1) +
    b_adl["L(inf, 1)"] * tail(datos$Inflacion, 1) +
    b_adl["L(inf, 2)"] * datos$Inflacion[n - 1] +
    b_adl["L(inf, 3)"] * datos$Inflacion[n - 2] +
    b_adl["L(inf, 4)"] * datos$Inflacion[n - 3] +
    b_adl["L(inf, 5)"] * datos$Inflacion[n - 4] +
    b_adl["L(inf, 6)"] * datos$Inflacion[n - 5]
  cat("ADL(1,6) 1-step forecast:", round(pred_adl16_1step, 4), "\n")
}

# ── ARDL(5,1) ────────────────────────────────────────────────────────────
if ("ARDL(5,1)" %in% top5_modelos) {
  cat("\n--- ARDL(5,1) 1-step-ahead point forecast ---\n")
  b_ardl <- coef(ardl51)
  pred_ardl51_1step <- b_ardl["(Intercept)"] +
    b_ardl["L(exp, 1)"] * datos$media[n]     +
    b_ardl["L(exp, 2)"] * datos$media[n - 1] +
    b_ardl["L(exp, 3)"] * datos$media[n - 2] +
    b_ardl["L(exp, 4)"] * datos$media[n - 3] +
    b_ardl["L(exp, 5)"] * datos$media[n - 4] +
    b_ardl["L(inf, 1)"] * tail(datos$Inflacion, 1)
  cat("ARDL(5,1) 1-step forecast:", round(pred_ardl51_1step, 4), "\n")
}

# ── ARDL(1,1,0) ──────────────────────────────────────────────────────────
if ("ARDL(1,1,0)" %in% top5_modelos) {
  cat("\n--- ARDL(1,1,0) 1-step-ahead point forecast ---\n")
  b_ardl_tasa <- coef(ardl_tasa)
  pred_ardl_tasa_1step <- b_ardl_tasa["(Intercept)"] +
    b_ardl_tasa["L(exp, 1)"] * tail(datos$media,     1) +
    b_ardl_tasa["L(inf, 1)"] * tail(datos$Inflacion, 1) +
    b_ardl_tasa["tasa"]       * tail(datos$TIIE,      1)
  cat("ARDL(1,1,0) 1-step forecast:", round(pred_ardl_tasa_1step, 4), "\n")
}

cat("\n=== Pipeline complete ===\n")

