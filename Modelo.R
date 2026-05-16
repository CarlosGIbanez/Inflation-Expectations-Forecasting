library(vars)
library(rmgarch)
library(FinTS)

# Graficar correlograma
plot_acf <- function(data){
  for (i in 1:ncol(data)) {
    acf(data[, i],  main = colnames(data)[i], lag.max = 48)
    pacf(data[, i], main = "")
  }
}

model_tests <- function(model,data,lags,cause){
  
  print(summary(model))
  
  # Portmanteau test (H0: no residual autocorrelation up to lag h)
  print(serial.test(model, lags.pt = lags, type = "PT.asymptotic"))
  
  plot_acf(data)
  
  # CONDITIONAL HETEROCEDASTICITY (ARCH EFFECTS)
  
  # Multivariate ARCH-LM test (H0: no ARCH effects)
  print(arch.test(model, lags.multi = 5))
  
  for (i in 1:ncol(data)) {
    plot(residuals(model)[,i]^2,
         type = "l",
         main = colnames(data)[i],
         ylab = "Squared residuals")
  }
  
  # Granger causality
  print(causality(model, cause = cause))
  
}
# Selección de rezagos — criterios de información
lag_selection <- VARselect(var_data[,c("Expected", "Inflation", "dTIIE")], lag.max = 12, type = "const")
lag_selection$selection  # AIC, BIC, HQ, FPE

# Correlogram
plot_acf(var_data)

# -------------------------------------------------------------------------------------------------
# Primer modelo
var_fit <- VAR(var_data[,c("Expected", "Inflation", "dTIIE")], p=12, type='const')

model_tests(var_fit,var_data[,c("Expected", "Inflation", "dTIIE")], lags=20,cause="dTIIE")
# ----------------------------------------------------------------------------------------------------
# Intentamos con TIIE a niveles (aún y si es I(1))

# Selección de rezagos — criterios de información
lag_selection <- VARselect(var_data[,c("Expected", "Inflation", "TIIE")], lag.max = 12, type = "const")
lag_selection$selection  # AIC, BIC, HQ, FPE

# Estimación
var_fit <- VAR(var_data[,c("Expected", "Inflation", "TIIE")], p=4, type='const')

model_tests(var_fit,var_data[,c("Expected", "Inflation", "TIIE")],lags=20, cause="TIIE")
# -------------------------------------------------------------------------------------------------
# Now lets try with STRUCTURAL DUMMIES

n <- nrow(var_data[,c("Expected", "Inflation", "TIIE")])

d_2003 <- rep(0,n) # Consolidación del regimen de objetivos de inflación
d_2003[1:20] <- 1

d_2008 <- rep(0,n) # Crisis inmobiliaria
d_2008[75:104] <- 1

d_covid <- rep(0,n) # Covid
d_covid[225:260] <- 1

# Estimamos el modelo

# Combine dummies into one exogenous matrix
exo <- cbind(d_2003, d_2008, d_covid)

var_dum <- VAR(var_data[,c("Expected", "Inflation", "TIIE")], p = 8, type = "const", exogen = exo)

model_tests(var_dum,var_data[,c("Expected", "Inflation", "TIIE")], lags=20, cause="TIIE")

# -------------------------------------------------------------------------------------------------
# Modelo VAR-GARCH
garch_spec <- ugarchspec(
  variance.model  = list(model = "sGARCH",     # standard GARCH
                         garchOrder = c(1, 1)), # GARCH(1,1)
  mean.model      = list(armaOrder = c(0, 0),  # no ARMA — VAR handles the mean
                         include.mean = FALSE), # residuals already have zero mean
  distribution.model = "norm"
)

dcc_spec <- dccspec(
  uspec = multispec(replicate(3, garch_spec)), # apply to all 3 series
  dccOrder = c(1, 1),                          # DCC(1,1) — standard
  distribution = "mvnorm"                      # multivariate normal
)

# Extract residuals from your clean VAR
var_resid <- residuals(var_dum)

# Fit DCC-GARCH on the residuals
dcc_fit <- dccfit(dcc_spec, data = var_resid)

# Summary
show(dcc_fit)

# Plot conditional variances per series — should track volatile periods
par(mfrow = c(3,1))
plot(dcc_fit, which = 2)   # conditional variances

# Plot dynamic correlations between series
plot(dcc_fit, which = 4)   # time-varying correlations

# Check if ARCH is resolved on standardized residuals
std_resid <- residuals(dcc_fit)
for (i in 1:3) {
  test <- ArchTest(std_resid[, i], lags = 5)
  cat(colnames(var_data[,c("Expected", "Inflation", "TIIE")])[i], "— p-value:", round(test$p.value, 4), "\n")
}
