library(urca)
library(tseries)

df <- read.csv("Data/consensus_at1.csv", header = TRUE)

# ADF
# Selección automática de lags (criterio AIC)
adf_test <- ur.df(df$media, 
                  type = "drift",  # "none", "drift", o "trend"
                  selectlags = "AIC")
summary(adf_test)
# KPSS 
kpss_test <- ur.kpss(df$media, 
                     type = "mu",  # "mu" (solo constante) o "tau" (con tendencia)
                     lags = "short")
summary(kpss_test)

par(mfrow = c(1, 3))
plot(df$media, main = "Serie en niveles")
acf(df$media, lag.max = 24, main = "ACF")
pacf(df$media, lag.max = 24, main = "PACF")
