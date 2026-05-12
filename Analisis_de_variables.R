library(urca)
library(tseries)
# Análisis de las series

df = read.csv("Data/DATOS.csv")
df = df[-301,] # Ultima observacion solo tiene inflación

## TIIE
summary(ur.df(df$TIIE, type='drift', selectlags='AIC'))
summary(ur.kpss(df$TIIE, type = "mu", lags = "short"))
# Es I(1)

# Primera diferencia de la TIIE
df$dTIIE <- c(0,diff(df$TIIE))


# Verificar que sea I(0)
summary(ur.df(df$dTIIE, type = "drift", selectlags = "AIC"))
summary(ur.kpss(df$dTIIE, type = "mu", lags = "short"))
# Serie estacionaria

## Inflación
summary(ur.df(df$Inflacion, type='drift', selectlags='AIC'))
summary(ur.kpss(df$Inflacion, type = "mu", lags = "short"))
# Serie estacionaria

## Expectativas de Inflación
summary(ur.df(df$media, type='drift', selectlags='AIC'))
summary(ur.kpss(df$media, type = "mu", lags = "short"))
# Serie estacionaria