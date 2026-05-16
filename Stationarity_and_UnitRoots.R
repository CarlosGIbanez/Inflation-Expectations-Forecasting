library(urca)
library(tseries)

# Cargamos los datos
df = read.csv("Data/DATOS.csv")
df = df[-301,] # Ultima observacion solo tiene inflación

# Función con los tests
tests <- function(variable){
  print(summary(ur.df(variable, type='drift', selectlags='AIC')))
  print(summary(ur.kpss(variable, type = "mu", lags = "short")))
}

# TIIE
tests((df$TIIE))

df$dTIIE <- c(0,diff(df$TIIE)) # Primera diferencia de la TIIE

# Verificar que sea I(0)
tests(df$dTIIE)


# Inflación
tests(df$Inflacion)

# Expectativas de Inflación
tests(df$Inflacion)


# Construimos una matrix con todas las variables
expected <- ts(df$media, start=c(2001,5), frequency=12)
inflation <- ts(df$Inflacion, start=c(2001,5), frequency=12)
d_TIIE <- ts(df$dTIIE, start=c(2001,5), frequency=12)
TIIE <- ts(df$TIIE, start=c(2001,5), frequency=12)

var_data <- cbind(expected,inflation,TIIE,d_TIIE)
colnames(var_data) <- c("Expected", "Inflation", "TIIE", "dTIIE")
