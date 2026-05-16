# Validación Rolling Window - ARIMA y ARIMAX
# Librerías
paquetes <- c("forecast", "tseries", "ggplot2", "lubridate")
for (pkg in paquetes) {
  if (!require(pkg, character.only = TRUE)) install.packages(pkg)
  library(pkg, character.only = TRUE)
}

# Carga de datos
setwd("C:/Users/Pc/Downloads")
datos <- read.csv("DATOS.csv", stringsAsFactors = FALSE)
datos$Fecha <- as.Date(datos$Fecha, format = "%d/%m/%Y")
datos <- datos[!is.na(datos$media), ]

# Serie de tiempo
inicio   <- c(year(min(datos$Fecha)), month(min(datos$Fecha)))
ts_media <- ts(datos$media, start = inicio, frequency = 12)

# Parámetros de la ventana
# ventana  = cuántas observaciones usa para entrenar cada vez
# h        = cuántos meses adelante pronostica
ventana <- 200
h       <- 1

n        <- length(ts_media)
n_pasos  <- n - ventana

# Vectores para guardar los pronósticos y valores reales
real          <- numeric(n_pasos)
pred_arima    <- numeric(n_pasos)
pred_arimax   <- numeric(n_pasos)

# Rolling Window
for (i in 1:n_pasos) {
  
  # Subconjunto de entrenamiento
  ts_train   <- ts_media[i:(ventana + i - 1)]
  datos_train <- datos[i:(ventana + i - 1), ]
  datos_test  <- datos[ventana + i, ]
  
  # Valor real del siguiente periodo
  real[i] <- ts_media[ventana + i]
  
  # Variables exógenas de entrenamiento y del periodo a pronosticar
  xreg_train <- cbind(TIIE      = datos_train$TIIE,
                      Inflacion = datos_train$Inflacion)
  xreg_test  <- matrix(c(datos_test$TIIE, datos_test$Inflacion),
                       nrow = 1,
                       dimnames = list(NULL, c("TIIE", "Inflacion")))
  
  # ARIMA (2,1,2)
  tryCatch({
    m_arima       <- Arima(ts_train, order = c(2, 1, 2))
    pred_arima[i] <- forecast(m_arima, h = h)$mean[1]
  }, error = function(e) { pred_arima[i] <<- NA })
  
  # ARIMAX (3,0,2)
  tryCatch({
    m_arimax       <- Arima(ts_train, order = c(3, 0, 2), xreg = xreg_train)
    pred_arimax[i] <- forecast(m_arimax, xreg = xreg_test, h = h)$mean[1]
  }, error = function(e) { pred_arimax[i] <<- NA })
}

# Tabla de métricas de error fuera de muestra
rmse <- function(real, pred) round(sqrt(mean((real - pred)^2, na.rm = TRUE)), 4)
mae  <- function(real, pred) round(mean(abs(real - pred),     na.rm = TRUE), 4)
mape <- function(real, pred) round(mean(abs((real - pred) / real) * 100, na.rm = TRUE), 4)

metricas <- data.frame(
  Modelo = c("ARIMA", "ARIMAX"),
  RMSE   = c(rmse(real, pred_arima),  rmse(real, pred_arimax)),
  MAE    = c(mae(real, pred_arima),   mae(real, pred_arimax)),
  MAPE   = c(mape(real, pred_arima),  mape(real, pred_arimax))
)

metricas

# Gráfica comparativa de pronósticos vs valores reales
fechas_test <- datos$Fecha[(ventana + 1):n]

df_plot <- data.frame(
  Fecha  = rep(fechas_test, 3),
  Valor  = c(real, pred_arima, pred_arimax),
  Serie  = rep(c("Real", "ARIMA", "ARIMAX"), each = n_pasos)
)

p <- ggplot(df_plot, aes(x = Fecha, y = Valor, color = Serie, linetype = Serie)) +
  geom_line(linewidth = 0.8) +
  scale_color_manual(values = c("Real" = "black", "ARIMA" = "steelblue", "ARIMAX" = "darkred")) +
  scale_linetype_manual(values = c("Real" = "solid", "ARIMA" = "dashed", "ARIMAX" = "dashed")) +
  labs(title = "Validación Rolling Window",
       subtitle = paste("Ventana de entrenamiento:", ventana, "meses con horizonte de 1 mes"),
       x = "Año", y = "Expectativa de Inflacion") +
  theme_minimal(base_size = 13)
print(p)