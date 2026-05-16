# Modelo ARIMAX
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

# Ver la serie
p <- autoplot(ts_media) +
  labs(title = "Expectativas Privadas de Inflación",
       subtitle = "Serie mensual de Mayo 2001 a Abril 2026",
       x = "Año", y = "Expectativa de Inflación") +
  theme_minimal(base_size = 13)
print(p)

# Correlación entre la variable objetivo y las exógenas
# Mientras más cercano a 1 o -1, más relevante es la variable
cor(datos$media, datos$TIIE)
cor(datos$media, datos$Inflacion)

# Matriz de variables exógenas
xreg_train <- cbind(
  TIIE      = datos$TIIE,
  Inflacion = datos$Inflacion
)

# Tabla comparativa de modelos con variables exógenas
combinaciones <- expand.grid(p = 0:3, d = c(0, 1), q = 0:2)

resultados <- do.call(rbind, lapply(1:nrow(combinaciones), function(i) {
  p <- combinaciones$p[i]
  d <- combinaciones$d[i]
  q <- combinaciones$q[i]
  tryCatch({
    m <- Arima(ts_media, order = c(p, d, q), xreg = xreg_train)
    data.frame(
      Modelo = paste0("ARIMAX(", p, ",", d, ",", q, ")"),
      AIC    = round(AIC(m), 2),
      BIC    = round(BIC(m), 2),
      RMSE   = round(sqrt(mean(residuals(m)^2)), 4)
    )
  }, error = function(e) NULL)
}))

# Ordenar por AIC (menor = mejor)
resultados[order(resultados$AIC), ]

# Estimación del modelo
# El orden del ARIMAX es el mejor resultado del ajuste por AIC
modelo_arimax <- Arima(ts_media,
                       order = c(3, 0, 2),
                       xreg  = xreg_train)
summary(modelo_arimax)

# Diagnóstico de residuos
checkresiduals(modelo_arimax)

# Prueba Ljung-Box sobre los residuos
# p > 0.05 = residuos sin autocorrelación (modelo bien especificado)
Box.test(residuals(modelo_arimax), lag = 12, type = "Ljung-Box")

# Valores futuros de las variables exógenas para el pronóstico
# Usamos el último valor observado de cada variable como aproximación
xreg_futuro <- matrix(
  c(rep(tail(datos$TIIE, 1), 12),
    rep(tail(datos$Inflacion, 1), 12)),
  nrow = 12, ncol = 2,
  dimnames = list(NULL, c("TIIE", "Inflacion"))
)

# Pronóstico 12 meses
pronostico <- forecast(modelo_arimax, xreg = xreg_futuro, h = 12)
pronostico

# Gráfica del pronóstico
p <- autoplot(pronostico) +
  labs(title = paste("Pronostico", as.character(modelo_arimax)),
       subtitle = "Horizonte: 12 meses | Bandas de confianza: 80% y 95%",
       x = "Año", y = "Expectativa de Inflacion (%)") +
  theme_minimal(base_size = 13)
print(p)