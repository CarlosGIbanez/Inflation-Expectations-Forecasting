library(vars)
# Modelo VAR

# Construir matriz con todas las variables
var_data <- cbind(df$media, df$Inflacion, df$dTIIE)

colnames(var_data) <- c("media", "inflacion", "dTIIE")

# Selección de rezagos — criterios de información
lag_selection <- VARselect(var_data, lag.max = 12, type = "const")
lag_selection$selection  # AIC, BIC, HQ, FPE
# Con 4 variables y ~290 observaciones, un VAR(10) estima 4×4×10+4=1644 \times 4 \times 10 + 4 = 164
# 4×4×10+4=164 parámetros — demasiado para tu tamaño de muestra. AIC y FPE casi seguramente están sobreparametrizando.

# Empecemos con 3 rezagos
var_model <- VAR(var_data, p = 3, type = "const")
summary(var_model)

# Diagnóstico clave: ¿quedan autocorrelaciones en los residuos?
serial.test(var_model, lags.pt = 12, type = "PT.asymptotic")

# Buscar el rezago mínimo que limpia autocorrelación
for (p in 3:24) {
  model_temp <- VAR(var_data, p = p, type = "const")
  test_temp  <- serial.test(model_temp, lags.pt = 24, 
                            type = "PT.asymptotic")
  cat("p =", p, "| Chi-sq =", round(test_temp$serial$statistic, 2),
      "| p-value =", round(test_temp$serial$p.value, 4), "\n")
}
