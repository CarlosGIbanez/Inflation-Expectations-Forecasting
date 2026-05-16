#Librerias
library(lmtest)     # serial.test wrapper
library(ggplot2)    # Graficas 
library(dplyr)
library(tidyr)      # 
library(urca)       # AIC y KPSS
library(dynlm)
library(forecast)   # Para usar el auto.arima()
library(ARDL)       # Para ARDL
library(car)
library(sandwich)   # Errores HAC
library(lubridate)  # Para usar las fechas en las graficas

# Preparacion de datos
datos <- read.csv("Datos.csv")

df_Ray <- data.frame(
  fecha = datos$Fecha, 
  exp = datos$media, #Es la inflacion que se pronostica en t
  inf = datos$Inflacion, #Es la inflacion actual en t
  tasa = datos$TIIE #Es la TIIE
)

# Conversion a time series
ts_Ray <- ts(df_Ray[,-1], start = c(2001,5), frequency = 12)
colnames(ts_Ray) <- c('exp', 'inf', 'tasa')

# Verificacion visual 
df_plot <- as.data.frame(ts_Ray) %>%
  mutate(fecha = time(ts_Ray)) %>%
  pivot_longer(cols = c(exp, inf, tasa), 
               names_to = "variable", 
               values_to = "valor")

ggplot(df_plot, aes(x = fecha, y = valor)) +
  geom_line(color = "darkblue") +
  facet_wrap(~ variable, scales = "free_y", ncol = 1) +
  labs(title = "Series de Tiempo", x = "Fecha", y = "") +
  theme_minimal()

#Con esto podemos ver que las series tienen picos en distintos años

#Por lo tanto se hacen las siguientes pruebas de estacionareidad

evaluar_estacionariedad <- function(serie, nombre) {
  cat("Serie:", nombre, "\n")

# ADF (H0: raiz unitaria)
adf_res <- ur.df(serie, type = "drift", selectlags = "AIC")
tau <- adf_res@teststat[1]             
cv  <- adf_res@cval[1, ]              # 1%, 5%, 10%
cat("ADF (ur.df) - estadistico tau:", round(tau, 3), "\n")
cat("  Valores criticos: 1%=", cv[1], " 5%=", cv[2], " 10%=", cv[3], "\n")
# Rechazo H0 si tau < valor critico 
es_estacionaria_adf <- tau < cv[2]
cat("  Conclusión ADF (5%): ", ifelse(es_estacionaria_adf, "Estacionaria", "NO estacionaria"), "\n")

# KPSS (H0: estacionaria)
kpss_res <- ur.kpss(serie, type = "mu")  
kstat <- kpss_res@teststat
kcv   <- kpss_res@cval                   # 10%, 5%, 2.5%, 1%
cat("KPSS (ur.kpss) - estadistico:", round(kstat, 3), "\n")
cat("  Valores criticos: 10%=", kcv[1], " 5%=", kcv[2], " 2.5%=", kcv[3], " 1%=", kcv[4], "\n")
# Rechazo H0 si estadistico > valor critico
es_estacionaria_kpss <- kstat < kcv[2]
cat("  Conclusión KPSS (5%): ", ifelse(es_estacionaria_kpss, "Estacionaria", "NO estacionaria"), "\n")


# Conclusión
cat(">>> Resumen:", nombre,
    "| ADF:", ifelse(es_estacionaria_adf, "I(0)", "I(1)"),
    "| KPSS:", ifelse(es_estacionaria_kpss, "I(0)", "I(1)"), "\n")
}

evaluar_estacionariedad(ts_Ray[, "exp"],  "exp")
evaluar_estacionariedad(ts_Ray[, "inf"],  "inf")
evaluar_estacionariedad(ts_Ray[, "tasa"], "tasa")

#A estos resultados, exp es estacionaria, inf tambien y tasa es la no estacionaria

#Proponemos un DL(6) con exp ~ L(inf,1) + L(inf,2) + L(inf,3) + L(inf,4) + L(inf,5) + L(inf,6)
#Esto se hace pues tengo el argumento que existen espectativas adaptativas
#Por lo tanto, la expectativa de la tasa depende del promedio de las ultimas 6 observaciones de inf


#=============================DL(6)===================================#

dl6 <- dynlm(exp ~ L(inf, 1) + L(inf, 2) + L(inf, 3) + L(inf, 4) + L(inf, 5) + L(inf, 6), data = ts_Ray)

summary(dl6)

# Aqui nos dice que solo el rezago 1 y 6 son significativos solo al 10%, el resto no

# Diagnosticos 

cat("\n Breusch-Godfrey (autocorrelacion residuos, hasta lag 12) \n") #H0: Autocorrelación
print(bgtest(dl6, order = 12)) # p-value de casi 0 -> hay autocorrelacion

cat("\n Breusch-Pagan (heterocedasticidad) \n") #H0: Heterocedasticidad
print(bptest(dl6)) # p-value de 1.6e^-5 -> Hay heterocedasticidad 

# Al ver que existen ambos problemas proponemos los errores HAC para corregir ambos a la vez

# Errores HAC (Newey-West)
coeftest(dl6, vcov = NeweyWest(dl6))

# En estos nuevos coeficientes solo el 3 y 6to rezago son significativos al 10%

# Sin embargo, lo que nos importa más es la capacidad de prediccion del modelo, por lo que eso es el siguiente paso

# Hacemos un rolling window

K <- 12  # evaluar los ultimos 12 meses
n <- nrow(ts_Ray)
errores <- numeric(K)

for (i in 1:K) {
  t_pred <- n - K + i          # indice del punto a predecir
  ts_win <- window(ts_Ray, end = time(ts_Ray)[t_pred - 1])
  
  mod_tmp <- dynlm(exp ~ L(inf,1) + L(inf,2) + L(inf,3) + L(inf,4) + L(inf,5) + L(inf,6), data = ts_win)
  
  b <- coef(mod_tmp)
  pred_i <- b["(Intercept)"] + b["L(inf, 1)"] * ts_Ray[t_pred-1, "inf"]  + b["L(inf, 2)"] * ts_Ray[t_pred-2, "inf"]  + b["L(inf, 3)"] * ts_Ray[t_pred-3, "inf"]  +
    b["L(inf, 4)"] * ts_Ray[t_pred-4, "inf"]  + b["L(inf, 5)"] * ts_Ray[t_pred-5, "inf"]  + b["L(inf, 6)"] * ts_Ray[t_pred-6, "inf"]
  
  errores[i] <- ts_Ray[t_pred, "exp"] - pred_i
}

cat("\n Metricas rolling (ultimos", K, "periodos) \n")
cat("RMSE: ", round(sqrt(mean(errores^2)), 4), "\n") #Raiz del Error Cuadratico Medio
cat("MAD:  ", round(mean(abs(errores)), 4), "\n") # Desviacion Absoluta Media 
cat("MAPE: ", round(mean(abs(errores) / abs(tail(ts_Ray[,"exp"], K))) * 100, 2),"%\n") #Error Porcentual Absoluto Medio

# Agregamos un gráfico para ver como predice este modelo usando un rolling window

fechas_pred <- date_decimal(time(ts_Ray)[(n - K + 1):n])  # Convierte a Date
reales_pred <- as.numeric(ts_Ray[(n - K + 1):n, "exp"])


predicciones <- reales_pred - errores  # pred = real - error

df_grafica <- data.frame(
  fecha      = fechas_pred,
  Real       = reales_pred,
  Prediccion = predicciones
) %>%
  pivot_longer(cols = c(Real, Prediccion),
               names_to  = "tipo",
               values_to = "valor")

ggplot(df_grafica, aes(x = fecha, y = valor, color = tipo, linetype = tipo)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  scale_color_manual(values = c("Real" = "darkblue", "Prediccion" = "darkred")) +
  scale_linetype_manual(values = c("Real" = "solid", "Prediccion" = "dashed")) +
  labs(title    = "DL(6): Predicción rolling vs Valor real",
       subtitle = "Expectativas de inflación — últimos 12 meses",
       x = "Fecha", y = "Expectativas de inflación (%)",
       color = NULL, linetype = NULL) +
  theme_minimal() +
  theme(legend.position = "bottom")

df_errores <- data.frame(fecha = fechas_pred, error = errores)
ggplot(df_errores, aes(x = fecha, y = error)) +
  geom_col(aes(fill = error > 0), alpha = 0.7) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(title = "Errores de predicción (Real - Predicción)", x = "Fecha", y = "Error") +
  theme_minimal() + guides(fill = "none")

# Verificar si el sesgo es estadisticamente significativo
t.test(errores, mu = 0)

#======================FIN DL(6)========================================#

#======================INICIO ADL(1,6)==================================#

#En vista de que las predicciones no son tan buenas, agregaré algo de "memoria" a mi variable

# Hacemos esta modificacion asi:

adl16 <- dynlm(exp ~ L(exp, 1) + L(inf, 1) + L(inf, 2) + L(inf, 3) + L(inf, 4) + L(inf, 5) + L(inf, 6),
               data = ts_Ray)

summary(adl16)

# Errores HAC 
cat("\n Coeficientes con errores HAC \n")
coeftest(adl16, vcov = NeweyWest(adl16))

# Test F conjunto con HAC
cat("\n Test F conjunto (HAC) \n")
linearHypothesis(adl16,c("L(exp, 1)=0","L(inf, 1)=0", "L(inf, 2)=0", "L(inf, 3)=0", 
                         "L(inf, 4)=0", "L(inf, 5)=0", "L(inf, 6)=0"),vcov = NeweyWest(adl16))

# Diagnosticos
cat("\n Breusch-Godfrey \n")
print(bgtest(adl16, order = 12))

cat("\n Breusch-Pagan \n")
print(bptest(adl16))

 #Hacemos otro rolling window pero con este ADL
errores_adl <- numeric(K)

for (i in 1:K) {
  t_pred1 <- n - K + i
  ts_win1 <- window(ts_Ray, end = time(ts_Ray)[t_pred1 - 1])
  
  mod_tmp <- dynlm(exp ~ L(exp, 1) + L(inf, 1) + L(inf, 2) + L(inf, 3) + L(inf, 4) + L(inf, 5) + L(inf, 6), data = ts_win1)
  
  b <- coef(mod_tmp)
  pred_i <- b["(Intercept)"] + b["L(exp, 1)"] * ts_Ray[t_pred1-1, "exp"] + b["L(inf, 1)"] * ts_Ray[t_pred1-1, "inf"] +
    b["L(inf, 2)"] * ts_Ray[t_pred1-2, "inf"] + b["L(inf, 3)"] * ts_Ray[t_pred1-3, "inf"] + b["L(inf, 4)"] * ts_Ray[t_pred1-4, "inf"] +
    b["L(inf, 5)"] * ts_Ray[t_pred1-5, "inf"] + b["L(inf, 6)"] * ts_Ray[t_pred1-6, "inf"]
  
  errores_adl[i] <- ts_Ray[t_pred1, "exp"] - pred_i
}

cat("\n Metricas rolling ADL(1,6) \n")
cat("RMSE: ", round(sqrt(mean(errores_adl^2)), 4), "\n") 
cat("MAE:  ", round(mean(abs(errores_adl)), 4), "\n")
cat("MAPE: ", round(mean(abs(errores_adl) / abs(tail(ts_Ray[,"exp"], K))) * 100, 2), "%\n")

# Test sesgo
cat("\n Test sesgo \n")
print(t.test(errores_adl, mu = 0))


# Grafica comparativa: DL(6) vs ADL(1,6) vs Real

reales_pred    <- as.numeric(ts_Ray[(n - K + 1):n, "exp"])
pred_dl6       <- reales_pred - errores
pred_adl16     <- reales_pred - errores_adl

df_comp <- data.frame(
  fecha   = fechas_pred,
  Real    = reales_pred,
  DL6     = pred_dl6,
  ADL16   = pred_adl16
) %>%
  pivot_longer(cols = c(Real, DL6, ADL16),
               names_to  = "modelo",
               values_to = "valor")

ggplot(df_comp, aes(x = fecha, y = valor, color = modelo, linetype = modelo)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  scale_color_manual(values = c("Real"  = "darkblue",
                                "DL6"   = "darkred",
                                "ADL16" = "darkgreen")) +
  scale_linetype_manual(values = c("Real"  = "solid",
                                   "DL6"   = "dashed",
                                   "ADL16" = "dashed")) +
  labs(title    = "DL(6) vs ADL(1,6): Predicción rolling vs Valor real",
       subtitle = "Expectativas de inflación — últimos 12 meses",
       x = "Fecha", y = "Expectativas de inflación (%)",
       color = NULL, linetype = NULL) +
  theme_minimal() +
  theme(legend.position = "bottom")

# Al ver la gran significancia que tiene el primer rezago de exp, usaré un auto.ardl() para ver el mejor modelo

# Busca la combinacion optima de p (rezagos de exp) y q (rezagos de inf)
# max_p y max_q definen el espacio de busqueda
ardl_sel <- auto_ardl(exp ~ inf, 
                      data    = ts_Ray,
                      max_order = c(6, 6),  # max 6 rezagos para cada variable
                      selection = "AIC")

cat("Orden optimo segun AIC:\n")
print(ardl_sel$top_orders)  # muestra los mejores modelos rankeados

# Estimar el modelo optimo
ardl_opt <- ardl_sel$best_model
summary(ardl_opt)

# Ver que orden quedo seleccionado
cat("\nModelo seleccionado: ARDL(",ardl_sel$best_order[1], ",", ardl_sel$best_order[2], ")\n")

# Al ejecutar estos pasos, el mejor modelo es un ARDL(5,1) = ADL(5,1)

ardl51 <- dynlm(exp ~ L(exp, 1) + L(exp, 2) + L(exp, 3) + L(exp, 4) + L(exp, 5) +
                  L(inf, 1),
                data = ts_Ray)

summary(ardl51)

cat("\n Coeficientes con errores HAC \n")
coeftest(ardl51, vcov = NeweyWest(ardl51))

cat("\n Breusch-Godfrey \n")
print(bgtest(ardl51, order = 12))

cat("\n Breusch-Pagan \n")
print(bptest(ardl51))

#Rolling window con ardl(5,1)
  
errores_ardl51 <- numeric(K)

for (i in 1:K) {
  t_pred2 <- n - K + i
  ts_win2 <- window(ts_Ray, end = time(ts_Ray)[t_pred2 - 1])
  
  mod_tmp2 <- dynlm(exp ~ L(exp, 1) + L(exp, 2) + L(exp, 3) + L(exp, 4) + L(exp, 5) + L(inf, 1), data = ts_win2)
  
  b <- coef(mod_tmp2)
  pred_i <- b["(Intercept)"] + b["L(exp, 1)"] * ts_Ray[t_pred2-1, "exp"] + b["L(exp, 2)"] * ts_Ray[t_pred2-2, "exp"] +
    b["L(exp, 3)"] * ts_Ray[t_pred2-3, "exp"] + b["L(exp, 4)"] * ts_Ray[t_pred2-4, "exp"] + 
    b["L(exp, 5)"] * ts_Ray[t_pred2-5, "exp"] + b["L(inf, 1)"] * ts_Ray[t_pred2-1, "inf"]
  
  errores_ardl51[i] <- ts_Ray[t_pred2, "exp"] - pred_i
}

cat("\n Metricas rolling ARDL(5,1) \n")
cat("RMSE: ", round(sqrt(mean(errores_ardl51^2)), 4), "\n")
cat("MAE:  ", round(mean(abs(errores_ardl51)), 4), "\n")
cat("MAPE: ", round(mean(abs(errores_ardl51) / abs(tail(ts_Ray[,"exp"], K))) * 100, 2), "%\n")

cat("\n Test sesgo \n")
print(t.test(errores_ardl51, mu = 0))

#
# Grafica: los tres modelos vs real

pred_ardl51 <- reales_pred - errores_ardl51

df_comp2 <- data.frame(
  fecha    = fechas_pred,
  Real     = reales_pred,
  DL6      = pred_dl6,
  ADL16    = pred_adl16,
  ARDL51   = pred_ardl51
) %>%
  pivot_longer(cols = c(Real, DL6, ADL16, ARDL51),
               names_to  = "modelo",
               values_to = "valor")

ggplot(df_comp2, aes(x = fecha, y = valor, color = modelo, linetype = modelo)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  scale_color_manual(values = c("Real"   = "darkblue",
                                "DL6"    = "darkred",
                                "ADL16"  = "darkgreen",
                                "ARDL51" = "darkorange")) +
  scale_linetype_manual(values = c("Real"   = "solid",
                                   "DL6"    = "dashed",
                                   "ADL16"  = "dashed",
                                   "ARDL51" = "dashed")) +
  labs(title    = "Comparativa de modelos: Predicción rolling vs Valor real",
       subtitle = "Expectativas de inflación — últimos 12 meses",
       x = "Fecha", y = "Expectativas de inflación (%)",
       color = NULL, linetype = NULL) +
  theme_minimal() +
  theme(legend.position = "bottom")

# Como se ve que no mejoró mucho la capacidad predictiva con un ADL(5,1), voy a agregar la tasa




