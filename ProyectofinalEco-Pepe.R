#Código y modelos propuestos por: José Luis Fernández Rivas, 2043942

library(corrplot)
library(readr)
library(tidyverse)
library(forecast)
library(tseries)
library(lmtest)
library(strucchange)

#Vamos a leer los datos mediante la función read.csv, y uso la función file.choose, pues me permite importar mediante clicks, el archivo a usar.

datos <- read.csv(file.choose("DATOS.csv"))

variables <- datos %>%
  select(TIIE = TIIE,
         Inflacion = Inflacion,
         expectativas = media,
         quiebre1 = prim_quiebre,
         quiebre2 = segu_quiebre) 

##Convertimos los datos a serie de tiempo con la función ts
##Le proporcionamos al codigo en que año y fecha empezamos
##Y especificamos que los datos son mensuales

serie_inflacion <- ts(datos$Inflacion, 
                      start = c(2001, 5), 
                      frequency = 12)

serie_TIIE <- ts(datos$TIIE, 
                 start = c(2001, 5), 
                 frequency = 12)

serie_expectativas <- ts(datos$media, 
                         start = c(2001, 5), 
                         frequency = 12)

quiebre1 <- ts(datos$prim_quiebre, 
                         start = c(2001, 5), 
                         frequency = 12)

quiebre2 <- ts(datos$segu_quiebre, 
                         start = c(2001, 5), 
                         frequency = 12)

##Vamos a observar la serie de expectativas de inflación, para ver si esta serie es estacionaria

plot(serie_expectativas, 
     main = "expectativas", 
     xlab = "Año", 
     ylab = "Expectativas de Inflación (%)", 
     col = "blue", 
     lwd = 2)

##Lo primero que notamos es que se presenta mucha varianza en los datos, y choques muy grandes, los cuales pueden causar problemas al modelar
##A simple vista la serie no se ve estacionaria

#Vamos a probar si la serie es estacionaria.

##Probamos mediante la prueba KPSS

###Hipótesis nula: La serie es estacionaria, Hipótesis alternativa la serie tiene una raíz unitaria.

kpss.test(serie_expectativas)

##La serie tiene un p-value del 0.07869, se rechaza un nivel de significancia del 5%, se puede decir que la serie es estacionaria.


##Probamos mediante la prueba Phillips-Perron
###Hipótesis nula: La serie tiene una raíz unitaria, Hipótesis alternativa: la serie es estacionaria.

pp.test(serie_expectativas)

###Dado que el p-value es del 0.01, y nos brinda una advertencia de que este puede ser menor, rechazamos la nula, concluyendo que la serie es estacionaria.

##Correlogramas

###No obstante, me causa inquietud los choques, por lo que observaremos los correlogramas de la serie

acf(serie_expectativas)
pacf(serie_expectativas)

###En el correlograma de la serie observamos que esta tiene memoria larga, un choque es persistente en el tiempo, quiero eliminar esta memoria, para que los choques no alteren mi pronóstico

###Mientras que en el parcial, observo que puede haber algún tema estacional, pues se presentan ciclos cerca del lag 1, lo que sería equivalente a 12 meses.

##El enfoque de mis modelos va a ser el corregir esta memoria, y estacionalidad, para poder encontrar modelos que no consideren los choques bruscos de periodos pasados.

#Modelo SARIMA

##Aplique primeras diferencias sobre un rezago y encontré lo siguiente:

dif_expectativas_normal <- diff(serie_expectativas)

kpss.test(dif_expectativas_normal)

###P-value del KPSS>0.1, no rechazamos la nula, presenta estacionariedad.

pp.test(dif_expectativas_normal)

###P-value de Phillips-Perron<0.01, rechazamos la nula, la serie es estacionaria.

##Correlogramas

acf(dif_expectativas_normal)
pacf(dif_expectativas_normal)

plot(dif_expectativas_normal, 
     main = "Diferencias expectativas, sin lag", 
     xlab = "Año", 
     ylab = "Expectativas de Inflación (%)", 
     col = "blue", 
     lwd = 2)

###Tanto en el correlograma, como en el parcial, se observan picos en lag=1, por lo que nos sugiere que la serie es estacional a 1 año.

##Por lo que, apliqué primeras diferencias, con el factor estacional, de 12 rezagos y encontré lo siguiente:

dif_expectativas <- diff(serie_expectativas, lag=12)

kpss.test(dif_expectativas)

pp.test(dif_expectativas)

###Los test nos brindan los mismos resultados, que las primeras diferencias normales, sin rezagos.

##Correlogramas

acf(dif_expectativas)
pacf(dif_expectativas)

plot(dif_expectativas, 
     main = "Diferencias expectativas, lag=12", 
     xlab = "Año", 
     ylab = "Expectativas de Inflación (%)", 
     col = "blue", 
     lwd = 2)


###Una vez realizados los correlogramas, encontramos que la serie en diferencias con lags anuales, muestra memoria, pero esta no presenta picos en rezagos de un año.
###Comparando a ambos, resulta mejor, el usar rezagos de 12 años, pues la serie en diferencia sin rezagos, nos induce a que nuestra serie es estacional.

##Creamos un data frame, para juntar en una matriz todas nuestra serie

datos_sarima <- ts.intersect(serie_expectativas, dif_expectativas)
datos_sarima <- as.data.frame(datos_sarima)

##Establecer el modelo SARIMA

###Al hacer estacionaria nuestra serie

#Primer modelo: SARIMA (?,?,?)(?,?,?)[12]

##Para crear la estructura de nuestro SARIMA, partimos del desconocimiento de la parte no estacional y la estacional, pues desconocemos el orden de integración, y del número de rezagos en las partes AR y MA.

##No obstante, se conoce la frecuencia estacional, debido a las pruebas mencionadas anteriormente, pues los correlogramas nos guían a que la inflación sigue un ciclo estacional de 1 año.

###Aquí comienza la etapa de probar múltiples modelos, para encontrar el orden del SARIMA

###Se usará el AIC como medida para encontrar el mejor modelo, donde cuanto menor sea el AIC, mejor va a ser el modelo.
###Este criterio va a ser similar al criterio de bondad y ajuste de Akaike visto en clase, y se intentará a prueba y error cual tiene el menor valor.

modelo1 <- arima(serie_expectativas, c(1,1,2), seasonal = list(order = c(1, 1, 1), period = 12))
summary(modelo1)

####AIC=-313.1

modelo2 <- arima(serie_expectativas, c(1,1,3), seasonal = list(order = c(1, 1, 1), period = 12))
summary(modelo2)
####AIC=-311.48

modelo3 <- arima(serie_expectativas, c(1,1,1), seasonal = list(order = c(1, 1, 1), period = 12))
summary(modelo3)
####AIC=-314.23

modelo4 <- arima(serie_expectativas, c(2,1,1), seasonal = list(order = c(1, 1, 1), period = 12))
summary(modelo4)
####AIC=-312.88

modelo5 <- arima(serie_expectativas, c(1,1,1), seasonal = list(order = c(2, 1, 1), period = 12))
summary(modelo5)
####AIC=-320.71

modelo6 <- arima(serie_expectativas, c(1,1,1), seasonal = list(order = c(2, 1, 2), period = 12))
summary(modelo6)
####AIC=-327.14

modelo7 <- arima(serie_expectativas, c(2,1,2), seasonal = list(order = c(2, 1, 2), period = 12))
summary(modelo7)
####AIC=-327.2

##El ganador en estas pruebas fue el SARIMA(2,1,2)(2,1,2)[12], por lo que lo usaremos para hacer nuestro pronóstico.

#Pronóstico

##Usamos la función forecast para pronosticar la expectativa de inflación del siguiente periodo

forecast(modelo7)
pronóstico <- forecast(modelo7)
plot(pronóstico)

#Pronóstico Mayo del 2026 para expectativas de inflación
#(3.581132, 4.076824), bajo un nivel de significancia del 5%.




#Segundo modelo: Modelo con cambio estructural 

datos_estructural <- ts.intersect(serie_expectativas, dif_expectativas_normal, quiebre1, quiebre2)

##El propósito del siguiente modelo es controlar los choques exógenos fuertes, que se presentaron en el pasado, para pronosticar.

##Como mencioné al momento de plantear el modelo pasado, sospecho de un cambio estructural debido a que existen choques demasiado grandes, los cuales se desvanecen muy lentamente en el tiempo dentro de la serie, como se mostró en la parte de correlogramas.

##Por lo que, vamos a probar mediante el algoritmo de Bai-Perron si hay algún de un cambio estructural dentro de nuestro modelo.

###El algoritmo busca lugares de quiebre los cuales minimizen la RSS, y estima MCO para cada observación con dicho cambio. Por lo que, prueba todas las combinaciones posibles para encontrar algún segmento donde haya cambio estructural.

bp_modelo1 <- breakpoints(serie_expectativas ~ dif_expectativas_normal, data=datos_estructural)
summary(bp_modelo1)
plot(bp_modelo1)

#Para elegir el número de cambios estructurales que presentará nuestro modelo, usamos el criterio Bayesiano de bondad y ajuste (BIC). 
##El punto más bajo de BIC, será el elejido para usar dicho cambio estructural.Es por ello, que usamos la gráfica como guía para encontrar dicho punto.
##En el summary del algoritmo, encontramos que el BIC más pequeño se presenta en 2 quiebres.
##Y estos son en las observaciones 48 y 243, por lo que en realidad, basandones en la serie de expectativas, estas se producen en las observaciones 49 y 244, pues nos arroja las observaciones de la intersección en función de la serie y su primera diferencia.
###Nota: En el excel, se incluyeron a mano dummys para medir el cambio estructural, tomando valores entre 0 y 1. Donde se tomará el valor de 0 antes del cambio estructural y 1 después de este cambio. Estas dummys se incluyeron una vez se corrió el código con el algoritmo.


modelobp <- tslm(serie_expectativas ~ dif_expectativas_normal + quiebre1 + quiebre2, data=datos_estructural)
summary(modelobp)

##En este paso, no puedo aplicar directamente la función de forecast, pues el código no sabe que valor tomarán mis dummys de quiebre en el fúturo. Por lo que marcará error.

###Por lo que, obtendré el valor esperado, como lo hacíamos en clase, tomando el valor esperado de mi modelo, a información actual.

###Entonces, de la regresión usaremos el valor de cada parametro para realizar el pronóstico.

coeficientes_modelo_bp <- coef(modelobp)

beta_0 <- coeficientes_modelo_bp["(Intercept)"]
beta_1 <- coeficientes_modelo_bp["dif_expectativas_normal"]
beta_q1 <- coeficientes_modelo_bp["quiebre1"]
beta_q2 <- coeficientes_modelo_bp["quiebre2"]

###A partir de este paso derivaremos el pronóstico para el siguiente periodo.

### E(y_t+1|I_t) = beta_0 + beta_1*E[(y_t+1 - y_t)|I_t] + beta_q1*E[beta_q1|I_t] + beta_q2*E[beta_q1|I_t]

### -> E(y_t+1|I_t) = beta_0 + beta_1*E[(y_t+1|I_t) - beta_1*y_t + beta_q1 * 1 + beta_q2 * 1

### E(y_t+1|I_t) - beta_1*E[(y_t+1|I_t) = beta_0 - beta_1*y_t + beta_q1 * 1 + beta_q2 * 1

### (1-beta_1)*E(y_t+1|I_t) = beta_0 - beta_1*y_t + beta_q1 * 1 + beta_q2 * 1

### E(y_t+1|I_t) = = (beta_0 - beta_1*y_t + beta_q1 + beta_q2)/(1-beta_1)

pronostico_bp <- (beta_0 - beta_1*3.821535 + beta_q1 + beta_q2)/(1-beta_1)

#Nota: y_t = 3.821535, es la última observación de las expectativas de inflación

print(pronostico_bp)

##Encontramos su intervalo de confianza

### intervalo = pronostico_bp +- (t_alpha/2)*(sigma^2)

t_alpha_2 <- qt(0.975, df = 294) 

sigma2 <- sigma(modelobp)

límite_superior <- pronostico_bp + (t_alpha_2)*(sigma2)

límite_inferior <- pronostico_bp - (t_alpha_2)*(sigma2)


#Pronóstico cambio estructural: (3.432589, 4.698633) bajo un nivel de significancia del 95%.

#Una vez encontrados los pronósticos, concluimos que el mejor pronóstico entre los que he propuesto es el SARIMA(2,1,2)(2,1,2)[12]
#Pues, presenta menor desviación, y es muy parecido al pronóstico del segundo modelo.