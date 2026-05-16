library(forecast)
monthplot(var_data[,'Inflation'])
seasonplot(var_data[,'Inflation'], year.labels = TRUE)

stl_inf <- stl(var_data[,'Inflation'], s.window = "periodic")
plot(stl_inf)