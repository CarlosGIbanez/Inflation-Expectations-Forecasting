rolling_window <- function(model,var_data, p, exo=None){
  n         <- nrow(var_data)
  train_end <- round(n * 0.8)  # 80% for initial training window
  h_max     <- 3                 # maximum horizon
  
  # Storage: rows = rolling steps, cols = horizons 1, 2, 3
  errors <- matrix(NA, nrow = n - train_end - h_max + 1, ncol = h_max)
  
  for (i in seq_len(nrow(errors))) {
    end_i   <- train_end + i - 1
    y_train <- var_data[1:end_i, ]
    
    fcast <- predict(model, n.ahead = h_max, du)
    
    for (h in 1:h_max) {
      actual <- var_data[end_i + h, 'Expected']
      pred   <- fcast$fcst$Expected[h, "fcst"]
      errors[i, h] <- (actual - pred)^2
    }
  }
  
  # RMSE per horizon
  rmse <- sqrt(colMeans(errors, na.rm = TRUE))
  names(rmse) <- paste0("h=", 1:h_max)
  
  print(paste("Con", p, "rezagos"))
  print(rmse)
} 

for (p in 1:12){
  rolling_window(var_data,p)
}

rolling_window(var_dum,var_data[,c("Expected", "Inflation", "TIIE")],4,exo=exo)

# -------------------------------------------------------------------------------------------------
rolling_window_garch <- function(model_data, p, exo_matrix) {
  
  n         <- nrow(model_data)
  train_end <- round(n * 0.8)
  h_max     <- 3
  n_rolls   <- n - train_end - h_max
  
  # Expected is column 1 — adjust if order differs in your data
  exp_col <- which(colnames(model_data) == "Expected")
  
  # Storage
  errors    <- matrix(NA, nrow = n_rolls, ncol = h_max)
  intervals <- array(NA, dim = c(n_rolls, h_max, 2))  # [step, horizon, lower/upper]
  
  # DCC-GARCH spec — defined once outside loop for efficiency
  garch_spec <- ugarchspec(
    variance.model     = list(model = "sGARCH", garchOrder = c(1,1)),
    mean.model         = list(armaOrder = c(0,0), include.mean = FALSE),
    distribution.model = "norm"
  )
  
  dcc_spec <- dccspec(
    uspec        = multispec(replicate(ncol(model_data), garch_spec)),
    dccOrder     = c(1,1),
    distribution = "mvnorm"
  )
  
  cat("Starting rolling window —", n_rolls, "steps\n")
  
  for (i in seq_len(n_rolls)) {
    
    if (i %% 10 == 0) cat("Step", i, "of", n_rolls, "\n")  # progress
    
    end_i      <- train_end + i - 1
    y_train    <- model_data[1:end_i, ]
    exo_train  <<- exo_matrix[1:end_i, , drop = FALSE]
    exo_future <<- exo_matrix[(end_i+1):(end_i+h_max), , drop = FALSE]
    
    # ── Step 1: VAR point forecasts ──────────────────────────────────────
    fit <- tryCatch(
      VAR(y_train, p = p, type = "const", exogen = exo_train),
      error = function(e) NULL
    )
    if (is.null(fit)) next
    
    fcast <- predict(fit, n.ahead = h_max, dumvar = exo_future)
    
    # ── Step 2: DCC-GARCH on VAR residuals ───────────────────────────────
    var_resid <- residuals(fit)
    
    dcc_fit <- tryCatch(
      dccfit(dcc_spec, data = var_resid,
             fit.control = list(eval.se = FALSE)),  # faster — no SEs needed
      error = function(e) NULL
    )
    
    dcc_fcast <- if (!is.null(dcc_fit)) {
      tryCatch(dccforecast(dcc_fit, n.ahead = h_max),
               error = function(e) NULL)
    } else NULL
    
    # ── Step 3: Store results ─────────────────────────────────────────────
    for (h in 1:h_max) {
      actual       <- model_data[end_i + h, "Expected"]
      pred         <- fcast$fcst$Expected[h, "fcst"]
      errors[i, h] <- (actual - pred)^2
      
      if (!is.null(dcc_fcast)) {
        sd_h <- sqrt(rcov(dcc_fcast)[[1]][exp_col, exp_col, h])
        intervals[i, h, 1] <- pred - 1.96 * sd_h   # lower
        intervals[i, h, 2] <- pred + 1.96 * sd_h   # upper
      }
    }
  }
  
  # ── RMSE per horizon ────────────────────────────────────────────────────
  rmse <- sqrt(colMeans(errors, na.rm = TRUE))
  names(rmse) <- paste0("h=", 1:h_max)
  
  # ── Interval coverage: % of actuals inside 95% PI ───────────────────────
  # Valid model should be near 95%
  coverage <- sapply(1:h_max, function(h) {
    actuals <- model_data[(train_end+1+h):(train_end+n_rolls+h), "Expected"]
    inside  <- actuals >= intervals[, h, 1] & actuals <= intervals[, h, 2]
    mean(inside, na.rm = TRUE)
  })
  names(coverage) <- paste0("h=", 1:h_max)
  
  list(
    rmse      = rmse,
    coverage  = coverage,
    errors    = errors,
    intervals = intervals
  )
}

results <- rolling_window_garch(
  model_data = var_data[,c("Expected", "Inflation", "TIIE")],
  p = 4,
  exo_matrix = exo
)
rm(exo_train, exo_future, envir = .GlobalEnv)

results$rmse      # point forecast accuracy
results$coverage  # interval validity — should be near 0.95
