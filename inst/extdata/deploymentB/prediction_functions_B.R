predict_survival_B <-
function(
    model,
    X,
    aft_scale,
    horizon = 60) {
  
  # Validate inputs
  stopifnot(
    length(aft_scale) == 1,
    is.finite(aft_scale),
    aft_scale > 0,
    length(horizon) == 1,
    is.finite(horizon),
    horizon > 0
  )
  
  # Create prediction DMatrix
  dnew <- xgb.DMatrix(X)
  
  # Predict log survival time
  pred_log_time <- as.numeric(
    predict(
      model,
      dnew,
      outputmargin = TRUE
    )
  )
  
  # Calculate median survival time
  pred_median_time <- exp(
    pred_log_time
  )
  
  # Calculate standardized log time
  z <- (
    log(horizon) - pred_log_time
  ) / aft_scale
  
  # Calculate mortality risk
  pred_risk <- pnorm(z)
  
  # Calculate survival probability
  pred_survival <- pnorm(
    z,
    lower.tail = FALSE
  )
  
  # Return prediction results
  return(data.frame(
    predicted_log_time = pred_log_time,
    predicted_median_time = pred_median_time,
    predicted_risk_60 = pred_risk,
    predicted_survival_60 = pred_survival
  ))
}
