.capstone_cache <- new.env(parent = emptyenv())

capstone_asset <- function(...) {
  system.file("extdata", ..., package = "bio215capstone", mustWork = TRUE)
}

subtype_resources <- function(model) {
  if (is.null(.capstone_cache$subtype)) {
    backend <- new.env(parent = baseenv())
    sys.source(capstone_asset("handoffA", "predict_model_A.R"), envir = backend)
    .capstone_cache$subtype <- backend
  }
  backend <- .capstone_cache$subtype
  if (is.null(backend[[model]])) {
    backend[[model]] <- backend$load_model_A(
      capstone_asset("handoffA", paste0(model, "_model_bundle.rds"))
    )
  }
  backend
}

survival_resources <- function() {
  if (is.null(.capstone_cache$survival)) {
    directory <- capstone_asset("deploymentB")
    backend <- new.env(parent = baseenv())
    for (script in c("prediction_interface_B.R", "input_validation_B.R")) {
      sys.source(file.path(directory, script), envir = backend)
    }
    backend$resources <- backend$load_prediction_resources_B(directory)
    .capstone_cache$survival <- backend
  }
  .capstone_cache$survival
}

predict_subtype <- function(new_data, model = c("A3", "A1", "A2"),
                            type = c("class", "details")) {
  model <- check_choice(match.arg(model), "model")
  type <- check_choice(match.arg(type), "type")
  backend <- subtype_resources(model)
  bundle <- backend[[model]]
  required <- backend$model_A_required_columns(bundle)
  new_data <- check_frame(new_data, model, required)
  if (!"patient_id" %in% names(new_data)) {
    new_data$patient_id <- paste0("row_", seq_len(nrow(new_data)))
  }
  ids <- trimws(as.character(new_data$patient_id))
  if (anyNA(ids) || any(ids == "") || anyDuplicated(ids)) {
    input_error(model, "Use unique, non-blank patient_id values after trimming, or omit the column.")
  }
  new_data$patient_id <- ids

  empty <- required[vapply(new_data[required], function(x) all(is.na(x)), logical(1))]
  if (length(empty)) {
    column_error(model, "Required columns entirely missing", empty,
                 "Supply at least one observation per required column in the batch.")
  }

  result <- subtype_result(backend, new_data, bundle, model)
  result$model <- model
  if (type == "class") result$predicted_subtype else result
}

predict_survival <- function(new_data, model = c("B1", "B2", "B3"),
                             type = c("median", "risk", "survival", "log_time", "details")) {
  model <- check_choice(match.arg(model), "model")
  type <- check_choice(match.arg(type), "type")
  backend <- survival_resources()
  required <- backend$required_input_columns_B(backend$resources, model)
  new_data <- check_frame(new_data, model, required)
  result <- tryCatch(
    backend$predict_validated_patients_B(new_data, backend$resources, model),
    error = function(e) survival_input_error(e, model)
  )
  switch(type,
    median = result$predicted_median_time,
    risk = result$predicted_risk_60,
    survival = result$predicted_survival_60,
    log_time = result$predicted_log_time,
    details = result
  )
}
