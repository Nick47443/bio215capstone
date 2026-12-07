.capstone_cache <- new.env(parent = emptyenv())

capstone_asset <- function(...) {
  system.file("extdata", ..., package = "bio215capstone", mustWork = TRUE)
}

subtype_resources <- function(model) {
  if (is.null(.capstone_cache$subtype)) {
    backend <- new.env(parent = baseenv())
    sys.source(capstone_asset("handoff_A", "predict_model_A.R"), envir = backend)
    .capstone_cache$subtype <- backend
  }
  backend <- .capstone_cache$subtype
  if (is.null(backend[[model]])) {
    backend[[model]] <- backend$load_model_A(
      capstone_asset("handoff_A", paste0(model, "_model_bundle.rds"))
    )
  }
  backend
}

survival_resources <- function() {
  if (is.null(.capstone_cache$survival)) {
    directory <- capstone_asset("deployment_B")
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
  model <- match.arg(model)
  type <- match.arg(type)
  if (!is.data.frame(new_data) || !nrow(new_data)) {
    stop("Supply a data frame with at least one row.", call. = FALSE)
  }
  if (anyDuplicated(names(new_data))) {
    stop("Duplicate column names are not allowed.", call. = FALSE)
  }
  if (!"patient_id" %in% names(new_data)) {
    new_data$patient_id <- paste0("row_", seq_len(nrow(new_data)))
  }
  ids <- trimws(as.character(new_data$patient_id))
  if (anyNA(ids) || any(ids == "") || anyDuplicated(ids)) {
    stop("patient_id must be non-empty and unique, or omit it to generate IDs.",
         call. = FALSE)
  }
  new_data$patient_id <- ids

  backend <- subtype_resources(model)
  bundle <- backend[[model]]
  required <- backend$model_A_required_columns(bundle)
  absent <- setdiff(required, names(new_data))
  if (length(absent)) {
    stop("Missing required columns: ", paste(absent, collapse = ", "), call. = FALSE)
  }
  if (any(vapply(new_data[required], function(x) all(is.na(x)), logical(1)))) {
    stop("At least one required column is entirely missing.", call. = FALSE)
  }

  result <- backend$predict_model_A(new_data, bundle)
  result$model <- model
  if (type == "class") result$predicted_subtype else result
}

predict_survival <- function(new_data, model = c("B1", "B2", "B3"),
                             type = c("median", "risk", "survival", "log_time", "details")) {
  model <- match.arg(model)
  type <- match.arg(type)
  backend <- survival_resources()
  result <- backend$predict_validated_patients_B(new_data, backend$resources, model)
  switch(type,
    median = result$predicted_median_time,
    risk = result$predicted_risk_60,
    survival = result$predicted_survival_60,
    log_time = result$predicted_log_time,
    details = result
  )
}
