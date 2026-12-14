# Keep match.arg's defaults and partial matches, but name the offending argument.
check_choice <- function(expr, argument) {
  tryCatch(force(expr), error = function(e) {
    stop("Invalid ", argument, ". ", conditionMessage(e), call. = FALSE)
  })
}

input_error <- function(model, ...) {
  stop(model, ": ", ..., ' See capstone_input_schema("', model, '").', call. = FALSE)
}

column_error <- function(model, problem, columns, hint) {
  # Wide molecular panels can have hundreds of missing columns.
  shown <- substr(columns[seq_len(min(3L, length(columns)))], 1L, 40L)
  input_error(model, problem, " (", length(columns), "): ",
              paste(shown, collapse = ", "),
              if (length(columns) > 3L) paste0(" and ", length(columns) - 3L, " more"),
              ". ", hint)
}

check_frame <- function(x, model, required) {
  if (!is.data.frame(x) || !nrow(x)) {
    input_error(model, "Supply a data frame with at least one row.")
  }
  # The frozen scripts use base data.frame indexing, including x[, cols].
  # Strip subclass dispatch locally without changing column names or values.
  if (!identical(class(x), "data.frame")) class(x) <- "data.frame"
  duplicate <- unique(names(x)[duplicated(names(x))])
  if (length(duplicate)) {
    column_error(model, "Duplicate column names", duplicate, "Keep one column per name.")
  }
  missing <- setdiff(required, names(x))
  if (length(missing)) {
    column_error(model, "Missing required columns", missing,
                 "Restore the original names. Read CSV with check.names = FALSE.")
  }
  x
}

# Translate only known input diagnostics. Unexpected model errors propagate.
numeric_error <- function(model, column, rows = NULL) {
  input_error(model, "Invalid numeric input in ", column, rows,
              ". Use finite numbers or NA for missing measurements.")
}

subtype_result <- function(backend, x, bundle, model) {
  withCallingHandlers(
    backend$predict_model_A(x, bundle),
    error = function(e) {
      # The archived validator appends the field name after a full-width colon.
      parts <- strsplit(conditionMessage(e), "\uff1a", fixed = TRUE)[[1L]]
      prep <- bundle$preprocessor
      if (length(parts) == 2L && parts[2L] %in% c(prep$numeric_cols, prep$expression_cols)) {
        numeric_error(model, parts[2L])
      }
    },
    warning = function(w) {
      msg <- conditionMessage(w)
      field <- sub(" .*", "", msg)
      if (field %in% bundle$preprocessor$categorical_cols && grepl("Unknown", msg, fixed = TRUE)) {
        warning(model, ": Unrecognized category in ", field,
                ' mapped to Unknown. See capstone_input_schema("', model, '").', call. = FALSE)
        invokeRestart("muffleWarning")
      }
    }
  )
}

survival_input_error <- function(e, model) {
  msg <- conditionMessage(e)
  if (startsWith(msg, "Invalid numeric input in ")) {
    fields <- strsplit(sub("^Invalid numeric input in ", "", msg), "; row(s): ",
                       fixed = TRUE)[[1L]]
    rows <- NULL
    if (length(fields) == 2L) {
      indices <- strsplit(fields[2L], ", ", fixed = TRUE)[[1L]]
      first <- indices[seq_len(min(3L, length(indices)))]
      rows <- paste0(" at row(s) ", paste(first, collapse = ", "),
                     if (length(indices) > 3L) " and others")
    }
    numeric_error(model, fields[1L], rows)
  }
  if (startsWith(msg, "Invalid category in ")) {
    column <- sub("[.] Allowed values:.*", "", sub("^Invalid category in ", "", msg))
    input_error(model, "Invalid category in ", column, ". Use a listed level or NA.")
  }
  if (msg %in% c("Patient IDs cannot be missing or empty.", "Duplicate patient IDs.")) {
    input_error(model, "Use unique, non-blank patient_id values after trimming, or omit the column.")
  }
  if (msg == "Age must be positive.") input_error(model, "age_at_diagnosis must be positive.")
  if (msg == "Positive lymph node counts must be integers.") {
    input_error(model, "lymph_nodes_examined_positive must be an integer.")
  }
  if (startsWith(msg, "Negative clinical value in ")) {
    input_error(model, msg, ". Check the measurement and its units.")
  }
  if (startsWith(msg, "Invalid mutation input in ")) input_error(model, msg)
  stop(e)
}
