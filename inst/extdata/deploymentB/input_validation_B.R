# Model B input validation and risk classification
risk_right_B <- TRUE

validate_new_data_B <-
function (new_data, resources, group = "B1") 
{
    group <- match.arg(group, c("B1", "B2", "B3"))
    if (!is.data.frame(new_data)) {
        stop("Input must be a data frame.")
    }
    if (nrow(new_data) < 1L) {
        stop("No patient records were provided.")
    }
    if (anyDuplicated(names(new_data))) {
        stop("Duplicate input column names.")
    }
    prep <- resources$preprocessor
    required <- required_input_columns_B(resources, group)
    missing_columns <- setdiff(required, names(new_data))
    if (length(missing_columns) > 0L) {
        stop(paste0("Missing required columns: ", paste(missing_columns, collapse = ", ")))
    }
    output <- new_data
    if (!"patient_id" %in% names(output)) {
        output$patient_id <- paste0("Patient_", seq_len(nrow(output)))
    }
    output$patient_id <- trimws(as.character(output$patient_id))
    if (anyNA(output$patient_id) || any(output$patient_id == "")) {
        stop("Patient IDs cannot be missing or empty.")
    }
    if (anyDuplicated(output$patient_id)) {
        stop("Duplicate patient IDs.")
    }
    numeric_columns <- intersect(required, c(names(prep$numeric_medians), prep$expression_cols))
    for (nm in numeric_columns) {
        x <- trimws(as.character(output[[nm]]))
        missing <- is.na(x) | toupper(x) %in% c("", "NA", "N/A", "NULL")
        x[missing] <- NA_character_
        z <- suppressWarnings(as.numeric(x))
        invalid <- !missing & (is.na(z) | !is.finite(z))
        if (any(invalid)) {
            stop(paste0("Invalid numeric input in ", nm, "; row(s): ", paste(which(invalid), 
                collapse = ", ")))
        }
        output[[nm]] <- z
    }
    nonnegative_columns <- intersect(c("age_at_diagnosis", "lymph_nodes_examined_positive", 
        "nottingham_prognostic_index", "tumor_size"), required)
    for (nm in nonnegative_columns) {
        if (any(output[[nm]] < 0, na.rm = TRUE)) {
            stop(paste0("Negative clinical value in ", nm))
        }
    }
    if ("age_at_diagnosis" %in% required) {
        if (any(output$age_at_diagnosis <= 0, na.rm = TRUE)) {
            stop("Age must be positive.")
        }
    }
    if ("lymph_nodes_examined_positive" %in% required) {
        x <- output$lymph_nodes_examined_positive
        if (any(abs(x - round(x)) > 1e-08, na.rm = TRUE)) {
            stop("Positive lymph node counts must be integers.")
        }
    }
    categorical_columns <- intersect(required, names(prep$categorical_levels))
    for (nm in categorical_columns) {
        x <- trimws(as.character(output[[nm]]))
        allowed <- prep$categorical_levels[[nm]]
        missing <- is.na(x) | x == ""
        if (nm == "er_status_measured_by_ihc" && "Positve" %in% allowed && !"Positive" %in% 
            allowed) {
            x[!is.na(x) & x == "Positive"] <- "Positve"
        }
        invalid <- !missing & !(x %in% allowed)
        if (any(invalid)) {
            stop(paste0("Invalid category in ", nm, ". Allowed values: ", paste(allowed, 
                collapse = ", ")))
        }
        output[[nm]] <- x
    }
    mutation_columns <- intersect(required, prep$mutation_cols)
    for (nm in mutation_columns) {
        x <- trimws(as.character(output[[nm]]))
        missing <- is.na(x) | toupper(x) %in% c("", "NA", "N/A", "NULL", "UNKNOWN", 
            "NAN", ".", "NOT AVAILABLE")
        x[missing] <- NA_character_
        invalid <- !missing & !(x %in% c("0", "1"))
        if (any(invalid)) {
            stop(paste0("Invalid mutation input in ", nm, ". Use 0, 1 or NA."))
        }
        output[[nm]] <- x
    }
    output <- output[, c("patient_id", required), drop = FALSE]
    return(output)
}

classify_prediction_risk_B <-
function (risk, resources, group = "B1", right = risk_right_B) 
{
    group <- match.arg(group, c("B1", "B2", "B3"))
    thresholds <- resources$thresholds
    stopifnot(is.data.frame(thresholds), all(c("Group", "Lower_threshold", "Upper_threshold") %in% 
        names(thresholds)))
    selected <- thresholds[thresholds$Group == group, , drop = FALSE]
    stopifnot(nrow(selected) == 1L, is.numeric(risk), all(is.finite(risk)), all(risk >= 
        0 & risk <= 1), is.finite(selected$Lower_threshold), is.finite(selected$Upper_threshold), 
        selected$Lower_threshold >= 0, selected$Upper_threshold <= 1, selected$Lower_threshold < 
            selected$Upper_threshold)
    result <- cut(risk, breaks = c(-Inf, selected$Lower_threshold, selected$Upper_threshold, 
        Inf), labels = c("Low risk", "Medium risk", "High risk"), right = right)
    return(as.character(result))
}

predict_validated_patients_B <-
function (new_data, resources, group = "B1") 
{
    group <- match.arg(group, c("B1", "B2", "B3"))
    validated_data <- validate_new_data_B(new_data, resources, group)
    result <- predict_new_patients_B(validated_data, resources, group)
    result$Risk_group <- classify_prediction_risk_B(result$predicted_risk_60, resources, 
        group)
    result$Risk_60_percent <- result$predicted_risk_60 * 100
    result$Survival_60_percent <- result$predicted_survival_60 * 100
    stopifnot(nrow(result) == nrow(validated_data), identical(as.character(result$patient_id), 
        validated_data$patient_id), !anyNA(result$Risk_group))
    return(result)
}

