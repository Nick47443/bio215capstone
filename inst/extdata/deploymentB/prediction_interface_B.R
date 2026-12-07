load_prediction_resources_B <-
function(
        deployment_dir = "deployment_B") {
    
    groups <- c("B1", "B2", "B3")
    
    required_files <- c(
        paste0("model_", groups, "_final.json"),
        "preprocessor_B.rds",
        "feature_names_B.rds",
        "aft_scales_B.rds",
        "risk_thresholds_B.rds",
        "preprocessing_functions_B.R",
        "prediction_functions_B.R"
    )
    
    paths <- file.path(
        deployment_dir,
        required_files
    )
    
    stopifnot(
        all(file.exists(paths)),
        all(file.info(paths)$size > 0),
        requireNamespace(
            "xgboost",
            quietly = TRUE
        )
    )
    
    env <- new.env(
        parent = baseenv()
    )
    
    env$xgb.DMatrix <- xgboost::xgb.DMatrix
    env$predict <- stats::predict
    env$pnorm <- stats::pnorm
    env$setNames <- stats::setNames
    
    sys.source(
        file.path(
            deployment_dir,
            "preprocessing_functions_B.R"
        ),
        envir = env
    )
    
    sys.source(
        file.path(
            deployment_dir,
            "prediction_functions_B.R"
        ),
        envir = env
    )
    
    required_functions <- c(
        "clean_categorical",
        "encode_mutation",
        "transform_numeric_median",
        "transform_scaler",
        "transform_categorical",
        "transform_mutation_binary",
        "transform_mutation_filter",
        "transform_preprocessor_B",
        "predict_survival_B"
    )
    
    stopifnot(
        all(
            vapply(
                required_functions,
                function(nm) {
                    exists(
                        nm,
                        envir = env,
                        mode = "function",
                        inherits = FALSE
                    )
                },
                logical(1)
            )
        )
    )
    
    models <- stats::setNames(
        lapply(
            groups,
            function(g) {
                
                xgboost::xgb.load(
                    file.path(
                        deployment_dir,
                        paste0(
                            "model_",
                            g,
                            "_final.json"
                        )
                    )
                )
                
            }
        ),
        groups
    )
    
    prep <- readRDS(
        file.path(
            deployment_dir,
            "preprocessor_B.rds"
        )
    )
    
    features <- readRDS(
        file.path(
            deployment_dir,
            "feature_names_B.rds"
        )
    )
    
    scales <- readRDS(
        file.path(
            deployment_dir,
            "aft_scales_B.rds"
        )
    )
    
    thresholds <- readRDS(
        file.path(
            deployment_dir,
            "risk_thresholds_B.rds"
        )
    )
    
    stopifnot(
        all(
            lengths(features[groups]) ==
                c(55, 622, 677)
        ),
        all(groups %in% names(scales)),
        all(is.finite(scales[groups])),
        all(scales[groups] > 0)
    )
    
    return(
        list(
            models = models,
            preprocessor = prep,
            features = features,
            scales = scales,
            thresholds = thresholds,
            env = env
        )
    )
    
}
required_input_columns_B <-
function(
        resources,
        group = "B1") {
    
    group <- match.arg(
        group,
        c("B1", "B2", "B3")
    )
    
    prep <- resources$preprocessor
    
    clinical_columns <- c(
        names(prep$numeric_medians),
        names(prep$categorical_levels)
    )
    
    molecular_columns <- c(
        prep$expression_cols,
        prep$mutation_cols
    )
    
    columns <- switch(
        group,
        B1 = clinical_columns,
        B2 = molecular_columns,
        B3 = c(
            clinical_columns,
            molecular_columns
        )
    )
    
    stopifnot(
        !anyDuplicated(columns)
    )
    
    return(columns)
    
}
prepare_prediction_matrix_B <-
function(
        new_data,
        resources,
        group = "B1") {
    
    group <- match.arg(
        group,
        c("B1", "B2", "B3")
    )
    
    if (!is.data.frame(new_data)) {
        
        stop(
            "new_data must be a data frame."
        )
        
    }
    
    if (nrow(new_data) < 1L) {
        
        stop(
            "No patient records were provided."
        )
        
    }
    
    if (anyDuplicated(names(new_data))) {
        
        stop(
            "Duplicate input column names."
        )
        
    }
    
    prep <- resources$preprocessor
    
    env <- resources$env
    
    required_columns <-
        required_input_columns_B(
            resources,
            group
        )
    
    missing_columns <- setdiff(
        required_columns,
        names(new_data)
    )
    
    if (length(missing_columns) > 0) {
        
        stop(
            paste0(
                "Missing required input columns: ",
                paste(
                    missing_columns,
                    collapse = ", "
                )
            )
        )
        
    }
    
    # Clinical features
    
    if (group %in% c("B1", "B3")) {
        
        numeric_data <-
            env$transform_numeric_median(
                new_data,
                prep$numeric_medians
            )
        
        numeric_scaled <-
            env$transform_scaler(
                numeric_data,
                prep$numeric_scaler
            )
        
        categorical_encoded <-
            env$transform_categorical(
                new_data,
                prep$categorical_levels
            )
        
        C <- as.matrix(
            cbind(
                numeric_scaled,
                categorical_encoded
            )
        )
        
    }
    
    # Molecular features
    
    if (group %in% c("B2", "B3")) {
        
        expression_data <- new_data[
            ,
            prep$expression_cols,
            drop = FALSE
        ]
        
        E <- as.matrix(
            env$transform_scaler(
                expression_data,
                prep$expression_scaler
            )
        )
        
        mutation_binary <-
            env$transform_mutation_binary(
                new_data,
                prep$mutation_cols
            )
        
        U <- as.matrix(
            env$transform_mutation_filter(
                mutation_binary,
                prep$mutation_filter
            )
        )
        
    }
    
    X <- switch(
        group,
        B1 = C,
        B2 = cbind(E, U),
        B3 = cbind(C, E, U)
    )
    
    expected_features <-
        resources$features[[group]]
    
    stopifnot(
        is.matrix(X),
        is.numeric(X),
        nrow(X) == nrow(new_data),
        ncol(X) == length(expected_features),
        identical(
            colnames(X),
            expected_features
        ),
        !any(is.infinite(X)),
        !any(is.nan(X))
    )
    
    return(X)
    
}
predict_new_patients_B <-
function(
        new_data,
        resources,
        group = "B1") {
    
    group <- match.arg(
        group,
        c("B1", "B2", "B3")
    )
    
    X <- prepare_prediction_matrix_B(
        new_data = new_data,
        resources = resources,
        group = group
    )
    
    predictions <-
        resources$env$predict_survival_B(
            model = resources$models[[group]],
            X = X,
            aft_scale = resources$scales[[group]],
            horizon = 60
        )
    
    if ("patient_id" %in% names(new_data)) {
        
        patient_id <- as.character(
            new_data$patient_id
        )
        
    } else {
        
        patient_id <- paste0(
            "Patient_",
            seq_len(nrow(new_data))
        )
        
    }
    
    stopifnot(
        nrow(predictions) == nrow(new_data),
        all(
            is.finite(
                as.matrix(predictions)
            )
        ),
        all(
            predictions$predicted_median_time > 0
        ),
        all(
            predictions$predicted_risk_60 >= 0 &
                predictions$predicted_risk_60 <= 1
        ),
        all(
            predictions$predicted_survival_60 >= 0 &
                predictions$predicted_survival_60 <= 1
        ),
        all(
            abs(
                predictions$predicted_risk_60 +
                    predictions$predicted_survival_60 -
                    1
            ) < 1e-10
        )
    )
    
    output <- data.frame(
        patient_id = patient_id,
        Model = group,
        predictions,
        stringsAsFactors = FALSE
    )
    
    return(output)
    
}
