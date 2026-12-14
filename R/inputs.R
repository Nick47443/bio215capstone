capstone_example <- function(model = c("A3", "A1", "A2", "B1", "B2", "B3")) {
  model <- check_choice(match.arg(model), "model")
  path <- capstone_asset("examples", paste0(model, ".csv"))
  utils::read.csv(path, check.names = FALSE, na.strings = c("", "NA"),
                  colClasses = "character", row.names = NULL)
}

capstone_input_schema <- function(model = c("A3", "A1", "A2", "B1", "B2", "B3")) {
  model <- check_choice(match.arg(model), "model")
  is_subtype <- startsWith(model, "A")
  if (is_subtype) {
    backend <- subtype_resources(model)
    bundle <- backend[[model]]
    required <- backend$model_A_required_columns(bundle)
    prep <- bundle$preprocessor
    numeric <- prep$numeric_cols
    categories <- lapply(prep$categorical, function(rule) rule$levels)
  } else {
    backend <- survival_resources()
    required <- backend$required_input_columns_B(backend$resources, model)
    prep <- backend$resources$preprocessor
    numeric <- names(prep$numeric_medians)
    categories <- prep$categorical_levels
  }

  column <- c("patient_id", required)
  type <- rep("identifier", length(column))
  type[column %in% numeric] <- "clinical_numeric"
  type[column %in% names(categories)] <- "categorical"
  type[column %in% prep$expression_cols] <- "expression_numeric"
  type[column %in% prep$mutation_cols] <- if (is_subtype) "mutation_raw" else "mutation_binary"

  allowed <- unname(categories[column])
  allowed[type == "mutation_binary"] <- rep(list(c("0", "1")), sum(type == "mutation_binary"))
  data.frame(column = column, type = type, required = column != "patient_id",
             allowed_values = I(allowed), stringsAsFactors = FALSE)
}
