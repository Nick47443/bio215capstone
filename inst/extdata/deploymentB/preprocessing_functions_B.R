clean_categorical <-
function(x) {
  
  x <- trimws(as.character(x))
  
  x[is.na(x) | x == ""] <- "Unknown"
  
  return(x)
}
encode_mutation <-
function(x) {
  
  x <- trimws(as.character(x))
  
  missing <- is.na(x) |
    toupper(x) %in% c(
      "", "NA", "N/A", "NULL",
      "UNKNOWN", "NAN", ".", "NOT AVAILABLE"
    )
  
  result <- rep(NA_integer_, length(x))
  
  result[!missing & x == "0"] <- 0L
  
  result[!missing & x != "0"] <- 1L
  
  return(result)
}
transform_numeric_median <-
function(data, medians) {
  
  result <- data[, names(medians), drop = FALSE]
  
  for (col in names(medians)) {
    
    result[[col]][is.na(result[[col]])] <-
      medians[[col]]
  }
  
  return(result)
}
transform_scaler <-
function(data, scaler) {
  
  result <- data[
    , scaler$keep_cols,
    drop = FALSE
  ]
  
  for (col in scaler$keep_cols) {
    
    result[[col]] <- (
      result[[col]] - scaler$means[[col]]
    ) / scaler$sds[[col]]
  }
  
  return(result)
}
transform_categorical <-
function(data, levels_list) {
  
  result <- list()
  
  for (col in names(levels_list)) {
    
    x <- clean_categorical(data[[col]])
    
    lv <- levels_list[[col]]
    
    # Handle unseen categories
    unseen <- !(x %in% lv)
    
    fallback <- if ("Unknown" %in% lv) {
      "Unknown"
    } else {
      lv[1]
    }
    
    x[unseen] <- fallback
    
    # Skip constant features
    if (length(lv) <= 1) {
      next
    }
    
    # Create k-1 dummy variables
    for (level in lv[-1]) {
      
      new_name <- paste(col, level, sep = "__")
      
      result[[new_name]] <- as.integer(x == level)
    }
  }
  
  output <- as.data.frame(
    result,
    check.names = FALSE,
    optional = TRUE
  )
  
  stopifnot(nrow(output) == nrow(data))
  
  return(output)
}
transform_mutation_binary <-
function(data, cols) {
  
  result <- data[, cols, drop = FALSE]
  
  result[] <- lapply(
    result,
    encode_mutation
  )
  
  return(result)
}
transform_mutation_filter <-
function(
    binary_data, filter) {
  
  result <- binary_data[
    , filter$keep_cols,
    drop = FALSE
  ]
  
  return(result)
}
transform_preprocessor_B <-
function(
    data, prep) {
  
  # 1. Numeric clinical features
  numeric_data <- transform_numeric_median(
    data,
    prep$numeric_medians
  )
  
  numeric_scaled <- transform_scaler(
    numeric_data,
    prep$numeric_scaler
  )
  
  # 2. Categorical clinical features
  categorical_encoded <- transform_categorical(
    data,
    prep$categorical_levels
  )
  
  # 3. Clinical matrix
  C <- as.matrix(cbind(
    numeric_scaled,
    categorical_encoded
  ))
  
  # 4. Expression matrix
  expression_data <- data[
    , prep$expression_cols,
    drop = FALSE
  ]
  
  E <- as.matrix(transform_scaler(
    expression_data,
    prep$expression_scaler
  ))
  
  # 5. Mutation matrix
  mutation_binary <- transform_mutation_binary(
    data,
    prep$mutation_cols
  )
  
  U <- as.matrix(transform_mutation_filter(
    mutation_binary,
    prep$mutation_filter
  ))
  
  # 6. Combine experimental groups
  return(list(
    B1 = C,
    B2 = cbind(E, U),
    B3 = cbind(C, E, U)
  ))
}
