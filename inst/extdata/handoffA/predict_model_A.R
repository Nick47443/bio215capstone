clean_metabric <-
function(x) {
  x <- trimws(as.character(x))
  x[x == ""] <- NA_character_
  x
}
numeric_metabric <-
function(x, column) {
  original <- clean_metabric(x)
  value <- suppressWarnings(as.numeric(original))
  
  invalid <- !is.na(original) & !is.finite(value)
  
  if (any(invalid)) {
    stop("数值字段存在无效记录：", column)
  }
  
  value
}
mutation_metabric <-
function(x) {
  original <- clean_metabric(x)
  value <- rep(NA_real_, length(original))
  observed <- !is.na(original)
  
  value[observed] <- as.numeric(original[observed] != "0")
  value
}
model_A_required_columns <-
function(bundle) {
  
  g <- bundle$group
  p <- bundle$preprocessor
  
  if (!(g %in% c("A1", "A2", "A3"))) {
    stop("未知模型组：", g)
  }
  
  clinical <- character(0)
  expression <- character(0)
  mutation <- character(0)
  
  if (g %in% c("A1", "A3")) {
    
    clinical <- c(
      p$numeric_cols,
      p$categorical_cols
    )
    
    mutation <- p$mutation_cols[
      vapply(
        p$mutation_cols,
        function(column) isTRUE(p$mutation[[column]]$keep),
        logical(1)
      )
    ]
  }
  
  if (g %in% c("A2", "A3")) {
    
    expression <- p$expression_cols[
      vapply(
        p$expression_cols,
        function(column) isTRUE(p$continuous[[column]]$keep),
        logical(1)
      )
    ]
  }
  
  unique(c(clinical, expression, mutation))
}
transform_model_A_input <-
function(bundle, new_data) {
  
  if (!is.data.frame(new_data) || nrow(new_data) < 1L) {
    stop("new_data 必须是至少一行的 data.frame。")
  }
  
  if (anyDuplicated(names(new_data))) {
    stop("输入存在重复列名。")
  }
  
  required <- model_A_required_columns(bundle)
  missing_columns <- setdiff(required, names(new_data))
  
  if (length(missing_columns) > 0L) {
    stop(
      "缺少输入列：",
      paste(missing_columns, collapse = ", "),
      "\n请使用对应模型的输入模板；缺失值填 NA，不要直接删除列。"
    )
  }
  
  p <- bundle$preprocessor
  g <- bundle$group
  n <- nrow(new_data)
  
  # 用列表逐列保存，最后合并为数值矩阵。
  columns <- list()
  
  add_continuous <- function(column) {
    
    rule <- p$continuous[[column]]
    
    if (!isTRUE(rule$keep)) {
      return(NULL)
    }
    
    value <- numeric_metabric(
      new_data[[column]],
      column
    )
    
    value[is.na(value)] <- rule$impute
    
    (value - rule$center) / rule$scale
  }
  
  if (g %in% c("A1", "A3")) {
    
    for (column in p$numeric_cols) {
      
      value <- add_continuous(column)
      
      if (!is.null(value)) {
        columns[[column]] <- value
      }
    }
    
    for (column in p$categorical_cols) {
      
      rule <- p$categorical[[column]]
      value <- clean_metabric(new_data[[column]])
      
      unseen <- !is.na(value) &
        !(value %in% rule$levels)
      
      if (any(unseen)) {
        warning(
          column,
          " 存在训练中未见的类别，按已保存规则映射到 Unknown。",
          call. = FALSE
        )
      }
      
      value[
        is.na(value) |
          !(value %in% rule$levels)
      ] <- "Unknown"
      
      for (level in rule$encoded_levels) {
        
        encoded_name <- paste0(column, "=", level)
        
        columns[[encoded_name]] <- as.numeric(
          value == level
        )
      }
    }
  }
  
  if (g %in% c("A2", "A3")) {
    
    for (column in p$expression_cols) {
      
      if (!isTRUE(p$continuous[[column]]$keep)) {
        next
      }
      
      columns[[column]] <- add_continuous(column)
    }
  }
  
  if (g %in% c("A1", "A3")) {
    
    for (column in p$mutation_cols) {
      
      rule <- p$mutation[[column]]
      
      if (!isTRUE(rule$keep)) {
        next
      }
      
      value <- mutation_metabric(new_data[[column]])
      value[is.na(value)] <- rule$impute
      
      columns[[column]] <- value
    }
  }
  
  if (length(columns) == 0L) {
    stop("没有生成有效输入特征。")
  }
  
  x <- do.call(cbind, columns)
  
  storage.mode(x) <- "double"
  
  if (
    nrow(x) != n ||
    anyDuplicated(colnames(x)) ||
    !setequal(colnames(x), bundle$feature_order)
  ) {
    stop("生成的特征与模型保存的特征不一致。")
  }
  
  # 输入CSV可以改变列顺序；
  # 进入模型前必须恢复训练时的特征顺序。
  x <- x[, bundle$feature_order, drop = FALSE]
  
  if (any(!is.finite(x))) {
    stop("转换后的输入存在非有限值。")
  }
  
  x
}
load_model_A <-
function(
    model_file = "handoff_A/A1_model_bundle.rds") {
  
  if (!requireNamespace("glmnet", quietly = TRUE)) {
    stop("请安装 glmnet 包。")
  }
  
  if (!file.exists(model_file)) {
    stop("找不到模型文件：", model_file)
  }
  
  bundle <- readRDS(model_file)
  
  needed <- c(
    "group", "model", "lambda",
    "preprocessor", "class_levels", "feature_order"
  )
  
  if (!all(needed %in% names(bundle))) {
    stop("模型文件格式不完整。")
  }
  
  bundle
}
predict_model_A <-
function(new_data, bundle) {
  
  if (!requireNamespace("glmnet", quietly = TRUE)) {
    stop("请安装 glmnet 包。")
  }
  
  x <- transform_model_A_input(bundle, new_data)
  
  probability_array <- stats::predict(
    bundle$model,
    newx = x,
    s = bundle$lambda,
    type = "response"
  )
  
  classes <- bundle$class_levels
  
  if (
    length(dim(probability_array)) != 3L ||
    dim(probability_array)[3L] != 1L ||
    !setequal(dimnames(probability_array)[[2L]], classes)
  ) {
    stop("模型返回的概率格式异常。")
  }
  
  # 显式保留单患者时的矩阵维度。
  probability <- matrix(
    probability_array[, , 1L, drop = FALSE],
    nrow = nrow(x),
    ncol = length(classes),
    dimnames = list(
      NULL,
      dimnames(probability_array)[[2L]]
    )
  )
  
  probability <- probability[
    , classes,
    drop = FALSE
  ]
  
  if (
    any(!is.finite(probability)) ||
    any(probability < 0 | probability > 1) ||
    any(abs(rowSums(probability) - 1) > 1e-6)
  ) {
    stop("预测概率检查失败。")
  }
  
  predicted <- classes[
    max.col(probability, ties.method = "first")
  ]
  
  # patient_id 只用于输出对齐，不进入模型。
  patient_ids <- if ("patient_id" %in% names(new_data)) {
    as.character(new_data$patient_id)
  } else {
    rep(NA_character_, nrow(new_data))
  }
  
  output <- data.frame(
    patient_id = patient_ids,
    predicted_subtype = predicted,
    stringsAsFactors = FALSE
  )
  
  probability_table <- as.data.frame(
    probability,
    check.names = FALSE
  )
  
  names(probability_table) <- paste0(
    "prob_",
    classes
  )
  
  cbind(output, probability_table)
}
