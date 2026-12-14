library(bio215capstone)

# SYNTH_01 from the team's 2026-12-07 Shiny CSV downloads, cross-checked
# with R 4.5.0, glmnet 5.2 and xgboost 3.2.1.1. Refresh only from independent
# exports of the same synthetic inputs after an approved model change.
labels <- c(A1 = "claudin-low", A2 = "LumB", A3 = "LumB")
lum_a <- c(A1 = 0.0714667866832966, A2 = 0.183375091930889, A3 = 0.243610632386948)
months <- c(B1 = 271.869162536128, B2 = 111.065509300971, B3 = 241.59856048416)
classes <- c("LumA", "LumB", "Her2", "Basal", "claudin-low", "Normal")
near <- function(x, y) {
  is.numeric(x) && is.numeric(y) && length(x) == length(y) &&
    all(is.finite(x)) && all(abs(x - y) <= 1e-10)
}
same_rows <- function(x, y) {
  stopifnot(identical(names(x), names(y)), nrow(x) == nrow(y))
  for (nm in names(x)) {
    if (is.numeric(x[[nm]])) stopifnot(near(x[[nm]], y[[nm]]))
    else stopifnot(identical(x[[nm]], y[[nm]]))
  }
}

# Exercise the installed risk classifier with the actual, unrounded cut points.
backend <- getFromNamespace("survival_resources", "bio215capstone")()
cutoffs <- backend$resources$thresholds
sizes <- c(A1 = 156L, A2 = 489L, A3 = 645L, B1 = 23L, B2 = 662L, B3 = 685L)
stopifnot(identical(capstone_example(), capstone_example("A3")),
          identical(capstone_input_schema(), capstone_input_schema("A3")))

for (m in c("A3", "B1", "A1", "B3", "A2", "B2")) {
  is_a <- startsWith(m, "A")
  f <- if (is_a) predict_subtype else predict_survival
  x <- capstone_example(m)
  schema <- capstone_input_schema(m)
  clinical <- m %in% c("A1", "A3", "B1", "B3")
  molecular <- m %in% c("A2", "A3", "B2", "B3")
  stopifnot(identical(names(schema), c("column", "type", "required", "allowed_values")),
            is.logical(schema$required), sum(schema$required) == sizes[[m]],
            identical(schema$column[!schema$required], "patient_id"),
            identical(schema$type[!schema$required], "identifier"),
            !anyDuplicated(names(x)), identical(names(x), schema$column),
            identical(x$patient_id, sprintf("SYNTH_%02d", 1:6)),
            all(vapply(x, is.character, logical(1))),
            sum(schema$type == "clinical_numeric") == 4 * clinical,
            sum(schema$type == "categorical") == 19 * clinical,
            sum(schema$type == "expression_numeric") == 489 * molecular,
            sum(schema$type == "mutation_raw") == 133 * (is_a && clinical),
            sum(schema$type == "mutation_binary") == 173 * (!is_a && molecular),
            is.list(schema$allowed_values))
  for (j in which(schema$type %in% c("categorical", "mutation_binary"))) {
    levels_j <- schema$allowed_values[[j]]
    stopifnot(length(levels_j) > 0L, all(is.na(x[[j]]) | x[[j]] %in% levels_j))
    if (schema$type[j] == "mutation_binary") stopifnot(identical(levels_j, c("0", "1")))
  }

  d <- f(x, m, "details")
  y <- f(x, m)
  stopifnot(identical(x, capstone_example(m)), identical(d$patient_id, x$patient_id),
            is.data.frame(d), nrow(d) == 6L, is.null(dim(y)), length(y) == 6L)
  if (m %in% c("A3", "B1")) stopifnot(identical(y, f(x)))
  if (is_a) {
    probs <- paste0("prob_", classes)
    p <- as.matrix(d[probs])
    stopifnot(identical(names(d), c("patient_id", "predicted_subtype", probs, "model")),
              identical(d$model, rep(m, 6L)), is.character(y),
              identical(y, d$predicted_subtype), all(is.finite(p)), all(p >= 0 & p <= 1),
              near(rowSums(p), rep(1, 6L)),
              identical(unname(y), classes[max.col(p, ties.method = "first")]),
              y[1] == labels[[m]], near(p[1, "prob_LumA"], lum_a[[m]]))
  } else {
    stopifnot(identical(names(d), c("patient_id", "Model", "predicted_log_time",
              "predicted_median_time", "predicted_risk_60", "predicted_survival_60",
              "Risk_group", "Risk_60_percent", "Survival_60_percent")))
    r <- f(x, m, "risk")
    s <- f(x, m, "survival")
    lt <- f(x, m, "log_time")
    lo <- cutoffs$Lower_threshold[cutoffs$Group == m]
    hi <- cutoffs$Upper_threshold[cutoffs$Group == m]
    groups <- c("Low risk", "Medium risk", "High risk")
    probe <- c(lo, lo, lo, hi, hi, hi) + rep(c(-1e-12, 0, 1e-12), 2)
    assigned <- backend$classify_prediction_risk_B(probe, backend$resources, m)
    stopifnot(identical(d$Model, rep(m, 6L)), all(y > 0), near(y[1], months[[m]]),
              near(y, d$predicted_median_time), near(lt, d$predicted_log_time),
              near(log(y), lt), near(r, d$predicted_risk_60), near(s, d$predicted_survival_60),
              all(r >= 0 & r <= 1), all(s >= 0 & s <= 1), near(r + s, rep(1, 6L)),
              near(100 * r, d$Risk_60_percent), near(100 * s, d$Survival_60_percent),
              identical(d$Risk_group, groups[1L + (r > lo) + (r > hi)]),
              identical(assigned, groups[c(1, 1, 2, 2, 2, 3)]))
  }

  same_rows(d[1, , drop = FALSE], f(x[1, , drop = FALSE], m, "details"))
  changed <- x[6:1, rev(names(x)), drop = FALSE]
  changed$irrelevant <- 1:6
  same_rows(d[6:1, ], f(changed, m, "details"))
  changed <- x
  changed$patient_id <- NULL
  expected <- d
  expected$patient_id <- paste0(if (is_a) "row_" else "Patient_", 1:6)
  same_rows(expected, f(changed, m, "details"))

  path <- tempfile(fileext = ".csv")
  expected$patient_id <- sprintf("%04d", 1:6)
  x$patient_id <- paste0(" ", expected$patient_id, " ")
  write.csv(x, path, row.names = FALSE, na = "")
  from_csv <- read.csv(path, colClasses = "character", check.names = FALSE,
                       na.strings = c("", "NA", "NaN"))
  unlink(path)
  stopifnot(identical(x, from_csv), !molecular || "hla-g" %in% names(from_csv))
  same_rows(expected, f(from_csv, m, "details"))
  stopifnot(identical(x, from_csv))
  if (m == "A3") first <- d
}
same_rows(first, predict_subtype(capstone_example(), type = "details"))
