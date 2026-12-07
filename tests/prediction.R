library(bio215capstone)

for (model in c("A1", "A2", "A3", "B1", "B2", "B3")) {
  x <- capstone_example(model)
  schema <- capstone_input_schema(model)
  stopifnot(identical(names(x), schema$column), nrow(x) == 6L)
  y <- x[, rev(names(x)), drop = FALSE]
  single <- x[1L, , drop = FALSE]

  if (startsWith(model, "A")) {
    result <- predict_subtype(x, model, "details")
    probabilities <- as.matrix(result[, startsWith(names(result), "prob_")])
    stopifnot(
      identical(result$predicted_subtype, predict_subtype(x, model)),
      identical(result$predicted_subtype, predict_subtype(y, model)),
      identical(result$predicted_subtype[1L], predict_subtype(single, model)),
      all(abs(rowSums(probabilities) - 1) < 1e-10)
    )
  } else {
    result <- predict_survival(x, model, "details")
    stopifnot(
      identical(result$predicted_median_time, predict_survival(x, model)),
      identical(result$predicted_median_time, predict_survival(y, model)),
      isTRUE(all.equal(result$predicted_median_time[1L], predict_survival(single, model))),
      isTRUE(all.equal(result$predicted_risk_60, predict_survival(x, model, "risk"))),
      all(abs(result$predicted_risk_60 + result$predicted_survival_60 - 1) < 1e-10)
    )
  }

  stopifnot(identical(result$patient_id, x$patient_id))
  predict <- if (startsWith(model, "A")) predict_subtype else predict_survival
  stopifnot(
    inherits(try(predict(x[, -2L, drop = FALSE], model), silent = TRUE), "try-error"),
    inherits(try(predict(x[FALSE, , drop = FALSE], model), silent = TRUE), "try-error")
  )
}

a <- capstone_example("A3")
a$patient_id <- NULL
a_detail <- predict_subtype(a, type = "details")
stopifnot(identical(a_detail$model, rep("A3", nrow(a))),
          identical(a_detail$patient_id, paste0("row_", seq_len(nrow(a)))))
a[[2L]] <- NA_character_
stopifnot(inherits(try(predict_subtype(a), silent = TRUE), "try-error"))

b <- capstone_example("B1")
b$patient_id <- NULL
b_detail <- predict_survival(b, type = "details")
stopifnot(identical(b_detail$Model, rep("B1", nrow(b))),
          identical(b_detail$patient_id, paste0("Patient_", seq_len(nrow(b)))))
b$age_at_diagnosis[1L] <- "invalid"
stopifnot(inherits(try(predict_survival(b), silent = TRUE), "try-error"))
