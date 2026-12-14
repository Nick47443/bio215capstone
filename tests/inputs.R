library(bio215capstone)

reject <- function(expr, ...) {
  err <- tryCatch({ force(expr); NULL }, error = identity)
  stopifnot(inherits(err, "error"))
  msg <- conditionMessage(err)
  stopifnot(nzchar(msg), nchar(msg) < 350L, !grepl("SYNTH_|private-value", msg))
  for (hint in c(...)) stopifnot(grepl(hint, msg, fixed = TRUE))
}

for (m in c("A3", "B3")) {
  f <- if (m == "A3") predict_subtype else predict_survival
  x <- capstone_example(m)
  expected <- f(x, m, "details")
  reject(f(data.frame(dummy = 1), m), m, as.character(ncol(x) - 1L),
         "age_at_diagnosis", "capstone_input_schema")
  reject(f(NULL, m), m, "data frame")
  reject(f(x[FALSE, ], m), m, "row")
  reject(f(x, "invalid"), "model")
  reject(f(x, m, "invalid"), "type")
  reject(f(x[setdiff(names(x), "hla-g")], m), m, "hla-g", "check.names")
  bad <- x
  names(bad)[3] <- names(bad)[2]
  reject(f(bad, m), m, "uplicate", names(bad)[2])
  for (id in c(NA, "", "  ", x$patient_id[1], paste0(" ", x$patient_id[1], " "))) {
    bad <- x
    bad$patient_id[2] <- id
    reject(f(bad, m), m, "patient_id")
  }
  for (val in c("private-value", "Inf", "-Inf")) {
    bad <- x
    bad$age_at_diagnosis[1] <- val
    reject(f(bad, m), m, "age_at_diagnosis", "finite")
    stopifnot(identical(bad$age_at_diagnosis[1], val))
  }
  # A data frame with extra class attributes must use ordinary column indexing.
  subclass <- x
  class(subclass) <- c("capstone_test_frame", "data.frame")
  "[.capstone_test_frame" <- function(...) stop("unexpected subclass dispatch")
  stopifnot(identical(f(subclass, m, "details"), expected),
            identical(f(x, m, "details"), expected), identical(x, capstone_example(m)))
}

a <- capstone_example("A1")
b <- capstone_example("B1")
bad <- a
bad$age_at_diagnosis <- NA_real_
reject(predict_subtype(bad, "A1"), "age_at_diagnosis", "entirely missing")
bad$age_at_diagnosis[1] <- 40
stopifnot(length(predict_subtype(bad, "A1")) == 6L)
a2 <- capstone_example("A2")
b2 <- capstone_example("B2")
stopifnot(all(is.na(a2[6, -1])), all(is.na(b2[6, -1])),
          is.finite(predict_survival(b2[6, ], "B2")))
reject(predict_subtype(a2[6, ], "A2"), "489", "entirely missing")

unseen <- unknown <- a
unseen$er_status[1] <- "private-value"
unknown$er_status[1] <- "Unknown"
warned <- FALSE
mapped <- withCallingHandlers(
  predict_subtype(unseen, "A1", "details"),
  warning = function(w) {
    msg <- conditionMessage(w)
    stopifnot(grepl("er_status", msg), grepl("Unknown", msg),
              !grepl("private-value", msg))
    warned <<- TRUE
    invokeRestart("muffleWarning")
  }
)
stopifnot(isTRUE(warned), identical(mapped, predict_subtype(unknown, "A1", "details")))

for (field in c("age_at_diagnosis", "tumor_size", "nottingham_prognostic_index",
                "lymph_nodes_examined_positive")) {
  bad <- b
  bad[[field]][1] <- -1
  reject(predict_survival(bad), "B1", field)
}
bad <- b
bad$tumor_size <- "private-value"
reject(predict_survival(bad), "tumor_size", "1, 2, 3", "others", "finite")
bad <- b
bad$age_at_diagnosis[1] <- 0
reject(predict_survival(bad), "age_at_diagnosis", "positive")
bad <- b
bad$lymph_nodes_examined_positive[1] <- 1.5
reject(predict_survival(bad), "lymph_nodes_examined_positive", "integer")
bad <- b
bad$er_status[1] <- "private-value"
reject(predict_survival(bad), "B1", "er_status", "capstone_input_schema")
alias <- canonical <- b
alias$er_status_measured_by_ihc[1] <- "Positive"
canonical$er_status_measured_by_ihc[1] <- "Positve"
stopifnot(identical(predict_survival(alias, type = "details"),
                    predict_survival(canonical, type = "details")))

# Compare the same annotation under A's raw and B's binary input contracts.
a_schema <- capstone_input_schema("A1")
field <- a_schema$column[a_schema$type == "mutation_raw"][1]
stopifnot(field %in% names(b2))
a_backend <- getFromNamespace("subtype_resources", "bio215capstone")("A1")
stopifnot(identical(a_backend$mutation_metabric(c("0", " 0 ", "0.0", "p.R1Q", NA)),
                    c(0, 0, 1, 1, NA_real_)))
a[[field]][1] <- "p.R1Q"
annotated <- predict_subtype(a, "A1", "details")
a[[field]][1] <- "1"
stopifnot(identical(annotated, predict_subtype(a, "A1", "details")))
for (val in c("p.R1Q", "2", "0.0")) {
  bad <- b2
  bad[[field]][1] <- val
  reject(predict_survival(bad, "B2"), "B2", field, "0", "1", "NA")
}
stopifnot(length(predict_survival(b2, "B2")) == 6L)
