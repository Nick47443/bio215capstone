\name{predict_survival}
\alias{predict_survival}
\title{Estimate median overall survival and 60-month outcomes}
\description{
Apply a fitted log-normal XGBoost accelerated failure time (AFT) model.
These are statistical estimates for course and research use.
}
\usage{
predict_survival(new_data, model = c("B1", "B2", "B3"),
                 type = c("median", "risk", "survival",
                          "log_time", "details"))
}
\arguments{
  \item{new_data}{A non-empty data frame with one sample per row.
    Use unique names matching \code{\link{capstone_input_schema}(model)}.
    Supply all required columns in any order. Extra fields are
    ignored. The optional \code{patient_id} identifies rows.}
  \item{model}{One of \code{"B1"} (default, 23 clinical and pathological
    predictors), \code{"B2"} (489 expression and 173 binary mutation
    predictors) or \code{"B3"} (all 685 predictors).}
  \item{type}{\code{"median"} (default) for median survival in months,
    \code{"risk"} for probability of death by month 60, \code{"survival"}
    for probability of surviving beyond month 60, \code{"log_time"} for
    the natural logarithm of the median in months, or \code{"details"}
    for all estimates, IDs, model, percentages and risk group.}
}
\details{
Supply finite numbers or numeric strings in the original METABRIC units.
Age at diagnosis in years must be positive. Tumor size in millimeters and
the Nottingham prognostic index must be non-negative. Positive node counts must be
non-negative integers. Use the original expression z-scores. Use the
listed categories. For \code{er_status_measured_by_ihc} only,
\code{"Positive"} also maps to the stored level \code{"Positve"}.
Other unrecognized non-blank categories are rejected.

Use \code{0} or \code{1} for mutation absence or presence. Raw mutation
annotations accepted by Model A are invalid here. Use \code{NA} for missing
measurements. After trimming, the validator treats blanks as missing.
Numeric and mutation fields also recognize the strings \code{"NA"},
\code{"N/A"} and \code{"NULL"} without regard to case. Mutation fields
additionally recognize \code{"UNKNOWN"}, \code{"NAN"}, \code{"."} and
\code{"NOT AVAILABLE"}. The stored preprocessing uses clinical medians, scaling and
categorical indicators. Missing categories use \code{"Unknown"} when
available, otherwise the reference level. Expression and retained mutation
values can reach the model as missing. Extensive missingness limits
interpretation, even when a prediction is returned.

IDs must be present and unique after trimming if the column is supplied.
Blank or missing IDs are invalid. Omit the column to generate
\code{Patient_1}, \code{Patient_2}, and so on. Preserve leading zeros by
reading CSVs as character data with \code{check.names = FALSE}.
}
\value{
Results follow input row order. Each type except \code{"details"} returns
a numeric vector of length \code{nrow(new_data)}. The \code{"details"}
data frame has one row per sample with the following columns.
\describe{
  \item{\code{patient_id}, \code{Model}}{Character ID and model name (B1, B2 or B3).}
  \item{\code{predicted_log_time}}{Natural log of median months (\code{"log_time"}).}
  \item{\code{predicted_median_time}}{Positive median months (\code{"median"}).}
  \item{\code{predicted_risk_60}, \code{predicted_survival_60}}{Complementary
    death and survival probabilities in [0, 1] at 60 months
    (\code{"risk"} and \code{"survival"}).}
  \item{\code{Risk_group}}{Character. Using unrounded, model-specific death
    risk cutoffs, \code{"Low risk"} is at or below the lower cutoff,
    \code{"Medium risk"} is above the lower cutoff through the upper cutoff
    inclusive, and \code{"High risk"} is above the upper cutoff.}
  \item{\code{Risk_60_percent}, \code{Survival_60_percent}}{The two
    probabilities multiplied by 100, in [0, 100].}
}
}
\seealso{\code{\link{capstone_example}}, \code{\link{capstone_input_schema}},
  \code{\link{predict_subtype}}}
\examples{
b <- capstone_example("B1")
predict_survival(b)
one <- b[1, , drop = FALSE]
predict_survival(one, type = "details")
risk <- predict_survival(b, type = "risk")
survival <- predict_survival(b, type = "survival")
stopifnot(all(abs(risk + survival - 1) < 1e-10))
exp(predict_survival(one, type = "log_time"))
}
