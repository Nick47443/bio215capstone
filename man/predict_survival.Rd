\name{predict_survival}
\alias{predict_survival}
\title{Predict overall survival with the METABRIC AFT models}
\description{Apply a frozen XGBoost accelerated failure time model to raw METABRIC-format features.}
\usage{
predict_survival(new_data, model = c("B1", "B2", "B3"),
                 type = c("median", "risk", "survival", "log_time", "details"))
}
\arguments{
  \item{new_data}{A non-empty data frame, one row per sample. Use
    \code{capstone_input_schema(model)} for required columns and category
    levels. Use original column names and study units.}
  \item{model}{\code{"B1"} for clinical and pathological, \code{"B2"} for
    expression and mutation, or \code{"B3"} for all three domains.}
  \item{type}{The output requested.}
}
\details{
Numeric values can be supplied as numbers or numeric strings. Mutation
values use \code{0}, \code{1}, or \code{NA}. The saved preprocessing
applies clinical median imputation, scaling, category encoding and mutation
filtering. Missing molecular values reach XGBoost as missing. The validator
requires recognized categories. If supplied, \code{patient_id} must be
non-empty and unique after trimming. Otherwise IDs are generated as
\code{Patient_1}, \code{Patient_2}, and so on.
}
\value{
A numeric vector in input row order for \code{"median"} (median survival
time in months), \code{"log_time"} (natural log of that time), \code{"risk"}
(death risk by month 60), or \code{"survival"} (month-60 survival probability).
For \code{"details"}, a data frame with IDs, model, all four measures,
\code{Risk_group}, \code{Risk_60_percent}, and \code{Survival_60_percent}.
The risk group uses saved model-specific thresholds. The lower and upper
thresholds belong to the low- and medium-risk intervals, respectively.
}
\seealso{\code{\link{capstone_input_schema}}, \code{\link{predict_subtype}}}
\examples{
patients <- capstone_example("B1")
predict_survival(patients)
predict_survival(patients[1, , drop = FALSE], type = "details")
}
