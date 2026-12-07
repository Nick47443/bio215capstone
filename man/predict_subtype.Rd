\name{predict_subtype}
\alias{predict_subtype}
\title{Predict the recorded METABRIC molecular subtype}
\description{Apply a frozen multinomial glmnet classifier to raw METABRIC-format features.}
\usage{
predict_subtype(new_data, model = c("A3", "A1", "A2"),
                type = c("class", "details"))
}
\arguments{
  \item{new_data}{A non-empty data frame, one row per sample. Keep original
    column names. Use \code{capstone_input_schema(model)} for required columns
    and \code{NA} for missing measurements. At least one value per required
    column must be observed in the batch.}
  \item{model}{\code{"A1"} for clinical and mutation, \code{"A2"} for expression,
    or \code{"A3"} for clinical, expression, and mutation.}
  \item{type}{\code{"class"} or \code{"details"}.}
}
\details{
Supply numeric values or their character representations in the original units.
The saved preprocessing imputes and scales continuous values, and maps missing
or unseen clinical categories to \code{Unknown}. For raw mutation annotations
a literal \code{0} is absence, other non-missing records indicate presence, and
missing records use the saved imputation. If supplied, \code{patient_id} must be non-empty and unique after trimming.
Otherwise IDs are generated as \code{row_1}, \code{row_2}, and so on.
}
\value{
For \code{"class"}, a character vector in input row order. Classes in saved
tie-breaking order are \code{LumA}, \code{LumB}, \code{Her2}, \code{Basal},
\code{claudin-low}, and \code{Normal}. For \code{"details"}, a data frame
with \code{patient_id}, \code{predicted_subtype}, six \code{prob_} columns, and the model identifier.
}
\seealso{\code{\link{capstone_input_schema}}, \code{\link{predict_survival}}}
\examples{
patients <- capstone_example("A1")
predict_subtype(patients, model = "A1")
predict_subtype(patients[1, , drop = FALSE], model = "A1", type = "details")
}
