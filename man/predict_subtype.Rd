\name{predict_subtype}
\alias{predict_subtype}
\title{Predict the recorded METABRIC molecular subtype}
\description{
Apply a fitted multinomial glmnet classifier using the same stored
preprocessing, feature order and penalty as the BIO215 Shiny app.
}
\usage{
predict_subtype(new_data, model = c("A3", "A1", "A2"),
                type = c("class", "details"))
}
\arguments{
  \item{new_data}{A non-empty data frame with one sample per row.
    Use unique names matching \code{\link{capstone_input_schema}(model)}.
    Supply all required columns in any order. Extra fields are
    ignored. The optional \code{patient_id} identifies rows.}
  \item{model}{One of \code{"A3"} (default, all 645 predictors),
    \code{"A1"} (23 clinical and 133 raw mutation fields) or
    \code{"A2"} (489 gene expression fields).}
  \item{type}{\code{"class"} (default) returns labels.
    \code{"details"} also returns IDs, probabilities and model name.}
}
\details{
Supply finite numbers or numeric strings in the original METABRIC units,
including age in years, tumor size in millimeters, positive lymph node
counts, the Nottingham prognostic index and expression z-scores.
Use the original categorical strings, including decimal suffixes such as
\code{"1.0"} for cohort. The stored encoder maps missing categories to
\code{"Unknown"} and warns when mapping an unseen value to that level.

For a raw mutation field, the trimmed string \code{"0"} means absence.
Any other observed annotation, including \code{"0.0"}, means presence.
Use actual \code{NA} for missing data. The preprocessor treats blank
strings as missing after trimming. The batch check for entirely missing
columns runs before this transformation. The saved rules impute missing
continuous and mutation measurements and scale continuous features.

Each required column needs at least one non-\code{NA} value in the batch.
For a single sample, supply every required measurement. The first row
of \code{\link{capstone_example}()} is complete for every model.
Read CSVs with \code{check.names = FALSE} and character columns to preserve
\code{hla-g}, category formatting and leading zeros in IDs.

IDs are trimmed, must be unique and non-blank, and cannot be missing.
Omitting the column generates \code{row_1}, \code{row_2}, and so on.
IDs never enter the classifier.
}
\value{
Results follow input row order. For \code{"class"}, a character vector of
length \code{nrow(new_data)}. The label with the highest probability wins.
For ties, choose the first class in the stored order of \code{LumA},
\code{LumB}, \code{Her2}, \code{Basal}, \code{claudin-low} and \code{Normal}.

For \code{"details"}, a data frame with one row per sample.
\describe{
  \item{\code{patient_id}}{Character ID after trimming or generation.}
  \item{\code{predicted_subtype}}{Character label returned by \code{"class"}.}
  \item{Class probabilities}{Six numeric columns in [0, 1] sum to one per
    row. The column names are \code{prob_LumA}, \code{prob_LumB},
    \code{prob_Her2}, \code{prob_Basal}, \code{prob_claudin-low} and
    \code{prob_Normal}. Use double brackets for the hyphenated name.}
  \item{\code{model}}{Character model identifier, A1, A2 or A3.}
}
}
\seealso{\code{\link{capstone_example}}, \code{\link{capstone_input_schema}},
  \code{\link{predict_survival}}}
\examples{
a <- capstone_example("A3")
predict_subtype(a)
one <- predict_subtype(a[1, , drop = FALSE], type = "details")
one[c("patient_id", "predicted_subtype", "model")]
one[["prob_claudin-low"]]
predict_subtype(capstone_example("A1"), model = "A1")
}
