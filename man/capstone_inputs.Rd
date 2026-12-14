\name{capstone_input_schema}
\alias{capstone_input_schema}
\alias{capstone_example}
\title{Load synthetic examples and inspect raw input columns}
\description{
Use the installed examples as templates for one of six METABRIC models.
Both functions default to A3. Specify \code{"B1"} for the default survival model.
Neither function requires the original cohort or an internet connection.
}
\usage{
capstone_input_schema(model = c("A3", "A1", "A2", "B1", "B2", "B3"))
capstone_example(model = c("A3", "A1", "A2", "B1", "B2", "B3"))
}
\arguments{
  \item{model}{One model identifier. A1 uses 23 clinical and 133 raw mutation
    fields, A2 uses 489 expression fields, and A3 combines them (645 fields).
    B1 uses 23 clinical fields, B2 uses 489 expression and 173 binary mutation
    fields, and B3 combines them (685 fields). Counts exclude \code{patient_id}.}
}
\value{
\code{capstone_example()} returns a data frame of six synthetic rows with
character columns in schema order. Numeric inputs can also be supplied as
numbers. The rows illustrate the interface, including missing values. They
are not real patients or validation data.

\code{capstone_input_schema()} returns a data frame with one row per raw input
column, before any model-specific encoding or filtering.
\describe{
  \item{\code{column}}{Character. The original case-sensitive name.}
  \item{\code{type}}{Character. The value describes the raw input.
    \itemize{
      \item Sample ID uses \code{identifier}.
      \item Clinical fields use \code{clinical_numeric} or \code{categorical}.
      \item Gene expression uses \code{expression_numeric}.
      \item Mutation fields use \code{mutation_raw} for A and \code{mutation_binary} for B.
    }
  }
  \item{\code{required}}{Logical. All columns except \code{patient_id} must
    be present. Individual measurements may be missing.}
  \item{\code{allowed_values}}{List column. Character vectors give saved
    categorical levels or the two binary codes. Other entries are \code{NULL}.
    Missing values and the B input alias \code{"Positive"} for the stored
    \code{"Positve"} in \code{er_status_measured_by_ihc} are handled separately.}
}
}
\details{
Use the same model for the template, schema and prediction. Keep names such
as \code{hla-g} unchanged. Read IDs as character strings to preserve leading
zeros. A uses raw annotations, where a literal \code{"0"} means absence.
B accepts binary mutation codes \code{"0"} and \code{"1"}. Use \code{NA}
for missing values in either task. See the prediction functions for validation,
imputation and ID rules.

Row 1 is complete in every example. Row 6 has no observed molecular values
in A2 and B2. A rejects a batch with any required column entirely \code{NA}.
}
\seealso{\code{\link{predict_subtype}}, \code{\link{predict_survival}}}
\examples{
x <- capstone_example("B1")
schema <- capstone_input_schema("B1")
stopifnot(identical(names(x), schema$column))
schema$allowed_values[[match("er_status", schema$column)]]
setdiff(schema$column[schema$required], names(x))
predict_survival(x[1, , drop = FALSE])

path <- system.file("extdata", "examples", "A3.csv",
                    package = "bio215capstone", mustWork = TRUE)
a <- read.csv(path, check.names = FALSE, colClasses = "character",
              na.strings = c("", "NA", "NaN"))
stopifnot(identical(a, capstone_example()))
}
