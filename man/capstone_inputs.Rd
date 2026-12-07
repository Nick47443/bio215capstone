\name{capstone_input_schema}
\alias{capstone_input_schema}
\alias{capstone_example}
\title{Inspect required predictors and load synthetic inputs}
\description{List the predictor columns for a model or load a small synthetic data frame for it.}
\usage{
capstone_input_schema(model = c("A3", "A1", "A2", "B1", "B2", "B3"))
capstone_example(model = c("A3", "A1", "A2", "B1", "B2", "B3"))
}
\arguments{
  \item{model}{A model identifier from \code{A1} through \code{A3}, or
    \code{B1} through \code{B3}.}
}
\value{
\code{capstone_input_schema()} returns a data frame with one row per input
column, including the optional ID, with its name, type, required flag and
allowed values where applicable. \code{capstone_example()} returns six
synthetic rows as a data frame with character columns, matching the raw CSV
interface. Numeric fields may also be supplied as numeric vectors.
}
\seealso{\code{\link{predict_subtype}}, \code{\link{predict_survival}}}
\examples{
head(capstone_input_schema("A1"))
dim(capstone_example("B3"))
}
