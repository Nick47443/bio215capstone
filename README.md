
# BIO215 Capstone METABRIC prediction

`bio215capstone` uses the same six fitted models and preprocessing as the
[BIO215 Shiny app](https://lorentinabio215.shinyapps.io/BIO215_Capstone/).
Give it a data frame with one sample per row. Model A returns a molecular
subtype label. Model B returns estimated median overall survival in months.
Both run offline after installation.

## Install

Start in a fresh R session. This installs the current default branch from
[GitHub](https://github.com/Nick47443/bio215capstone) and runs both Shiny
defaults on the included synthetic examples. The timeout applies only to
this R session.

``` r
options(timeout = max(600, getOption("timeout")))  # Large dependency downloads
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes", repos = "https://cloud.r-project.org")
}
remotes::install_github("Nick47443/bio215capstone", upgrade = "never")
library(bio215capstone)

a <- capstone_example("A3")
predict_subtype(a)
b <- capstone_example("B1")
predict_survival(b)
```

Each call returns six values, one per input row. The first synthetic row
(`SYNTH_01`) gives **LumB** with A3 and
**271.87 months** with B1.

The package requires R ≥ 4.3.0, glmnet ≥ 5.2 and xgboost ≥ 3.2.1.1.
For reproducibility, the tested combination was R 4.5.0, glmnet 5.2 and
xgboost 3.2.1.1. If an older dependency is already installed, update it
and restart R. When binaries are unavailable, building the model dependencies
from source requires a C++17 toolchain and GNU make.

## Predict with a data frame

Use the same model name for the example, input dictionary and prediction.
Every example has six synthetic rows. The first row is complete for every model.

| Model                 | Required raw predictors              | Columns |
|:----------------------|:-------------------------------------|--------:|
| A1                    | 23 clinical + 133 raw mutation       |     156 |
| A2                    | 489 expression                       |     489 |
| A3 (default subtype)  | A1 + A2                              |     645 |
| B1 (default survival) | 23 clinical and pathological         |      23 |
| B2                    | 489 expression + 173 binary mutation |     662 |
| B3                    | B1 + B2                              |     685 |

### One sample and a batch

``` r
a <- capstone_example("A3")
one <- predict_subtype(a[1, , drop = FALSE], type = "details")
one[c("patient_id", "predicted_subtype", "prob_LumB")]
#   patient_id predicted_subtype prob_LumB
# 1   SYNTH_01              LumB 0.5240026
one[["prob_claudin-low"]]
# [1] 0.001967507

b <- capstone_example("B1")
batch <- predict_survival(b, type = "details")
head(batch[c("patient_id", "predicted_median_time", "Risk_60_percent",
             "Risk_group")], 2)
#   patient_id predicted_median_time Risk_60_percent Risk_group
# 1   SYNTH_01              271.8692        6.539724   Low risk
# 2   SYNTH_02              196.3936       11.785533   Low risk
```

A selects the first maximum probability in the saved order `LumA`, `LumB`,
`Her2`, `Basal`, `claudin-low`, `Normal`. The six `prob_*` columns sum to one.

For B, `type = "risk"` gives the probability of death by 60 months and
`"survival"` gives its complement. Both are on a 0–1 scale. The detail table
also gives percentages on a 0–100 scale. Risk groups use each model’s stored,
unrounded cutoffs. The lower boundary belongs to low risk and the upper
boundary to medium risk. `"log_time"` is the natural log of median months.
See `?predict_subtype` and `?predict_survival` for every return field.

### Prepare a CSV

Use the installed template or export a copy for editing. The following
example needs no files from the training dataset.

``` r
path <- system.file("extdata", "examples", "A3.csv",
                    package = "bio215capstone", mustWork = TRUE)
x <- read.csv(path, check.names = FALSE, colClasses = "character",
              na.strings = c("", "NA", "NaN"))
stopifnot(identical(x, capstone_example("A3")), "hla-g" %in% names(x))
predict_subtype(x, model = "A3")
# [1] "LumB" "LumA" "LumA" "LumA" "LumA" "LumB"

schema <- capstone_input_schema("A3")
schema$allowed_values[[match("er_status", schema$column)]]
# [1] "Negative" "Positive" "Unknown"
setdiff(schema$column[schema$required], names(x))
# character(0)

out <- file.path(tempdir(), "my_input.csv")
write.csv(x, out, row.names = FALSE, na = "")
```

Print `out` to locate the temporary copy. Put your own filename in `path`
to predict on new rows. Keep `check.names = FALSE`
to preserve `hla-g` and read columns as character to retain leading zeros in
IDs and exact category labels. Use age in years, tumor size in millimeters,
positive lymph node counts, the Nottingham prognostic index and the original
expression z-scores. The fitted models apply their own transformations.

### Troubleshooting

- **Missing columns.** The `setdiff()` call above lists every absent predictor.
  Column order may vary. Remove duplicate names. Extra fields are ignored.
- **IDs.** Optional `patient_id` values must be unique and non-blank after
  trimming. Omit the column to generate `row_1`, … for A or `Patient_1`, … for B.
  IDs only identify rows. Both functions preserve row order.
- **Mutations.** A treats a literal `"0"` as absence and other observed
  annotations as presence. B requires binary `0` or `1`. Use `NA` for a
  missing measurement in either task.
- **Categories.** A warns and maps unseen levels to `Unknown`. B rejects
  unrecognized levels. For `er_status_measured_by_ihc`, B also accepts
  `Positive` for the stored spelling `Positve`. Check the correct model’s
  `allowed_values` before importing data. For example, A expects cohort
  `"1.0"` where B expects `"1"`.
- **Incomplete rows.** A rejects a batch if any required column is entirely
  `NA`. Row 6 in A2 and B2 has no molecular measurements. A2 rejects that
  row alone. B2 can produce an estimate despite extensive missingness,
  which limits interpretation.

## Held-out performance

These are internal test results on METABRIC, separate from the synthetic
examples. The tables use the full-precision summaries in
[extdata/performance](inst/extdata/performance), rounded here to four
decimal places. The estimates were checked by running the installed package
on the original held-out records. No individual cohort records are bundled.

### A · Recorded subtype

| Model | Test rows | Macro-F1 | Accuracy | Log loss |
|:------|----------:|---------:|---------:|---------:|
| A1    |       379 |   0.4892 |   0.5620 |   1.1168 |
| A2    |       379 |   0.7275 |   0.7784 |   0.5341 |
| A3    |       379 |   0.7465 |   0.7942 |   0.5246 |

Higher macro-F1 and accuracy are better. Macro-F1 weights each subtype
equally. Lower log loss rewards higher probability on the observed class.
A3 had the highest macro-F1. Two of the 381 held-out records had the label
`NC` and were excluded from this six-class task.

The recorded subtypes themselves draw on gene expression. Some clinical
fields describe treatment or cohort membership. These relationships limit
what the results tell us about prediction before diagnosis or treatment.

### B · Overall survival

| Model | Test rows | Harrell C-index | 60-month AUC | 60-month Brier | AFT NLL |
|:------|----------:|----------------:|-------------:|---------------:|--------:|
| B1    |       381 |          0.7114 |       0.7926 |         0.1428 |  3.5394 |
| B2    |       381 |          0.6302 |       0.6759 |         0.1637 |  3.6292 |
| B3    |       381 |          0.7129 |       0.7860 |         0.1502 |  3.5527 |

Higher concordance and time-dependent AUC indicate better ranking.
Lower Brier score and negative log-likelihood (NLL) indicate better
probability and distributional predictions, respectively. The evaluation
accounts for right censoring. AUC and Brier use inverse probability of
censoring weights at 60 months.

B3 had a slightly higher C-index than B1. B1 had a higher 60-month AUC and
lower Brier score and NLL. The Model B handover’s paired bootstrap analysis
(1,000 resamples) reported 95% intervals spanning zero for all four B3–B1
differences. These comparisons do not establish a clear overall winner.

### Data and reproducibility

The METABRIC consortium supplied the underlying cohort. We used Raghad
Alharbi’s [METABRIC data release](https://zenodo.org/records/4768794).
The models were evaluated within this cohort. Their performance on other
populations is unknown. Survival predictions are statistical estimates.
This software is for coursework and research only. Do not use it to make
clinical decisions.

The package includes the fitted multinomial glmnet classifiers and log-normal
XGBoost accelerated failure time models. The A bundles omit an unused
training-ID field. The fitted objects and preprocessing match the original
team handovers. The summaries come from `test_metrics_overall.csv` (A) and
`final_metrics_B.csv` (B). The B handover also lists an evaluation baseline,
which is outside the six deployed models.

To regenerate this page, install the matching package and run
`rmarkdown::render("README.Rmd")` from the repository root with rmarkdown,
knitr and Pandoc available. Rendering does not install packages.

### Reproduce the original release

For the original [v0.1.0 release](https://github.com/Nick47443/bio215capstone/releases/tag/v0.1.0),
use a fresh R session with `remotes` installed. Choose a separate library if
you want to keep the current version installed.

``` r
remotes::install_github("Nick47443/bio215capstone", ref = "v0.1.0", upgrade = "never")
```

If you already have the original source package produced by `R CMD build`,
run this from the directory containing that file. GitHub’s automatic source
archives have different names and contents.

``` r
install.packages(c("glmnet", "xgboost"), repos = "https://cloud.r-project.org")
install.packages("bio215capstone_0.1.0.tar.gz", repos = NULL, type = "source")
```

## Maintainer and license

The BIO215 Capstone team approved public distribution for assessment and
reproducibility. Rights remain with the respective holders. See the
[LICENSE](LICENSE) notice. Contact `Nick47443` through
[GitHub Issues](https://github.com/Nick47443/bio215capstone/issues).
Use synthetic examples when reporting problems.
