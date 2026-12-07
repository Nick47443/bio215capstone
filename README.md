# BIO215 Capstone METABRIC prediction

`bio215capstone` applies the frozen Model A subtype classifiers and Model B
overall survival models used in the [BIO215 Shiny app](https://lorentinabio215.shinyapps.io/BIO215_Capstone/).
The package uses the saved model artifacts and preprocessing from the two
handover archives. The Model A bundles omit an unused training-ID field. The
fitted objects and preprocessing parameters are identical to the handover.
The package is intended for course and research use.

## Install

Use R 4.3 or later with glmnet 5.2 or later and XGBoost 3.2.1.1 or later.
Run the following from the folder containing the local source archive.

```r
install.packages(c("glmnet", "xgboost"), repos = "https://cloud.r-project.org")
install.packages("bio215capstone_0.1.0.tar.gz", repos = NULL, type = "source")
```

Install the tagged release from GitHub.

```r
install.packages("remotes", repos = "https://cloud.r-project.org")
remotes::install_github("Nick47443/bio215capstone", ref = "v0.1.0", upgrade = "never")
```

## Predict with a data frame

```r
library(bio215capstone)

a1 <- capstone_example("A1")
predict_subtype(a1, model = "A1")
head(predict_subtype(a1, model = "A1", type = "details"), 2)

b1 <- capstone_example("B1")
predict_survival(b1, model = "B1")                              # Months
predict_survival(b1, model = "B1", type = "risk")               # Probability
head(capstone_input_schema("B1"), 5)
```

`predict_subtype()` returns recorded-subtype labels as a character vector.
`predict_survival()` returns numeric median overall survival in months by
default. Use `type = "details"` to retrieve the full prediction table for each
task. The Shiny defaults are A3 and B1. Both functions preserve input row order.

| Model | Raw predictors | Required feature columns |
|:--|:--|--:|
| A1 | Clinical and raw mutation | 156 |
| A2 | Expression | 489 |
| A3 | Clinical, expression and raw mutation | 645 |
| B1 | Clinical and pathological | 23 |
| B2 | Expression and binary mutation | 662 |
| B3 | Clinical, expression and binary mutation | 685 |

Each model has a six-row synthetic example. `capstone_input_schema(model)`
gives every required column, its input type and categorical levels. Keep original
names and units. For CSV input, `check.names = FALSE` preserves the exact feature
names.

```r
new_data <- read.csv("my_input.csv", check.names = FALSE,
                     colClasses = "character", na.strings = c("", "NA", "NaN"))
predict_subtype(new_data, model = "A3")
```

Model A uses the saved glmnet class order `LumA`, `LumB`, `Her2`, `Basal`,
`claudin-low`, `Normal`. The highest probability wins and ties use this order.
Raw mutation records use literal `0` for absence, other observed records for
presence, and `NA` for missing. Clinical categories outside the saved levels
map to `Unknown`. Model B accepts mutation values `0`, `1`, or `NA`. Its
log-normal XGBoost AFT models return a median, its natural log, 60-month death
risk and survival probability, and a risk group based on the saved thresholds.
Run `?predict_subtype` and `?predict_survival` for details.

## Held-out performance

Metrics below were recomputed using the installed package and the supplied
METABRIC hold-out records. They match `test_metrics_overall.csv` in the Model A
handover and `final_metrics_B.csv` in the Model B handover. The two summary tables
are available under the installed package's `extdata/performance` directory.

| Model | Test rows | Macro-F1 | Accuracy | Log loss |
|:--|--:|--:|--:|--:|
| A1 | 379 | 0.4892 | 0.5620 | 1.1168 |
| A2 | 379 | 0.7275 | 0.7784 | 0.5341 |
| A3 | 379 | 0.7465 | 0.7942 | 0.5246 |

Model A reproduces recorded molecular subtype. The subtype labels draw on
expression and some clinical inputs include treatment and cohort information,
which limits interpretation for pre-diagnosis use.

| Model | Test rows | Harrell C-index | 60-month AUC | 60-month Brier | AFT NLL |
|:--|--:|--:|--:|--:|--:|
| B1 | 381 | 0.7114 | 0.7926 | 0.1428 | 3.5394 |
| B2 | 381 | 0.6302 | 0.6759 | 0.1637 | 3.6292 |
| B3 | 381 | 0.7129 | 0.7860 | 0.1502 | 3.5527 |

The Model B handover's paired bootstrap intervals for B3 versus B1 include zero
for all four metrics. The models were evaluated on a held-out split within
METABRIC. The cohort data are attributed to the METABRIC consortium and to
Raghad Alharbi's
[METABRIC data release](https://zenodo.org/records/4768794). The installed
examples are synthetic.

## Maintainer and license

The BIO215 Capstone team approved public distribution of this release. The
repository is maintained by `Nick47443`. Report issues through the
[GitHub issue tracker](https://github.com/Nick47443/bio215capstone/issues).
See the LICENSE file for the distribution notice.
