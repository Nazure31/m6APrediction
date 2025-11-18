# m6APrediction

Tools for encoding DNA sequences and predicting m6A RNA modification sites\
using a pre-trained machine learning model (random forest).

This package was developed as part of the BIO215 practicals. It provides functions to:

-   Encode DNA k-mer sequences into position-wise categorical features.
-   Predict m6A status for **multiple** candidate sites.
-   Predict m6A status for a **single** candidate site.

------------------------------------------------------------------------

## Installation

You can install the package directly from GitHub using **devtools**

``` r
# install.packages("devtools")  # if not installed
devtools::install_github("Nazure31/m6APrediction")

library(m6APrediction)
```

Alternatively, you can use **remotes**:

``` r
# install.packages("remotes")  # if not installed
remotes::install_github("Nazure31/m6APrediction")

library(m6APrediction)
```

If you are not using GitHub, you can also install from a local `m6APrediction_1.0.0.tar.gz` file:

``` r
install.packages("m6APrediction_1.0.0.tar.gz", repos = NULL, type = "source")
library(m6APrediction)
```

------------------------------------------------------------------------

## Main functions

The package exports the following main functions:

-   `dna_encoding()`\
    Encode DNA strings (e.g. 5-mer sequences) into position-wise factors that can be used as input features for machine learning models.

-   `prediction_multiple()`\
    Predict m6A status for **multiple** candidate sites given a feature data.frame and a pre-trained model.

-   `prediction_single()`\
    Predict m6A status for a **single** candidate site by providing its features as individual arguments.

The pre-trained random forest model and an example feature table are included in the package under `inst/extdata` and can be accessed via `system.file()`.

------------------------------------------------------------------------

## Minimal example: batch prediction (`prediction_multiple()`)

``` r
library(m6APrediction)

# Load the pre-trained model
rf_fit <- readRDS(
  system.file("extdata", "rf_fit.rds", package = "m6APrediction")
)

# Load example input features
input_df <- read.csv(
  system.file("extdata", "m6A_input_example.csv", package = "m6APrediction")
)

# Run batch prediction on multiple candidate sites
res <- prediction_multiple(
  ml_fit = rf_fit,
  feature_df = input_df,
  positive_threshold = 0.5
)

# Inspect the first few predicted sites
head(res[, c("predicted_m6A_prob", "predicted_m6A_status")])
```

------------------------------------------------------------------------

## Minimal example: single-site prediction (`prediction_single()`)

``` r
library(m6APrediction)

# Load the pre-trained model
rf_fit <- readRDS(
  system.file("extdata", "rf_fit.rds", package = "m6APrediction")
)

# Load example input features
input_df <- read.csv(
  system.file("extdata", "m6A_input_example.csv", package = "m6APrediction")
)

# Use the first row of the example data as a single candidate site
one <- input_df[1, ]

pred_single <- prediction_single(
  ml_fit = rf_fit,
  gc_content = one$gc_content,
  RNA_type = as.character(one$RNA_type),
  RNA_region = as.character(one$RNA_region),
  exon_length = one$exon_length,
  distance_to_junction = one$distance_to_junction,
  evolutionary_conservation = one$evolutionary_conservation,
  DNA_5mer = as.character(one$DNA_5mer),
  positive_threshold = 0.5
)

pred_single
```

------------------------------------------------------------------------

## DNA encoding helper (`dna_encoding()`)

The helper function `dna_encoding()` converts DNA strings into position-wise factors that can be directly used as model features.

``` r
library(m6APrediction)

example_seqs <- c("ATCGA", "GGGTT")
encoded <- dna_encoding(example_seqs)
head(encoded)
```

------------------------------------------------------------------------

## Model performance (ROC and PRC curves)

![](figures/ROC.png)

![](figures/PRC.png)
