# conformeR

Conformal clustering of gene differential expression.

`conformeR` is a wrapper around the [LEMUR](https://github.com/const-ae/lemur) R package that adds uncertainty quantification to LEMUR's neighborhood on predicted differential expression, using conformal prediction, and without altering the underlying model.

## Installation

`conformeR` is available from Bioconductor:

``` r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}
BiocManager::install("conformeR")
```

The development version can be installed from GitHub:

``` r
BiocManager::install("juslecl/conformeR")
```

## Usage

``` r
library(conformeR)
```

See `?conformeR` for the main entry point.

## Vignette

Open it with:

``` r
browseVignettes("conformeR")
```

or, from the R console:

``` r
vignette("conformeR")
```

## Paper

The package `conformeR` implements the conformal inference methods of
[Conformal Inference of a Cell Population with Data-Derived Labels](https://arxiv.org/abs/2612.33341)
for [lemur](https://bioconductor.org/packages/lemur).
