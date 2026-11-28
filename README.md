# agreement1D

**agreement1D** is an R package under active development for computing pairwise agreement and co-movement measures between numeric vectors/columns, backed by C++ (`Rcpp`), 64-bit bitsets, and OpenMP multithreading.

> **Status:** Early development (`0.0.0.9000`). The package starts with a fast sign-based association estimator (`sign_linear`) and will expand over time with additional agreement and co-movement methods as new use cases emerge.

---

## Overview

Currently, the package provides `sign_linear()`, which filters input columns, validates parameters, and delegates pairwise calculations to `sign_linear_cpp()`.

For each unordered pair of valid columns, considering only rows where both values are finite (`is.finite()`):
* **Concordant (`agree`):** both values are strictly positive (`> 0`) or both are strictly negative (`< 0`).
* **Discordant (`dis`):** one value is strictly positive and the other is strictly negative.
* **Denominator (`den`):** finite common rows where at least one value is non-zero (`0-0` pairs are excluded from both numerator and denominator).
* **Score:** `(agree - dis) / den` when the number of finite common rows is `>= nmin` and `den > 0`; otherwise `0`. Diagonal entries are set to `1`.

---

## Installation

You can install the development version from GitHub using `pak` or `devtools`:

```r
# install.packages("pak")
pak::pak("<your-username>/agreement1D")

# Or with devtools:
# devtools::install_github("<your-username>/agreement1D")
```

### System Requirements
* **R** ($\ge 4.0$) with **Rcpp** and **matrixStats**
* A C++11/C++20 compiler (e.g., Rtools on Windows, Xcode Command Line Tools on macOS, or `g++` on Linux)[cite: 1]
* **OpenMP** support (optional; enables multi-threaded execution via `nthreads`)

---

## Usage

```r
library(agreement1D)

set.seed(42)
X <- matrix(rnorm(500 * 6), nrow = 500, ncol = 6)
colnames(X) <- paste0("V", seq_len(ncol(X)))

res <- sign_linear(X, nmin = 30L, nthreads = 0L)

# Symmetric pairwise sign-association matrix
res$S

# 1-based column indices retained from X
res$valid
```

### Arguments of `sign_linear()`
* `X`: A numeric matrix or object coercible to a numeric matrix (at least two columns)[cite: 2].
* `nmin`: Minimum number of finite common observations required for a non-zero score (integer `> 3`, default `30L`)[cite: 2].
* `nthreads`: Number of OpenMP threads to use (non-negative integer; `0L` uses OpenMP's default)[cite: 2].

---

## Roadmap

* [x] Initial C++ bitset + OpenMP kernel (`sign_linear_cpp`) and R wrapper (`sign_linear`)
* [ ] Unit tests (`testthat`) and CI checks (`R CMD check`)
* [ ] Additional pairwise agreement / co-movement functions as new requirements arise
