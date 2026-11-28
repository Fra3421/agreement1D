#' @importFrom matrixStats colSds

check_input <- function(X, nmin) {
  if (is.null(nmin) || length(nmin) != 1 || !is.numeric(nmin) || !is.finite(nmin) || nmin %% 1 != 0 || nmin <= 3) stop("'nmin' must be an integer > 3.")
  if (is.null(X)) stop("Cannot compute agreement on NULL inputs")
  X <- as.matrix(X)
  if (!is.numeric(X)) stop("Cannot compute agreement on non-numeric inputs")
  if (ncol(X) <= 1) stop("The input must have at least two columns.")
  if (nrow(X) < nmin) stop("The input has ", nrow(X), " rows while nmin = ", nmin, ". Decrease the value of parameter 'nmin'.")
  return(X)
}

check_nthreads <- function(nthreads){
  if (is.null(nthreads) || length(nthreads) != 1 || !is.numeric(nthreads) || !is.finite(nthreads) || nthreads %% 1 != 0 || nthreads < 0) stop("'nthreads' must be an integer >= 0.")
}

extract_valid <- function(X) {
  sds <- matrixStats::colSds(X, na.rm = TRUE)
  valid <- which(is.finite(sds) & sds > 0)
  if (is.null(valid) || length(valid) <= 1) stop("ALL columns in input are constant or non finite.")
  return(valid)
}

#' Pairwise Sign Association Matrix
#'
#' Validates the input data, selects non-constant numeric columns with finite
#' standard deviation, and computes a symmetric pairwise sign-association
#' matrix via \code{sign_linear_cpp}. In particular, computes a symmetric
#' pairwise sign-association matrix across selected columns of \code{X} using
#' 64-bit bitsets, hardware/SWAR population counts, and OpenMP multithreading.
#'
#' For each unordered pair of selected columns, the calculation considers only
#' rows where both values are finite (\code{is.finite()}):
#' \itemize{
#'      \item \strong{Concordant pairs (\code{agree}):} rows where both values are
#'             strictly positive or both are strictly negative.
#'      \item \strong{Discordant pairs (\code{dis}):} rows where one value is
#'             strictly positive and the other is strictly negative.
#'      \item \strong{Denominator (\code{den}):} finite common rows where at least
#'             one value is non-zero (\code{0-0} pairs are excluded from both numerator and denominator).
#'          }
#' When the number of finite common rows is at least \code{nmin} (and
#' \code{den > 0}), the off-diagonal score is \code{(agree - dis) / den};
#' otherwise it is \code{0}. Diagonal entries are set to \code{1}.
#'
#' @param X A numeric matrix or object coercible to a numeric matrix.
#' @param nmin Minimum number of finite common observations required for a
#'   pair to receive a non-zero score. Must be an integer greater than \code{3}.
#'   Defaults to \code{30L}.
#' @param nthreads Number of OpenMP threads to use. Must be a non-negative
#'   integer. Set to \code{0L} (default) to use OpenMP's default thread count.
#'
#' @return A named list with two elements:
#' \describe{
#'   \item{\code{S}}{Symmetric numeric matrix of pairwise sign scores for the
#'     selected columns, with row and column names taken from \code{X}.}
#'   \item{\code{valid}}{Integer vector of 1-based column indices retained from
#'     \code{X}.}
#' }
#'
#' @export
sign_linear <- function(X, nmin = 30L, nthreads = 0L) {
  check_nthreads(nthreads)
  X <- check_input(X, nmin)
  storage.mode(X) <- "double"
  valid <- extract_valid(X)
  S <- sign_linear_cpp(X, valid, nmin, nthreads)

  rownames(S) <- colnames(X)[valid]
  colnames(S) <- colnames(X)[valid]

  return(list(S = S, valid = valid))
}
