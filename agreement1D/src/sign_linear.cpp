#include <Rcpp.h>
#include <cstdint>
#include <cmath>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

#if defined(__GNUC__) || defined(__clang__)
#define POPCNT64(x) __builtin_popcountll(x)
#else
// Count number of bits at 1 in x
static inline int POPCNT64(uint64_t x) {
  x = x - ((x >> 1) & 0x5555555555555555ULL);
  x = (x & 0x3333333333333333ULL) + ((x >> 2) & 0x3333333333333333ULL);
  x = (x + (x >> 4)) & 0x0F0F0F0F0F0F0F0FULL;
  return (int)((x * 0x0101010101010101ULL) >> 56);
}
#endif

//' Pairwise Sign Association Matrix
//'
//' Computes a symmetric pairwise sign-association matrix across selected
//' columns of \code{X} using 64-bit bitsets, hardware/SWAR population counts,
//' and OpenMP multithreading.
//'
//' For each unordered pair of selected columns, the calculation considers only
//' rows where both values are finite (\code{is.finite()}):
//' \itemize{
//'   \item \strong{Concordant pairs (\code{agree}):} rows where both values are
//'   strictly positive or both are strictly negative.
//'   \item \strong{Discordant pairs (\code{dis}):} rows where one value is
//'   strictly positive and the other is strictly negative.
//'   \item \strong{Denominator (\code{den}):} finite common rows where at least
//'   one value is non-zero (\code{0-0} pairs are excluded from both numerator
//'   and denominator).
//' }
//' When the number of finite common rows is at least \code{nmin} (and
//' \code{den > 0}), the off-diagonal score is \code{(agree - dis) / den};
//' otherwise it is \code{0}. Diagonal entries are set to \code{1}.
//'
//' @param X A numeric matrix (\code{NumericMatrix}) of observations.
//' @param cols An integer vector (\code{IntegerVector}) of 1-based column
//'   indices in \code{X} to compare.
//' @param nmin Minimum number of finite common observations required for a
//'   pair to receive a non-zero score. Defaults to \code{30}.
//' @param nthreads Number of OpenMP threads to use. Set to \code{0} (default)
//'   to use OpenMP's default thread count.
//'
//' @return A symmetric numeric matrix of dimension \code{length(cols)} by
//'   \code{length(cols)} with \code{1} on the diagonal.
//'
//' @export
// [[Rcpp::export]]
NumericMatrix sign_linear_cpp(const NumericMatrix& X, const IntegerVector& cols,
                              int nmin = 30, int nthreads = 0) {
  const R_xlen_t n = X.nrow();      //'R_xlen_t' is an R type able to store really high values; store number of rows of X
 const int p = cols.size();         // p = number of columns of X
 const R_xlen_t W = (n + 63) / 64;  // how many 64bit words are necessary to represent 'n' rows of X

 // bitset: pos = x>0, neg = x<0, val = observed (finite).
 // where there is NA pos and neg are 0
 std::vector<uint64_t> P((size_t)p * W, 0ULL),   // pos = vector for bits where x > 0
 N((size_t)p * W, 0ULL),                         // neg = vector for bits where x < 0
 V((size_t)p * W, 0ULL);                         // val = vector for bits where x is observed and finite

 // parallelizatiion
#ifdef _OPENMP
 const int nt = (nthreads > 0) ? nthreads : omp_get_max_threads();
#else
 const int nt = 1;
#endif
 (void)nt;

 // pointer to X
 const double* xptr = X.begin();

 // static parallel cile
#pragma omp parallel for schedule(static) num_threads(nt)
 // for each column:
 for (int j = 0; j < p; ++j) {
   const double* __restrict col = xptr + (size_t)(cols[j] - 1) * n;            // point to column j = pointer ('xptr') + offset (valid column index - 1 (0-based index) * n rows)
   uint64_t* __restrict pj = &P[(size_t)j * W];        // point to portion of memory reserved to column j in 'pos' = n row in bits (W) * j (0-based)
   uint64_t* __restrict nj = &N[(size_t)j * W];        // point to portion of memory reserved to column j in 'neg' = n row in bits (W) * j (0-based)
   uint64_t* __restrict vj = &V[(size_t)j * W];        // point to portion of memory reserved to column j in 'val' = n row in bits (W) * j (0-based)
   // for each row:
   for (R_xlen_t k = 0; k < n; ++k) {
     const double x = col[k];            // X[k, j]
     if (std::isfinite(x)) {             // where there the value is not observed, back to the default (0)
       // populate 'pos', 'neg' and 'val' for each row
       // (ex: if x = 2.5, pos = 1, neg = 0, val = 1;
       //      if x = NA,  pos = 0, neg = 0, val = 0;
       //      if x = 0.0  pos = 0, neg = 0, val = 1)
       const uint64_t bit = 1ULL << (k & 63);
       const R_xlen_t w = k >> 6;
       vj[w] |= bit;
       if (x > 0)      pj[w] |= bit;
       else if (x < 0) nj[w] |= bit;
     }
   }
 }

 // now i know:
 //   P = positions where the value is positive for each column and row
 //   N = positions where the value is negative for each column and row
 //   V = positions where the value is finite for each column and row

 // initialize the output matrix with its pointer
 NumericMatrix S(p, p);
 double* __restrict out = S.begin();

#pragma omp parallel for schedule(dynamic, 4) num_threads(nt)
 // for each first variable (from 0 to p - 1)
 for (int i = 0; i < p; ++i) {
   // get P, N and V pointers for first variable
   const uint64_t* __restrict pi = &P[(size_t)i * W];
   const uint64_t* __restrict ni = &N[(size_t)i * W];
   const uint64_t* __restrict vi = &V[(size_t)i * W];
   // set diagonal to 1
   out[(size_t)i * p + i] = 1.0;

   // for each second variable (from 1 to p)
   for (int j = i + 1; j < p; ++j) {
     // get P, N and V pointers for second variable
     const uint64_t* __restrict pj = &P[(size_t)j * W];
     const uint64_t* __restrict nj = &N[(size_t)j * W];
     const uint64_t* __restrict vj = &V[(size_t)j * W];

     // initialize the four components of beta:
     //    ncom = n of complete pairs (rows where both values are finite)
     //    den = n of rows where at least one value is different from 0 (P or N is 1)
     //    agree = n of rows where values are concordant
     //    dis = n of rows where values are discordant
     long long ncom = 0, den = 0, agree = 0, dis = 0;

     // calculate the four components
     for (R_xlen_t w = 0; w < W; ++w) {
       const uint64_t both = vi[w] & vj[w];
       ncom  += POPCNT64(both);
       den   += POPCNT64((pi[w] | ni[w] | pj[w] | nj[w]) & both);
       agree += POPCNT64((pi[w] & pj[w]) | (ni[w] & nj[w]));
       dis   += POPCNT64((pi[w] & nj[w]) | (ni[w] & pj[w]));
     }

     // compute beta (agree - dis / den)
     double b = 0.0;
     if (ncom >= nmin && ncom > 0 && den > 0)
       b = (double)(agree - dis) / (double)den;

     // populate the matrix simmetrically
     out[(size_t)j * p + i] = b;
     out[(size_t)i * p + j] = b;
   }
 }

 return S;
}
