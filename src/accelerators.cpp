// These guards reject common compiler modes that invalidate IEEE checks.
// They do not certify arbitrary custom flags or altered runtime FP modes.
#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
#error "exactt requires standard floating-point semantics. Remove -ffast-math, -Ofast, or -ffinite-math-only and rebuild."
#endif

#include <Rcpp.h>
#include <cfloat>
#include <cmath>
#include <limits>
#include <vector>
using namespace Rcpp;
// Separate rounded multiplication from addition, matching R vector operations.
static inline double multiply_add_separate(double a, double b, double c) {
  volatile double product = a * b;
  return product + c;
}
// [[Rcpp::export(name = ".rational_eval_cpp", rng = false)]]
NumericMatrix rational_eval_cpp(NumericVector b, NumericVector m,
                                NumericMatrix denominator, NumericVector beta,
                                double tolerance) {
  if (b.size()!=m.size() || denominator.ncol()!=b.size()) stop("Invalid kernel dimensions.");
  NumericMatrix out(beta.size(), b.size());
  std::fill(out.begin(), out.end(), NA_REAL);
  for (R_xlen_t j=0;j<b.size();++j) {
    if (j % 64 == 0) checkUserInterrupt();
    for (R_xlen_t i=0;i<beta.size();++i) {
      double d=0.0;
      for (int k=denominator.nrow()-1;k>=0;--k)
        d=multiply_add_separate(d,beta[i],denominator(k,j));
      if (d>tolerance) out(i,j)=multiply_add_separate(m[j],beta[i],b[j])/std::sqrt(d);
    }
  }
  return out;
}
// [[Rcpp::export(name = ".checked_product_cpp", rng = false)]]
NumericVector checked_product_cpp(NumericVector left, NumericVector right) {
  R_xlen_t n=std::max(left.size(),right.size());
  if (left.size()==0 || right.size()==0) return NumericVector(0);
  if ((left.size()!=n && left.size()!=1) || (right.size()!=n && right.size()!=1)) stop("Invalid kernel dimensions.");
  NumericVector out(n);
  bool overflow=false,underflow=false;
  for(R_xlen_t i=0;i<n;++i) {
    double a=left[left.size()==1 ? 0:i], b=right[right.size()==1 ? 0:i];
    double p=a*b; out[i]=p;
    overflow = overflow || !std::isfinite(p);
    underflow = underflow || (a!=0 && b!=0 && std::fabs(p)<std::numeric_limits<double>::min());
  }
  // Empty sentinel is unambiguous for the nonempty wrapper contract. The R
  // wrapper replays only failures to preserve its exact condition semantics.
  if (overflow || underflow) return NumericVector(0);
  return out;
}

// Fill one column per action. Writing to the forward destination gathers
// inverse-permuted weights beside the original outcome residuals for colSums.
// [[Rcpp::export(name = ".pivotal_batch_cpp", rng = false)]]
List pivotal_batch_cpp(NumericVector v, NumericVector a, NumericVector a2,
                       IntegerMatrix permutations, int max_batch_cells = 13107200) {
  const int n = permutations.nrow();
  const int actions = permutations.ncol();
  if (v.size() != n || a.size() != n || a2.size() != n) stop("Invalid batch dimensions.");
  if (max_batch_cells < 1 || static_cast<double>(std::max(1, n)) * actions > max_batch_cells)
    stop("Pivotal batch exceeds scratch-memory limit.");
  NumericMatrix squares(n, actions), delta(n, actions);
  if (actions > 0) {
    std::vector<int> seen(n, -1);
    for (int g = 0; g < actions; ++g) {
      if (g % 64 == 0) checkUserInterrupt();
      for (int i = 0; i < n; ++i) {
        const int label = permutations(i, g);
        if (label < 1 || label > n || seen[label - 1] == g) stop("Invalid batch permutation.");
        const int row = label - 1;
        seen[row] = g;
        const double weighted = v[i] * a[row];
        squares(row, g) = weighted * weighted;
        delta(row, g) = (v[i] - v[row]) * (v[i] + v[row]) * a2[row];
      }
    }
  }
  return List::create(_["squares"] = squares, _["delta"] = delta);
}

// Match the checked elementwise products in the R keep_x1 calculation.
static inline bool product_in_range(double left, double right, double value) {
  return std::isfinite(value) && (left == 0 || right == 0 ||
    std::fabs(value) >= std::numeric_limits<double>::min());
}

// Three columns per permutation for R's colSums, plus the two weighted
// residuals used to compute its denominator scale. An empty list requests
// replay in R so that unsafe products get the usual diagnostic.
// [[Rcpp::export(name = ".keep_x1_batch_cpp", rng = false)]]
List keep_x1_batch_cpp(NumericVector weights, IntegerMatrix indices,
                       NumericVector a, NumericVector c, NumericVector a2,
                       NumericVector ac, NumericVector c2, int max_batch_cells) {
  const int n = indices.nrow(), actions = indices.ncol();
  if (n < 1 || weights.size() != n || a.size() != n || c.size() != n ||
      a2.size() != n || ac.size() != n || c2.size() != n)
    stop("Invalid keep_x1 batch dimensions.");
  if (max_batch_cells < 1 || static_cast<double>(n) * actions > max_batch_cells ||
      actions > std::numeric_limits<int>::max() / 3)
    stop("keep_x1 batch exceeds scratch-memory limit.");

  NumericMatrix terms(no_init(n, 3 * actions)), weighted_y(no_init(n, actions)),
                weighted_x(no_init(n, actions));
  std::vector<int> seen(n, -1);
  for (int g = 0; g < actions; ++g) {
    if (g % 64 == 0) checkUserInterrupt();
    for (int i = 0; i < n; ++i) {
      const int label = indices(i, g);
      if (label < 1 || label > n || seen[label - 1] == g) stop("Invalid batch permutation.");
      const int row = label - 1;
      seen[row] = g;
      const double wg = weights[i], difference = wg - weights[row], total = wg + weights[row];
      const double gap = difference * total;
      const double constant = gap * a2[row], mixed = gap * ac[row], quadratic = gap * c2[row];
      const double wy = wg * a[row], wx = wg * c[row];
      if (!product_in_range(difference, total, gap) || !product_in_range(gap, a2[row], constant) ||
          !product_in_range(gap, ac[row], mixed) || !product_in_range(gap, c2[row], quadratic) ||
          !product_in_range(wg, a[row], wy) || !product_in_range(wg, c[row], wx))
        return List::create();
      terms(row, 3 * g) = constant;
      terms(row, 3 * g + 1) = mixed;
      terms(row, 3 * g + 2) = quadratic;
      weighted_y(row, g) = wy;
      weighted_x(row, g) = wx;
    }
  }
  return List::create(_["terms"] = terms, _["weighted_y"] = weighted_y, _["weighted_x"] = weighted_x);
}

// Form observation differences and, for a two-sided test, sums in binary64.
static void direct_contrasts(const NumericVector& values,
                             const IntegerMatrix& permutations,
                             NumericMatrix& difference, NumericMatrix& total) {
  const int n = permutations.nrow();
  const bool two_sided = total.ncol() > 0;
  std::vector<int> seen(n, -1);
  for (int g = 0; g < permutations.ncol(); ++g) {
    if (g % 64 == 0) checkUserInterrupt();
    for (int i = 0; i < n; ++i) {
      const int label = permutations(i, g);
      if (label < 1 || label > n || seen[label - 1] == g)
        stop("Invalid batch permutation.");
      seen[label - 1] = g;
      const double permuted = values[label - 1];
      difference(i, g) = permuted - values[i];
      if (two_sided) total(i, g) = permuted + values[i];
    }
  }
}

// Match colSums((g*w +/- w)^2): round each difference and square to
// double before adding in R's configured accumulator precision. colSums
// returns a double, so the final cast must precede division by two.
template <typename Accumulator>
static void direct_invariant_slopes(const NumericVector& weights,
                                    const IntegerMatrix& permutations,
                                    NumericMatrix& result, bool two_sided) {
  for (int g = 0; g < permutations.ncol(); ++g) {
    if (g % 64 == 0) checkUserInterrupt();
    Accumulator minus_squares = 0;
    Accumulator plus_squares = 0;
    for (int i = 0; i < permutations.nrow(); ++i) {
      const double permuted = weights[permutations(i, g) - 1];
      volatile double difference = permuted - weights[i];
      volatile double difference_squared = difference * difference;
      minus_squares += difference_squared;
      if (two_sided) {
        volatile double total = permuted + weights[i];
        volatile double total_squared = total * total;
        plus_squares += total_squared;
      }
    }
    result(1, g) = static_cast<double>(minus_squares) / 2;
    if (two_sided) result(3, g) = -static_cast<double>(plus_squares) / 2;
  }
}

// Return delta_b, delta_m and, for a two-sided test, sum_b, sum_m.
// Use R's own crossprod for the same BLAS, matprod setting, matrix shape,
// and nonfinite handling as the reference. R screens the resulting dots
// and applies its compensated recovery only to suspect coefficients.
// [[Rcpp::export(name = ".direct_numerator_batch_cpp", rng = false)]]
NumericMatrix direct_numerator_batch_cpp(NumericVector x, NumericVector y,
                                         NumericVector v, IntegerMatrix permutations,
                                         bool invariant, bool two_sided = true) {
  const int n = permutations.nrow();
  const int actions = permutations.ncol();
  if (n < 1 || x.size() != n || y.size() != n || v.size() != n)
    stop("Invalid numerator batch dimensions.");
  if (actions > 1 && n > 32768 / actions)
    stop("Numerator batch exceeds scratch-memory limit.");
  NumericMatrix result(two_sided ? 4 : 2, actions);
  if (actions == 0) return result;

  NumericMatrix difference(no_init(n, actions)), total(no_init(n, two_sided ? actions : 0));
  Function crossprod = Environment::base_env()["crossprod"];
  direct_contrasts(y, permutations, difference, total);
  result(0, _) = as<NumericVector>(crossprod(v, difference));
  if (two_sided) result(2, _) = as<NumericVector>(crossprod(v, total));

  if (invariant) {
#if LDBL_MANT_DIG > DBL_MANT_DIG
    // R builds can disable extended-precision accumulation on a platform
    // whose C++ long double is wider than double.
    static const bool use_long_double =
      as<bool>(Function(Environment::base_env()["capabilities"])("long.double"));
    if (use_long_double) direct_invariant_slopes<long double>(v, permutations, result, two_sided);
    else direct_invariant_slopes<double>(v, permutations, result, two_sided);
#else
    direct_invariant_slopes<double>(v, permutations, result, two_sided);
#endif
  } else {
    direct_contrasts(x, permutations, difference, total);
    result(1, _) = -as<NumericVector>(crossprod(v, difference));
    if (two_sided) result(3, _) = -as<NumericVector>(crossprod(v, total));
  }
  return result;
}
