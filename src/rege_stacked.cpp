// =============================================================================
// rege_stacked.cpp — White's REGGE for several networks (periods) stacked in one
// matrix. Same result as rege_valued.cpp (White's denominator); written for dense
// networks: ties exist only inside a block, so only partners of the same block are
// searched, and pairs run in parallel (OpenMP, if the compiler has it).
//
//   X      n x n flows (origin by destination), zero between blocks
//   block  block (period) of every node, 0-based; nodes of a block are contiguous
// Returns the similarity matrix and, per iteration, the largest change and the mean
// similarity of pairs within and between blocks.
// =============================================================================
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>
using namespace Rcpp;

// [[Rcpp::export]]
List rege_stacked_cpp(NumericMatrix X, IntegerVector block, int iterations = 3) {
  const int n = X.nrow(), nb = max(block) + 1;
  std::vector<int> bs(nb, n), be(nb, 0), bl(block.begin(), block.end());
  for (int i = 0; i < n; ++i) { bs[bl[i]] = std::min(bs[bl[i]], i); be[bl[i]] = std::max(be[bl[i]], i + 1); }
  std::vector<double> out((size_t)n * n), in((size_t)n * n), E((size_t)n * n, 1.0), N((size_t)n * n, 1.0), tot(n, 0.0);
  for (int i = 0; i < n; ++i) for (int k = 0; k < n; ++k) if (k != i) {
    out[(size_t)i * n + k] = X(i, k); in[(size_t)i * n + k] = X(k, i); tot[i] += X(i, k) + X(k, i); }
  NumericVector change(iterations), within(iterations), between(iterations);
  // best match of every partner k of a among the partners of b
  auto side = [&](int a, int b) {
    const double *ao = &out[(size_t)a * n], *ai = &in[(size_t)a * n], *bo = &out[(size_t)b * n], *bi = &in[(size_t)b * n];
    const int b0 = bs[bl[b]], b1 = be[bl[b]]; double num = 0.0;
    for (int k = bs[bl[a]]; k < be[bl[a]]; ++k) {
      const double o = ao[k], i = ai[k]; if (o + i <= 0) continue;
      const double* e = &E[(size_t)k * n]; double best = 0.0;
      for (int m = b0; m < b1; ++m) { const double v = e[m] * ((o < bo[m] ? o : bo[m]) + (i < bi[m] ? i : bi[m])); best = v > best ? v : best; }
      num += best;
    }
    return num; };
  for (int it = 0; it < iterations; ++it) {
    double mc = 0, sw = 0, sb = 0, nw = 0, nbt = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 4) reduction(max:mc) reduction(+:sw,sb,nw,nbt)
#endif
    for (int i = 0; i < n; ++i) for (int j = i + 1; j < n; ++j) {
      const double den = tot[i] + tot[j], v = den > 0 ? (side(i, j) + side(j, i)) / den : 1.0;
      N[(size_t)i * n + j] = N[(size_t)j * n + i] = v;
      mc = std::max(mc, std::fabs(v - E[(size_t)i * n + j]));
      if (bl[i] == bl[j]) { sw += v; nw += 1; } else { sb += v; nbt += 1; }
    }
    E = N; change[it] = mc; within[it] = nw ? sw / nw : NA_REAL; between[it] = nbt ? sb / nbt : NA_REAL;
  }
  NumericMatrix S(n, n); for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) S(i, j) = E[(size_t)i * n + j];
  return List::create(_["similarity"] = S, _["change"] = change, _["within"] = within, _["between"] = between);
}
