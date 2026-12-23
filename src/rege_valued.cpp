// =============================================================================
// rege_valued.cpp — White's REGGE for valued (weighted) directed networks
//
// Tie values are the flows (optionally log-transformed in R). For countries i
// and j, every partner k of i is matched to the partner m of j that maximises
//
//      E[k,m] * ( min(x_ik, x_jm) + min(x_ki, x_mj) )
//
// i.e. an equivalent partner (E[k,m]) linked by ties of similar size in both
// directions. The same is done from j's side, and
//
//      E_new[i,j] = (num_i + num_j) / (den_i + den_j)
//
// Denominator (argument max_denominator):
//   FALSE (default)  White's REGGE: den_i + den_j = total flow of i + total flow
//                    of j (sent plus received). Same result as White's FORTRAN
//                    program REGGE.FOR (3/18/85), checked against REGE.for in the
//                    R package blockmodeling, and reproduces J. Johnson's UCINET
//                    6.841 QAP values on the synthetic test (18 Dec 2026).
//   TRUE             sum over matched pairs of max(x_ik, x_jm) + max(x_ki, x_mj).
//                    This is REGGE-OC: the White & Reitz (1985) formula published by
//                    Faust (1988, eq. 2, p. 327), with the corrections of Ziberna
//                    (2008, pp. 68-69); REGE.FC in blockmodeling. This file used only this
//                    version, wrongly labelled White's REGGE, until 18 Dec 2026.
//
// no_self_match = TRUE: a partner k of i may not be matched to the SAME node
// as a partner of j (optional; default FALSE, i.e. standard REGGE).
//
// Reference: White (1985) REGGE; Borgatti & Everett (1993) Two algorithms for
// computing regular equivalence. Social Networks 15: 361-376.
// =============================================================================
#include <Rcpp.h>
#include <algorithm>
#include <vector>
using namespace Rcpp;

// one-sided sum over partners k of i, matched against partners m of j
//   nb[i]     partners of i (nodes with a tie to or from i)
//   xo[i][a]  value of the tie i -> nb[i][a] (0 if none)
//   xi[i][a]  value of the tie nb[i][a] -> i (0 if none)
//   E         current similarity matrix
//   num, den  running numerator and denominator, updated in place
static inline void side(int i, int j,
                        const std::vector<std::vector<int>>& nb,
                        const std::vector<std::vector<double>>& xo,
                        const std::vector<std::vector<double>>& xi,
                        const NumericMatrix& E, double& num, double& den,
                        bool no_self, bool max_den) {
  const std::vector<int>& Ni = nb[i];
  const std::vector<int>& Nj = nb[j];
  for (size_t a = 0; a < Ni.size(); ++a) {
    int k = Ni[a];
    double o1 = xo[i][a], i1 = xi[i][a];
    double best = 0.0, bestMax = o1 + i1;       // unmatched: own tie values
    for (size_t b = 0; b < Nj.size(); ++b) {
      int m = Nj[b];
      if (no_self && m == k) continue;   // a shared partner may not match itself
      double e = E(k, m);
      if (e <= 0.0) continue;
      double o2 = xo[j][b], i2 = xi[j][b];
      double mn = std::min(o1, o2) + std::min(i1, i2);
      double val = e * mn;
      double mx = std::max(o1, o2) + std::max(i1, i2);
      // choose the partner with the best weighted match; among equally good
      // matches take the one whose tie size is closest (smallest max), so an
      // identical tie always wins. (Keeping the first tie found was a bug: at
      // E = 1 a much larger tie scores the same numerator but inflates the
      // denominator, so even identical networks scored < 1.)
      if (val > best + 1e-12 || (std::abs(val - best) <= 1e-12 && mx < bestMax)) {
        best = val;
        bestMax = mx;
      }
    }
    num += best;
    den += max_den ? bestMax : o1 + i1;   // White: i's own flows, whatever the match
  }
}

//   keep  iterations at which to return a copy of the similarity matrix (optional)
// [[Rcpp::export]]
List rege_valued_cpp(NumericMatrix X, int iterations, bool no_self_match,
                     IntegerVector keep = IntegerVector::create(),
                     bool max_denominator = false) {
  int n = X.nrow();
  // Pre-compute, for every node, its partners and the tie values in both
  // directions, so the inner loops only visit actual ties (the network is sparse).
  std::vector<std::vector<int>> nb(n);
  std::vector<std::vector<double>> xo(n), xi(n);
  for (int i = 0; i < n; ++i) {
    for (int k = 0; k < n; ++k) {
      if (k == i) continue;
      double out = X(i, k), in = X(k, i);
      if (out > 0 || in > 0) {
        nb[i].push_back(k); xo[i].push_back(out); xi[i].push_back(in);
      }
    }
  }
  // start: every pair fully equivalent (as in the binary REGE in R/rege.R)
  NumericMatrix E(n, n);
  std::fill(E.begin(), E.end(), 1.0);
  NumericVector change(iterations);
  List snaps; CharacterVector snap_names;
  for (int it = 0; it < iterations; ++it) {
    NumericMatrix En(n, n);
    double maxch = 0.0;
    for (int i = 0; i < n; ++i) {
      En(i, i) = 1.0;                      // a node is fully equivalent to itself
      // E is symmetric, so only pairs j > i are computed and copied to (j, i)
      for (int j = i + 1; j < n; ++j) {
        double num = 0.0, den = 0.0;
        side(i, j, nb, xo, xi, E, num, den, no_self_match, max_denominator);
        side(j, i, nb, xo, xi, E, num, den, no_self_match, max_denominator);
        double v = den > 0 ? num / den : 1.0;
        En(i, j) = v; En(j, i) = v;
        maxch = std::max(maxch, std::abs(v - E(i, j)));
      }
      if (i % 100 == 0) Rcpp::checkUserInterrupt();   // lets Ctrl-C stop a long run
    }
    E = En;                                // all pairs are updated from the previous E
    change[it] = maxch;                    // largest change this iteration (convergence check)
    for (int q = 0; q < keep.size(); ++q) if (keep[q] == it + 1) { snaps.push_back(clone(E)); snap_names.push_back(std::to_string(it + 1)); }
    Rcpp::Rcout << "    valued REGE iteration " << it + 1
                << ": max change " << maxch << std::endl;
  }
  snaps.names() = snap_names;
  return List::create(_["similarity"] = E, _["change"] = change, _["snapshots"] = snaps);
}
