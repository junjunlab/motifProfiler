// motif_core.cpp -- C++ core for motifProfiler
//
// Implements the computationally heavy pieces of a HOMER-style motif
// discovery / enrichment workflow:
//   * k-mer counting (canonical, strand aware)
//   * hypergeometric enrichment statistics (log upper tail)
//   * de novo motif discovery by seed-and-optimise with site masking
//   * PWM scanning of target and background sequences
//   * consensus / information content helpers
//   * sequence shuffling for model backgrounds
//
// PWMs are 4 x L NumericMatrix objects with rows A, C, G, T and columns
// positions.  Scores are log2(p / 0.25), i.e. log-odds against a uniform
// background, matching HOMER's default scoring.

#include <Rcpp.h>

#include <zlib.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <functional>
#include <limits>
#include <random>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

using namespace Rcpp;

namespace {

const double NEG_INF = -std::numeric_limits<double>::infinity();

inline int baseIdx(char c) {
  switch (c) {
  case 'A': case 'a': return 0;
  case 'C': case 'c': return 1;
  case 'G': case 'g': return 2;
  case 'T': case 't': case 'U': case 'u': return 3;
  default: return -1;
  }
}

inline char idxBase(int b) {
  static const char b4[] = {'A', 'C', 'G', 'T'};
  return b4[b];
}

inline int compIdx(int b) { return 3 - b; }

inline uint64_t kmerMask(int k) {
  if (k >= 32) return ~0ULL;
  return (1ULL << (2 * k)) - 1ULL;
}

// Encode k bases starting at `start`; returns false when an N is present.
inline bool encodeAt(const std::string &s, int start, int k, uint64_t &code) {
  code = 0;
  for (int i = 0; i < k; ++i) {
    int b = baseIdx(s[start + i]);
    if (b < 0) return false;
    code = (code << 2) | static_cast<uint64_t>(b);
  }
  return true;
}

inline uint64_t revCompCode(uint64_t code, int k) {
  uint64_t rc = 0;
  for (int i = 0; i < k; ++i) {
    rc = (rc << 2) | static_cast<uint64_t>(3 - (code & 3ULL));
    code >>= 2;
  }
  return rc;
}

std::string decodeKmer(uint64_t code, int k) {
  std::string s(k, 'A');
  for (int i = k - 1; i >= 0; --i) {
    s[i] = idxBase(static_cast<int>(code & 3ULL));
    code >>= 2;
  }
  return s;
}

inline uint64_t canonicalCode(uint64_t code, int k, bool revcomp) {
  if (!revcomp) return code;
  uint64_t rc = revCompCode(code, k);
  return (rc < code) ? rc : code;
}

double logAdd(double a, double b) {
  if (a == NEG_INF) return b;
  if (b == NEG_INF) return a;
  double m = std::max(a, b);
  return m + std::log(std::exp(a - m) + std::exp(b - m));
}

// HOMER's ZOOPS approximation: expected number of sequences with at least
// one hit when `count` independent occurrences are distributed over `n`
// sequences.  This is the continuous form of HOMER's targetZoopsApprox[]
// recurrence z[i] = z[i-1] + (n - z[i-1]) / n.
double zoopsApprox(double count, double n) {
  if (n <= 0.0 || count <= 0.0) return 0.0;
  return n * (1.0 - std::exp(-count / n));
}

// log P(X >= k) for X ~ Binomial(n, r), with HOMER's clamping of r to
// [1/N, (N-1)/N].  This is the upper tail used by HOMER's default
// MOTIF_SCORING_BINOMIAL (see EnrichmentScorer::scoreEnrichmentBinomial).
double logBinomialUpper(double n, double k, double r, double N) {
  if (k <= 0.0) return 0.0;
  if (n <= 0.0) return NEG_INF;
  double lo = 1.0 / N;
  double hi = (N - 1.0) / N;
  if (r < lo) r = lo;
  if (r > hi) r = hi;
  if (k > n) k = n;
  return Rf_pbinom(k - 1.0, n, r, 0, 1);
}

// log P(X >= x) for X ~ Hypergeometric(N, K, n)
double logHypergeoUpper(double N, double K, double n, double x) {
  double xmax = std::min(K, n);
  if (x <= 0) return 0.0;
  if (x > xmax) return NEG_INF;
  double ld = lgamma(N + 1.0) - lgamma(n + 1.0) - lgamma(N - n + 1.0);
  double acc = NEG_INF;
  for (double i = x; i <= xmax; i += 1.0) {
    double lp = lgamma(K + 1.0) - lgamma(i + 1.0) - lgamma(K - i + 1.0) +
                lgamma(N - K + 1.0) - lgamma(n - i + 1.0) -
                lgamma(N - K - n + i + 1.0) - ld;
    acc = logAdd(acc, lp);
  }
  return acc;
}

struct Hit {
  int seq;
  int pos;
  int strand;  // 1 = plus, -1 = minus
  double score;
  Hit() : seq(-1), pos(-1), strand(1), score(NEG_INF) {}
  Hit(int s, int p, int st, double sc) : seq(s), pos(p), strand(st), score(sc) {}
};

inline double pwmProb(const NumericMatrix &pwm, int base, int pos) {
  double p = pwm(base, pos);
  if (!R_finite(p) || p < 1e-9) p = 1e-9;
  return p;
}

struct PwmScorer {
  int L;
  std::vector<float> fwd;
  std::vector<float> rev;

  explicit PwmScorer(const NumericMatrix &pwm)
      : L(pwm.ncol()), fwd(static_cast<std::size_t>(L) * 4, 0.0f),
        rev(static_cast<std::size_t>(L) * 4, 0.0f) {
    for (int j = 0; j < L; ++j) {
      for (int b = 0; b < 4; ++b) {
        fwd[static_cast<std::size_t>(j) * 4 + b] =
            static_cast<float>(std::log2(pwmProb(pwm, b, j) / 0.25));
      }
    }
    // Reverse strand: PWM column j reads the complement of sequence base
    // pos + L - 1 - j.  Store it by sequence offset t so the scan is a
    // straight left-to-right lookup.
    for (int t = 0; t < L; ++t) {
      int j = L - 1 - t;
      for (int b = 0; b < 4; ++b) {
        rev[static_cast<std::size_t>(t) * 4 + b] =
            fwd[static_cast<std::size_t>(j) * 4 + compIdx(b)];
      }
    }
  }

  inline double fwdScore(const std::string &s, int pos) const {
    float sc = 0.0f;
    for (int j = 0; j < L; ++j) {
      int b = baseIdx(s[pos + j]);
      if (b < 0) return NEG_INF;
      sc += fwd[static_cast<std::size_t>(j) * 4 + b];
    }
    return static_cast<double>(sc);
  }

  inline double revScore(const std::string &s, int pos) const {
    float sc = 0.0f;
    for (int t = 0; t < L; ++t) {
      int b = baseIdx(s[pos + t]);
      if (b < 0) return NEG_INF;
      sc += rev[static_cast<std::size_t>(t) * 4 + b];
    }
    return static_cast<double>(sc);
  }
};

std::vector<double> allWindowScores(const std::vector<std::string> &seqs,
                                    const NumericMatrix &pwm, bool revcomp) {
  int L = pwm.ncol();
  PwmScorer sc(pwm);
  std::vector<double> out;
  for (const auto &s : seqs) {
    if (static_cast<int>(s.size()) < L) continue;
    for (int p = 0; p + L <= static_cast<int>(s.size()); ++p) {
      double f = sc.fwdScore(s, p);
      if (f > NEG_INF) out.push_back(f);
      if (revcomp) {
        double r = sc.revScore(s, p);
        if (r > NEG_INF) out.push_back(r);
      }
    }
  }
  return out;
}

double scoreQuantile(std::vector<double> &v, double q) {
  if (v.empty()) return NEG_INF;
  std::sort(v.begin(), v.end());
  double idx = q * (static_cast<double>(v.size()) - 1.0);
  int i = static_cast<int>(std::floor(idx));
  if (i < 0) i = 0;
  if (i >= static_cast<int>(v.size())) i = static_cast<int>(v.size()) - 1;
  return v[i];
}

// Best single site per sequence, optionally requiring score >= minScore.
std::vector<Hit> bestPerSeq(const std::vector<std::string> &seqs,
                            const NumericMatrix &pwm, bool revcomp,
                            double minScore) {
  int L = pwm.ncol();
  PwmScorer sc(pwm);
  const int n = static_cast<int>(seqs.size());
  std::vector<Hit> tmp(n);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int si = 0; si < n; ++si) {
    const std::string &s = seqs[si];
    if (static_cast<int>(s.size()) < L) continue;
    double best = NEG_INF;
    int bp = -1, bs = 1;
    for (int p = 0; p + L <= static_cast<int>(s.size()); ++p) {
      double f = sc.fwdScore(s, p);
      if (f > best) { best = f; bp = p; bs = 1; }
      if (revcomp) {
        double r = sc.revScore(s, p);
        if (r > best) { best = r; bp = p; bs = -1; }
      }
    }
    if (bp >= 0 && best >= minScore) tmp[si] = Hit(si, bp, bs, best);
  }
  std::vector<Hit> hits;
  hits.reserve(n);
  for (const Hit &h : tmp) {
    if (h.seq >= 0) hits.push_back(h);
  }
  return hits;
}

// Best score per sequence regardless of any threshold (NEG_INF if the
// sequence is shorter than the motif or contains no valid window).
std::vector<double> bestScoresPerSeq(const std::vector<std::string> &seqs,
                                     const NumericMatrix &pwm, bool revcomp) {
  int L = pwm.ncol();
  PwmScorer sc(pwm);
  const int n = static_cast<int>(seqs.size());
  std::vector<double> out(n, NEG_INF);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int si = 0; si < n; ++si) {
    const std::string &s = seqs[si];
    double best = NEG_INF;
    if (static_cast<int>(s.size()) >= L) {
      for (int p = 0; p + L <= static_cast<int>(s.size()); ++p) {
        double f = sc.fwdScore(s, p);
        if (f > best) best = f;
        if (revcomp) {
          double r = sc.revScore(s, p);
          if (r > best) best = r;
        }
      }
    }
    out[si] = best;
  }
  return out;
}

// HOMER-style threshold optimisation: sweep score cutoffs and keep the one
// with the smallest hypergeometric log p, with a cap on the fraction of
// background sequences allowed to carry a site.  Returns NEG_INF when no
// cutoff satisfies the cap (caller falls back to a background quantile).
double optimizeThreshold(const std::vector<double> &tScores,
                         const std::vector<double> &bScores,
                         double maxBgFrac, double minScore, int scoring,
                         double nBEff) {
  std::vector<double> ts, bs;
  ts.reserve(tScores.size());
  bs.reserve(bScores.size());
  for (double v : tScores) if (R_finite(v)) ts.push_back(v);
  for (double v : bScores) if (R_finite(v)) bs.push_back(v);
  if (ts.size() < 2 || bs.empty()) return NEG_INF;
  std::sort(ts.begin(), ts.end());
  std::sort(bs.begin(), bs.end());

  std::vector<double> cand;
  cand.reserve(ts.size() + bs.size());
  cand.insert(cand.end(), ts.begin(), ts.end());
  cand.insert(cand.end(), bs.begin(), bs.end());
  std::sort(cand.begin(), cand.end(), std::greater<double>());
  cand.erase(std::unique(cand.begin(), cand.end()), cand.end());

  const double nT = static_cast<double>(ts.size());
  const double nB = static_cast<double>(bs.size());
  bool found = false;
  double bestLogp = 0.0;
  double bestThr = minScore;
  for (double thr : cand) {
    std::size_t ht = ts.end() - std::lower_bound(ts.begin(), ts.end(), thr);
    std::size_t hb = bs.end() - std::lower_bound(bs.begin(), bs.end(), thr);
    if (ht < 2) continue;
    if (static_cast<double>(hb) / nB > maxBgFrac) break;
    double lp = (scoring == 1)
        ? logBinomialUpper(nT, static_cast<double>(ht),
                           static_cast<double>(hb) / nBEff, nBEff)
        : logHypergeoUpper(nT + nB, nT,
                           static_cast<double>(ht + hb),
                           static_cast<double>(ht));
    if (!found || lp < bestLogp) {
      found = true;
      bestLogp = lp;
      bestThr = thr;
    }
  }
  return found ? bestThr : NEG_INF;
}

// Every site above a threshold (used for masking and for reporting).
std::vector<Hit> allHits(const std::vector<std::string> &seqs,
                         const NumericMatrix &pwm, bool revcomp,
                         double threshold) {
  int L = pwm.ncol();
  PwmScorer sc(pwm);
  std::vector<Hit> hits;
  for (int si = 0; si < static_cast<int>(seqs.size()); ++si) {
    const std::string &s = seqs[si];
    if (static_cast<int>(s.size()) < L) continue;
    for (int p = 0; p + L <= static_cast<int>(s.size()); ++p) {
      double f = sc.fwdScore(s, p);
      if (f >= threshold) hits.push_back(Hit(si, p, 1, f));
      if (revcomp) {
        double r = sc.revScore(s, p);
        if (r >= threshold) hits.push_back(Hit(si, p, -1, r));
      }
    }
  }
  return hits;
}

NumericMatrix pwmFromHits(const std::vector<std::string> &seqs,
                          const std::vector<Hit> &hits, int L, double pseudo) {
  NumericMatrix counts(4, L);
  std::fill(counts.begin(), counts.end(), pseudo);
  for (const auto &h : hits) {
    const std::string &s = seqs[h.seq];
    for (int j = 0; j < L; ++j) {
      int b;
      if (h.strand == 1) {
        b = baseIdx(s[h.pos + j]);
      } else {
        b = baseIdx(s[h.pos + L - 1 - j]);
        if (b >= 0) b = compIdx(b);
      }
      if (b >= 0) counts(b, j) += 1.0;
    }
  }
  for (int j = 0; j < L; ++j) {
    double tot = 0.0;
    for (int b = 0; b < 4; ++b) tot += counts(b, j);
    for (int b = 0; b < 4; ++b) counts(b, j) /= tot;
  }
  return counts;
}

inline double pwmColDiff(const NumericMatrix &a, const NumericMatrix &b) {
  double d = 0.0;
  for (int j = 0; j < a.ncol(); ++j) {
    for (int i = 0; i < 4; ++i) {
      d = std::max(d, std::fabs(a(i, j) - b(i, j)));
    }
  }
  return d;
}

void countKmers(const std::vector<std::string> &seqs,
                std::unordered_map<uint64_t, double> &out, int k,
                bool revcomp, double weight) {
  uint64_t mask = kmerMask(k);
  for (const auto &s : seqs) {
    int valid = 0;
    uint64_t c = 0;
    for (std::size_t i = 0; i < s.size(); ++i) {
      int b = baseIdx(s[i]);
      if (b < 0) { valid = 0; c = 0; continue; }
      c = ((c << 2) | static_cast<uint64_t>(b)) & mask;
      ++valid;
      if (valid >= k) {
        out[canonicalCode(c, k, revcomp)] += weight;
      }
    }
  }
}

std::unordered_set<uint64_t> presentKmers(const std::vector<std::string> &seqs,
                                          int k, bool revcomp) {
  std::unordered_set<uint64_t> out;
  uint64_t mask = kmerMask(k);
  for (const auto &s : seqs) {
    int valid = 0;
    uint64_t c = 0;
    for (std::size_t i = 0; i < s.size(); ++i) {
      int b = baseIdx(s[i]);
      if (b < 0) { valid = 0; c = 0; continue; }
      c = ((c << 2) | static_cast<uint64_t>(b)) & mask;
      ++valid;
      if (valid >= k) out.insert(canonicalCode(c, k, revcomp));
    }
  }
  return out;
}

// Mask every occurrence of `pwm` scoring at or above `threshold` with N.
void maskMotif(std::vector<std::string> &seqs, const NumericMatrix &pwm,
               bool revcomp, double threshold) {
  std::vector<Hit> hits = allHits(seqs, pwm, revcomp, threshold);
  int L = pwm.ncol();
  for (const auto &h : hits) {
    std::string &s = seqs[h.seq];
    for (int j = 0; j < L; ++j) {
      int p = h.pos + j;
      if (p >= 0 && p < static_cast<int>(s.size())) s[p] = 'N';
    }
  }
}

double pwmCorrelation(const NumericMatrix &a, const NumericMatrix &b) {
  if (a.ncol() != b.ncol()) return 0.0;
  std::vector<double> x, y;
  for (int j = 0; j < a.ncol(); ++j) {
    for (int i = 0; i < 4; ++i) {
      x.push_back(a(i, j));
      y.push_back(b(i, j));
    }
  }
  double mx = 0, my = 0;
  for (std::size_t i = 0; i < x.size(); ++i) { mx += x[i]; my += y[i]; }
  mx /= static_cast<double>(x.size());
  my /= static_cast<double>(y.size());
  double sx = 0, sy = 0, sxy = 0;
  for (std::size_t i = 0; i < x.size(); ++i) {
    double dx = x[i] - mx, dy = y[i] - my;
    sx += dx * dx; sy += dy * dy; sxy += dx * dy;
  }
  if (sx <= 0 || sy <= 0) return 0.0;
  return sxy / std::sqrt(sx * sy);
}

std::vector<std::string> asSeqVector(List x) {
  std::vector<std::string> out;
  out.reserve(x.size());
  for (R_xlen_t i = 0; i < x.size(); ++i) {
    out.push_back(as<std::string>(x[i]));
  }
  return out;
}

NumericMatrix asPwm(SEXP x) {
  NumericMatrix m(x);
  if (m.nrow() != 4) {
    stop("PWM must have 4 rows (A, C, G, T)");
  }
  return m;
}

char iupacFor(const std::vector<int> &bases) {
  bool a = false, c = false, g = false, t = false;
  for (int b : bases) {
    if (b == 0) a = true;
    if (b == 1) c = true;
    if (b == 2) g = true;
    if (b == 3) t = true;
  }
  if (a && c && g && t) return 'N';
  if (a && c && g) return 'V';
  if (a && c && t) return 'H';
  if (a && g && t) return 'D';
  if (c && g && t) return 'B';
  if (a && c) return 'M';
  if (a && g) return 'R';
  if (a && t) return 'W';
  if (c && g) return 'S';
  if (c && t) return 'Y';
  if (g && t) return 'K';
  if (a) return 'A';
  if (c) return 'C';
  if (g) return 'G';
  return 'T';
}

}  // namespace

CharacterVector cpp_consensus(NumericMatrix pwm, double iupacThreshold);

// [[Rcpp::export]]
NumericVector cpp_count_kmers(List seqs, int k, bool revcomp,
                              NumericVector weights) {
  std::vector<std::string> s = asSeqVector(seqs);
  std::unordered_map<uint64_t, double> counts;
  for (std::size_t i = 0; i < s.size(); ++i) {
    double w = (weights.size() == 0) ? 1.0 : weights[i % weights.size()];
    std::vector<std::string> one(1, s[i]);
    countKmers(one, counts, k, revcomp, w);
  }
  NumericVector out(counts.size());
  CharacterVector names(counts.size());
  std::size_t i = 0;
  for (const auto &kv : counts) {
    names[i] = decodeKmer(kv.first, k);
    out[i] = kv.second;
    ++i;
  }
  out.attr("names") = names;
  return out;
}

// [[Rcpp::export]]
double cpp_hypergeo_logp(double N, double K, double n, double x) {
  return logHypergeoUpper(N, K, n, x);
}

// [[Rcpp::export]]
List cpp_de_novo(List targetSEXP, List bgSEXP, int k, int maxMismatches,
                 int nMotifs, int minSites, double seedLogP, bool revcomp,
                 int maxIter, double hitRate, double pseudo, int seedCap,
                 int scoring) {
  std::vector<std::string> target = asSeqVector(targetSEXP);
  std::vector<std::string> bg = asSeqVector(bgSEXP);
  if (target.empty() || bg.empty()) return List::create();

  std::unordered_map<uint64_t, double> tc, bc;
  countKmers(target, tc, k, revcomp, 1.0);
  countKmers(bg, bc, k, revcomp, 1.0);

  double totalT = 0.0, totalB = 0.0;
  for (const auto &kv : tc) totalT += kv.second;
  for (const auto &kv : bc) totalB += kv.second;
  if (totalT <= 0 || totalB <= 0) return List::create();
  // HOMER readSequence2Tree autoadjustment: rescale the background to the
  // target's k-mer coverage before enrichment scoring.
  double nBEff = totalB * static_cast<double>(target.size()) / totalT;
  if (!R_finite(nBEff) || nBEff < 1.0) nBEff = static_cast<double>(bg.size());

  struct Seed {
    uint64_t code;
    double t;
    double b;
    double logp;
    double fold;
    bool exact;
  };

  const double nT = static_cast<double>(target.size());
  const double nB = static_cast<double>(bg.size());
  auto seedStats = [&](uint64_t code, double t, double b) {
    double bAdj = b + 0.5;
    double logp, fold;
    if (scoring == 1) {
      // Occurrence counts are converted to sequence counts with HOMER's
      // ZOOPS approximation before the binomial tail is evaluated.
      double zt = std::floor(zoopsApprox(t, nT));
      double zb = zoopsApprox(bAdj, nBEff);
      logp = logBinomialUpper(nT, zt, zb / nBEff, nBEff);
      fold = (zt / nT) / (std::max(zb, 0.5) / nBEff);
    } else {
      logp = logHypergeoUpper(totalT + totalB, totalT, t + bAdj, t);
      fold = (t / totalT) / (bAdj / totalB);
    }
    return std::make_pair(logp, fold);
  };

  std::unordered_map<uint64_t, Seed> seedMap;
  seedMap.reserve(tc.size() + 1024);

  // Exact k-mer seeds first.
  std::vector<Seed> exact;
  exact.reserve(tc.size());
  for (const auto &kv : tc) {
    double t = kv.second;
    if (t < minSites) continue;
    auto it = bc.find(kv.first);
    double b = (it == bc.end()) ? 0.0 : it->second;
    std::pair<double, double> st = seedStats(kv.first, t, b);
    if (st.first <= seedLogP && st.second >= 1.5) {
      Seed sd{kv.first, t, b, st.first, st.second, true};
      exact.push_back(sd);
      seedMap[kv.first] = sd;
    }
  }
  std::sort(exact.begin(), exact.end(),
            [](const Seed &a, const Seed &b) { return a.logp < b.logp; });

  // HOMER's -mis: a seed does not have to occur exactly.  Enumerate every
  // variant within `maxMismatches` substitutions of the strongest exact
  // seeds, score each variant against the target/background k-mer counts,
  // and keep the enriched ones.  Counts are looked up in the canonical
  // (strand-collapsed) maps.
  // Expansion candidates are all target k-mers seen at least twice, not
  // only those that already pass the exact-seed filters: the whole point of
  // -mis is to reach seeds whose exact count is low.
  std::vector<Seed> expandable;
  expandable.reserve(tc.size());
  for (const auto &kv : tc) {
    double t = kv.second;
    if (t < 2.0) continue;
    auto it = bc.find(kv.first);
    double b = (it == bc.end()) ? 0.0 : it->second;
    std::pair<double, double> st = seedStats(kv.first, t, b);
    expandable.push_back(Seed{kv.first, t, b, st.first, st.second, false});
  }
  std::sort(expandable.begin(), expandable.end(),
            [](const Seed &a, const Seed &b) { return a.logp < b.logp; });
  // Expanding every observed k-mer is wasteful: only the strongest seeds
  // can win the later seedCap selection.  A few hundred seeds already
  // generate tens of thousands of mismatch variants.
  int expansionBudget = std::max(seedCap, 500);
  int nExpand = std::min(static_cast<int>(expandable.size()), expansionBudget);
  int mis = std::max(0, std::min(maxMismatches, 3));
  if (mis > 0 && nExpand > 0) {
    std::function<void(uint64_t, int, int)> expand =
        [&](uint64_t code, int pos, int remaining) {
          if (pos == k || remaining == 0) {
            uint64_t key = canonicalCode(code, k, revcomp);
            if (seedMap.find(key) != seedMap.end()) return;
            auto itt = tc.find(key);
            double t = (itt == tc.end()) ? 0.0 : itt->second;
            if (t < 2.0) return;
            auto itb = bc.find(key);
            double b = (itb == bc.end()) ? 0.0 : itb->second;
            std::pair<double, double> st = seedStats(key, t, b);
            if (st.first > seedLogP || st.second < 1.5) return;
            auto old = seedMap.find(key);
            if (old == seedMap.end() || st.first < old->second.logp) {
              seedMap[key] = Seed{key, t, b, st.first, st.second, false};
            }
            return;
          }
          expand(code, pos + 1, remaining);
          int orig = static_cast<int>((code >> (2 * (k - 1 - pos))) & 3ULL);
          for (int b = 0; b < 4; ++b) {
            if (b == orig) continue;
            uint64_t mask = 3ULL << (2 * (k - 1 - pos));
            uint64_t next = (code & ~mask) |
                            (static_cast<uint64_t>(b) << (2 * (k - 1 - pos)));
            expand(next, pos + 1, remaining - 1);
          }
        };
    for (int i = 0; i < nExpand; ++i) {
      expand(expandable[i].code, 0, mis);
      if (static_cast<int>(seedMap.size()) > 20 * seedCap + 100000) break;
    }
  }

  std::vector<Seed> seeds;
  seeds.reserve(seedMap.size());
  for (const auto &kv : seedMap) seeds.push_back(kv.second);
  std::sort(seeds.begin(), seeds.end(),
            [](const Seed &a, const Seed &b) { return a.logp < b.logp; });
  int nSeeds = std::min(static_cast<int>(seeds.size()), seedCap);
  if (nSeeds <= 0) return List::create();

  std::vector<std::string> work = target;
  List motifs;
  std::vector<NumericMatrix> found;
  std::vector<double> foundLogp;
  std::unordered_set<uint64_t> present = presentKmers(work, k, revcomp);

  for (int si = 0; si < nSeeds; ++si) {
    const Seed &seed = seeds[si];
    if (static_cast<int>(motifs.size()) >= nMotifs) break;
    if (seed.exact && present.find(seed.code) == present.end()) continue;

    std::string kmer = decodeKmer(seed.code, k);
    NumericMatrix pwm(4, k);
    for (int j = 0; j < k; ++j) {
      for (int b = 0; b < 4; ++b) pwm(b, j) = 0.1;
      int b = baseIdx(kmer[j]);
      if (b >= 0) pwm(b, j) = 0.7;
      double tot = 0.0;
      for (int bb = 0; bb < 4; ++bb) tot += pwm(bb, j);
      for (int bb = 0; bb < 4; ++bb) pwm(bb, j) /= tot;
    }

    double selfScore = 0.0;
    for (int j = 0; j < k; ++j) {
      int b = baseIdx(kmer[j]);
      selfScore += std::log2(pwm(b, j) / 0.25);
    }
    double minScore = selfScore - 2.0 * static_cast<double>(maxMismatches);

    NumericMatrix cur = clone(pwm);
    std::vector<Hit> hits;
    for (int iter = 0; iter < maxIter; ++iter) {
      hits = bestPerSeq(work, cur, revcomp, minScore);
      if (static_cast<int>(hits.size()) < minSites) break;
      NumericMatrix np = pwmFromHits(work, hits, k, pseudo);
      double diff = pwmColDiff(np, cur);
      cur = np;
      if (diff < 1e-4) break;
    }

    std::vector<Hit> check = bestPerSeq(work, cur, revcomp, minScore);
    if (static_cast<int>(check.size()) < minSites) continue;

    bool redundant = false;
    for (const auto &fp : found) {
      if (pwmCorrelation(fp, cur) > 0.8) { redundant = true; break; }
    }
    if (redundant) continue;

    // HOMER-style threshold optimisation: pick the score cutoff with the
    // best target-vs-background enrichment rather than a fixed 0.01%
    // background quantile.  Fall back to the quantile when the 5% background
    // cap cannot be met (weak motifs).
    std::vector<double> tScores = bestScoresPerSeq(target, cur, revcomp);
    std::vector<double> bgScores = bestScoresPerSeq(bg, cur, revcomp);
    double thr = optimizeThreshold(tScores, bgScores, 0.5, minScore, scoring, nBEff);
    if (!R_finite(thr)) thr = scoreQuantile(bgScores, 1.0 - hitRate);
    if (!R_finite(thr)) continue;
    // HOMER lets threshold optimisation go below the seed mismatch score;
    // the final enrichment filter below rejects weak motifs.
    double curHt = 0.0, curHb = 0.0;
    for (double v : tScores) if (R_finite(v) && v >= thr) curHt += 1.0;
    for (double v : bgScores) if (R_finite(v) && v >= thr) curHb += 1.0;
    double logp = (scoring == 1)
        ? logBinomialUpper(nT, curHt, curHb / nBEff, nBEff)
        : logHypergeoUpper(nT + nB, nT, curHt + curHb, curHt);

    // HOMER's MOTIF_OPTIMZATION_DIFFERENT_THRESHOLDS: build trial matrices
    // from all target sites above several score cutoffs, re-optimise each
    // threshold, and keep the matrix with the best enrichment.  This is the
    // piece that makes HOMER's PWM depend jointly on the threshold instead
    // of re-estimating the matrix from one fixed set of best-per-sequence
    // hits.
    {
      const double qs[] = {0.50, 0.65, 0.75, 0.85, 0.92};
      double bestLogp = logp;
      NumericMatrix bestPwm = clone(cur);
      double bestThr = thr;
      for (double q : qs) {
        double cut = scoreQuantile(tScores, q);
        if (!R_finite(cut) || cut < minScore) continue;
        std::vector<Hit> h = allHits(target, cur, revcomp, cut);
        if (static_cast<int>(h.size()) < 2 * minSites) continue;
        NumericMatrix np = pwmFromHits(target, h, k, pseudo);
        std::vector<double> ts2 = bestScoresPerSeq(target, np, revcomp);
        std::vector<double> bs2 = bestScoresPerSeq(bg, np, revcomp);
        double thr2 = optimizeThreshold(ts2, bs2, 0.5, minScore, scoring, nBEff);
        if (!R_finite(thr2)) thr2 = scoreQuantile(bs2, 1.0 - hitRate);
        if (!R_finite(thr2)) continue;
        double ht2 = 0.0, hb2 = 0.0;
        for (double v : ts2) if (R_finite(v) && v >= thr2) ht2 += 1.0;
        for (double v : bs2) if (R_finite(v) && v >= thr2) hb2 += 1.0;
        double lp2 = (scoring == 1)
            ? logBinomialUpper(nT, ht2, hb2 / nBEff, nBEff)
            : logHypergeoUpper(nT + nB, nT, ht2 + hb2, ht2);
        if (lp2 < bestLogp - 1e-9) {
          bestLogp = lp2;
          bestPwm = np;
          bestThr = thr2;
        }
      }
      if (bestLogp < logp - 1e-9) {
        cur = bestPwm;
        thr = bestThr;
        logp = bestLogp;
      }
    }

    std::vector<Hit> tHits = bestPerSeq(target, cur, revcomp, thr);
    std::vector<Hit> bHits = bestPerSeq(bg, cur, revcomp, thr);
    double ht = static_cast<double>(tHits.size());
    double hb = static_cast<double>(bHits.size());
    double fold = ((ht + 1.0) / (target.size() + 1.0)) /
                  ((hb + 1.0) / (bg.size() + 1.0));
    if (ht < minSites || logp > -1.0) continue;

    maskMotif(work, cur, revcomp, thr);
    present = presentKmers(work, k, revcomp);

    // Best site per target sequence for reporting.
    IntegerVector ss(tHits.size()), sp(tHits.size());
    CharacterVector st(tHits.size());
    NumericVector sc(tHits.size());
    for (std::size_t i = 0; i < tHits.size(); ++i) {
      ss[i] = tHits[i].seq + 1;
      sp[i] = tHits[i].pos + 1;
      st[i] = (tHits[i].strand == 1) ? "+" : "-";
      sc[i] = tHits[i].score;
    }
    DataFrame sites = DataFrame::create(_["seq"] = ss, _["start"] = sp,
                                        _["strand"] = st, _["score"] = sc);

    CharacterVector cons = cpp_consensus(cur, 0.15);
    std::string consensus;
    for (int ci = 0; ci < cons.size(); ++ci) consensus += std::string(cons[ci]);
    motifs.push_back(List::create(
        _["pwm"] = cur,
        _["consensus"] = consensus,
        _["logP"] = logp,
        _["fold"] = fold,
        _["threshold"] = thr,
        _["targetHits"] = static_cast<int>(ht),
        _["backgroundHits"] = static_cast<int>(hb),
        _["sites"] = sites,
        _["seed"] = kmer,
        _["length"] = k));
    found.push_back(cur);
    foundLogp.push_back(logp);
  }
  return motifs;
}

// [[Rcpp::export]]
CharacterVector cpp_consensus(NumericMatrix pwm, double iupacThreshold) {
  int L = pwm.ncol();
  CharacterVector out(L);
  for (int j = 0; j < L; ++j) {
    double best = -1.0;
    for (int b = 0; b < 4; ++b) best = std::max(best, pwm(b, j));
    std::vector<int> bases;
    for (int b = 0; b < 4; ++b) {
      if (pwm(b, j) >= best - iupacThreshold && pwm(b, j) > 0.05) {
        bases.push_back(b);
      }
    }
    if (bases.empty()) {
      for (int b = 0; b < 4; ++b) if (pwm(b, j) == best) bases.push_back(b);
    }
    out[j] = std::string(1, iupacFor(bases));
  }
  return out;
}

// [[Rcpp::export]]
double cpp_pwm_info(NumericMatrix pwm) {
  double info = 0.0;
  for (int j = 0; j < pwm.ncol(); ++j) {
    for (int b = 0; b < 4; ++b) {
      double p = pwm(b, j);
      if (p > 1e-9) info += p * std::log2(p / 0.25);
    }
  }
  return info;
}

// [[Rcpp::export]]
NumericVector cpp_pwm_scores(List seqs, NumericMatrix pwm, bool revcomp) {
  std::vector<std::string> s = asSeqVector(seqs);
  std::vector<double> sc = allWindowScores(s, asPwm(pwm), revcomp);
  return NumericVector(sc.begin(), sc.end());
}

// [[Rcpp::export]]
double cpp_pwm_threshold(List seqs, NumericMatrix pwm, bool revcomp,
                         double hitRate) {
  std::vector<std::string> s = asSeqVector(seqs);
  std::vector<double> sc = allWindowScores(s, asPwm(pwm), revcomp);
  return scoreQuantile(sc, 1.0 - hitRate);
}

// [[Rcpp::export]]
List cpp_scan_known(List targetSEXP, List bgSEXP, List pwms,
                    NumericVector thresholds, bool revcomp, int threads) {
  (void)threads;
  std::vector<std::string> target = asSeqVector(targetSEXP);
  std::vector<std::string> bg = asSeqVector(bgSEXP);
  int nT = static_cast<int>(target.size());
  int nB = static_cast<int>(bg.size());
  int nM = pwms.size();

  IntegerMatrix hitT(nM, nT), hitB(nM, nB);
  IntegerMatrix posT(nM, nT), posB(nM, nB);
  IntegerMatrix strT(nM, nT), strB(nM, nB);
  NumericMatrix scoreT(nM, nT), scoreB(nM, nB);
  NumericVector usedThr(nM);

  for (int m = 0; m < nM; ++m) {
    NumericMatrix pwm = asPwm(pwms[m]);
    double thr = thresholds[m];
    if (!R_finite(thr)) {
      std::vector<double> sc = allWindowScores(bg, pwm, revcomp);
      thr = scoreQuantile(sc, 0.9999);
    }
    usedThr[m] = thr;

    for (int i = 0; i < nT; ++i) {
      hitT(m, i) = 0; posT(m, i) = 0; strT(m, i) = 0; scoreT(m, i) = NEG_INF;
    }
    for (int i = 0; i < nB; ++i) {
      hitB(m, i) = 0; posB(m, i) = 0; strB(m, i) = 0; scoreB(m, i) = NEG_INF;
    }

    std::vector<Hit> tHits = bestPerSeq(target, pwm, revcomp, thr);
    for (const Hit &h : tHits) {
      hitT(m, h.seq) = 1;
      posT(m, h.seq) = h.pos + 1;
      strT(m, h.seq) = h.strand;
      scoreT(m, h.seq) = h.score;
    }
    std::vector<Hit> bHits = bestPerSeq(bg, pwm, revcomp, thr);
    for (const Hit &h : bHits) {
      hitB(m, h.seq) = 1;
      posB(m, h.seq) = h.pos + 1;
      strB(m, h.seq) = h.strand;
      scoreB(m, h.seq) = h.score;
    }
  }

  return List::create(_["hitT"] = hitT, _["hitB"] = hitB,
                      _["posT"] = posT, _["posB"] = posB,
                      _["strandT"] = strT, _["strandB"] = strB,
                      _["scoreT"] = scoreT, _["scoreB"] = scoreB,
                      _["thresholds"] = usedThr);
}

// [[Rcpp::export]]
CharacterVector cpp_shuffle_seqs(CharacterVector seqs, int order, int seed) {
  std::mt19937 rng(static_cast<unsigned int>(seed));
  std::uniform_real_distribution<double> unif(0.0, 1.0);
  int n = seqs.size();
  CharacterVector out(n);
  for (int i = 0; i < n; ++i) {
    std::string s = as<std::string>(seqs[i]);
    std::vector<int> remaining(4, 0);
    std::unordered_map<int, double> di;
    for (std::size_t j = 0; j < s.size(); ++j) {
      int b = baseIdx(s[j]);
      if (b < 0) continue;
      remaining[b] += 1;
      if (order >= 1 && j + 1 < s.size()) {
        int b2 = baseIdx(s[j + 1]);
        if (b2 >= 0) di[b * 4 + b2] += 1.0;
      }
    }
    std::string gen;
    gen.reserve(s.size());
    int prev = -1;
    for (std::size_t j = 0; j < s.size(); ++j) {
      if (baseIdx(s[j]) < 0) {
        gen.push_back('N');
        prev = -1;
        continue;
      }
      double w[4];
      double tot = 0.0;
      for (int b = 0; b < 4; ++b) {
        if (remaining[b] <= 0) { w[b] = 0.0; continue; }
        double trans = 1.0;
        if (order >= 1 && prev >= 0) {
          auto it = di.find(prev * 4 + b);
          trans = 0.1 + (it == di.end() ? 0.0 : it->second);
        }
        w[b] = remaining[b] * trans;
        tot += w[b];
      }
      int chosen = -1;
      if (tot > 0) {
        double u = unif(rng) * tot;
        double acc = 0.0;
        for (int b = 0; b < 4; ++b) {
          acc += w[b];
          if (u <= acc && remaining[b] > 0) { chosen = b; break; }
        }
      }
      if (chosen < 0) {
        for (int b = 0; b < 4; ++b) {
          if (remaining[b] > 0) { chosen = b; break; }
        }
      }
      if (chosen < 0) { gen.push_back('N'); prev = -1; continue; }
      gen.push_back(idxBase(chosen));
      remaining[chosen] -= 1;
      prev = chosen;
    }
    out[i] = gen;
  }
  return out;
}

// [[Rcpp::export]]
CharacterVector cpp_mask_lowercase(CharacterVector seqs) {
  int n = seqs.size();
  CharacterVector out(n);
  for (int i = 0; i < n; ++i) {
    std::string s = as<std::string>(seqs[i]);
    for (std::size_t j = 0; j < s.size(); ++j) {
      if (s[j] >= 'a' && s[j] <= 'z') s[j] = 'N';
    }
    out[i] = s;
  }
  return out;
}


// Split a gzip-compressed FASTA into part files of at most `max_part_bytes`,
// never splitting a chromosome.  Returns the part paths; R adds .fai indices.
// [[Rcpp::export]]
List cpp_split_fasta_gz(std::string path, std::string out_dir,
                        double max_part_bytes, bool verbose) {
  gzFile gz = gzopen(path.c_str(), "rb");
  if (!gz) Rcpp::stop("Cannot open gzip FASTA: %s", path);
  const long long limit = static_cast<long long>(max_part_bytes);
  if (limit <= 0) Rcpp::stop("max_part_bytes must be positive");

  std::vector<char> buf(1 << 20);
  std::string line;
  line.reserve(4096);
  std::string chr;
  chr.reserve(1 << 20);
  std::vector<std::string> parts;
  std::ofstream out;
  long long part_size = 0;
  long long total_bases = 0;
  int part_no = 0;

  auto open_part = [&]() {
    char name[64];
    std::snprintf(name, sizeof(name), "part%d.fa", ++part_no);
    std::string p = out_dir + "/" + name;
    out.open(p.c_str(), std::ios::binary | std::ios::trunc);
    if (!out) Rcpp::stop("Cannot write FASTA part: %s", p);
    parts.push_back(p);
    part_size = 0;
  };

  auto flush_chr = [&]() {
    if (chr.empty()) return;
    if (out.is_open() && part_size > 0 && part_size + (long long) chr.size() > limit) {
      out.close();
      part_size = 0;
    }
    if (!out.is_open()) open_part();
    out.write(chr.data(), static_cast<std::streamsize>(chr.size()));
    part_size += static_cast<long long>(chr.size());
    chr.clear();
  };

  auto handle_line = [&]() {
    if (!line.empty() && line.back() == '\r') line.pop_back();
    if (!line.empty() && line[0] == '>') {
      flush_chr();
      chr = line;
      chr.push_back('\n');
    } else if (!line.empty()) {
      chr += line;
      chr.push_back('\n');
      total_bases += static_cast<long long>(line.size());
    }
    line.clear();
  };

  char buffer[1 << 20];
  int n = 0;
  while ((n = gzread(gz, buffer, sizeof(buffer))) > 0) {
    for (int i = 0; i < n; ++i) {
      char c = buffer[i];
      if (c == '\n') handle_line();
      else line.push_back(c);
    }
  }
  if (!line.empty()) handle_line();
  flush_chr();
  if (out.is_open()) out.close();
  int errnum = 0;
  const char *errmsg = gzerror(gz, &errnum);
  gzclose(gz);
  if (n < 0 || (errnum != 0 && errnum != Z_OK && errnum != Z_STREAM_END)) {
    Rcpp::stop("Error reading gzip FASTA: %s", errmsg ? errmsg : "unknown");
  }
  if (parts.empty()) Rcpp::stop("No sequences found in FASTA: %s", path);
  if (verbose) {
    Rcpp::Rcout << "C++ split " << path << " into " << parts.size()
                << " part(s), " << total_bases << " bases\n";
  }
  return Rcpp::List::create(Rcpp::_["parts"] = parts,
                            Rcpp::_["total_bases"] = total_bases);
}
