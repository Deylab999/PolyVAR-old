// polyvar_core.cpp  —  PolyVAR v0.3
//
// Six variance-test methods, all sharing the same OLS preprocessing pipeline:
//
//   1. Levene          : group-mean centering of RINT(y), F-test on |e|
//   2. Brown-Forsythe  : group-median centering of linear-OLS residuals, F-test
//   3. Bartlett        : likelihood-ratio test on within-group variances of OLS residuals
//   4. PolyVAR-KW      : adaptive OLS + Kruskal-Wallis (binned approximation)
//   5. PolyVAR-F       : adaptive OLS + F-test on |e_aug|
//   6. PolyVAR-Omni    : kurtosis(raw y) > kurt_thresh -> KW, else F
//
// Adaptive binary collapse (shared by PolyVAR-KW/F/Omni):
//   if min(n_g) < min_group (default 100), collapse {0,1,2} -> {0, 1+2},
//   use simple linear OLS (df=1) to avoid RINT compression at low MAF.
//
// Quantile-KW (shared by PolyVAR-KW/Omni):
//   K bin boundaries pre-computed once per phenotype from pooled |RINT(y)|.
//   Per-variant bin assignment via O(log K) binary search.
//   Exact KW fallback when collapsed carrier group < 200.
//
// All batch functions accept:
//   yr      : RINT-transformed LOCO residuals  (n)
//   y_raw   : raw LOCO residuals               (n)   [PolyVAR-Omni only]
//   Gstar   : standardised genotypes g*        (n x B)
//   G2c     : centred quadratic scores g*²-1  (n x B)
//   G_raw   : integer genotypes {0,1,2}        (n x B)
//   boundaries : K-1 bin boundaries             (K-1)  [KW only]
//
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

#include <RcppArmadillo.h>
#include <cmath>
#include <algorithm>
#include <vector>
#include <numeric>
#include <string>
#ifdef _OPENMP
  #include <omp.h>
#endif

using namespace Rcpp;
using namespace arma;

// ═══════════════════════════════════════════════════════════════════════════
//  SECTION 1 — Scalar utilities
// ═══════════════════════════════════════════════════════════════════════════

inline double pf_sf(double F, int df1, int df2) {
  if (!std::isfinite(F) || F <= 0.0) return 1.0;
  return R::pf(F, (double)df1, (double)df2, 0, 0);
}
inline double pchi2_sf(double x, int df) {
  if (x <= 0.0) return 1.0;
  if (df == 1) return R::pchisq(x, 1.0, 0, 0);
  if (df == 2) return std::exp(-0.5 * x);
  return R::pchisq(x, (double)df, 0, 0);
}

// ═══════════════════════════════════════════════════════════════════════════
//  SECTION 2 — Preprocessing: RINT, kurtosis, bin boundaries
// ═══════════════════════════════════════════════════════════════════════════

//' Rank-based inverse normal transform (Blom approximation)
//' @param y Numeric vector
//' @return RINT-transformed vector
// [[Rcpp::export]]
arma::vec rint_transform(const arma::vec& y) {
  int n = (int)y.n_elem;
  arma::uvec ord = arma::sort_index(y);
  arma::vec yr(n);
  for (int i = 0; i < n; i++)
    yr(ord(i)) = R::qnorm((i + 1 - 0.375) / (n + 0.25), 0, 1, 1, 0);
  return yr;
}

//' Excess kurtosis: (1/n) sum z_i^4 - 3
//' Used by PolyVAR-Omni to select KW vs F
//' @param x Numeric vector (raw LOCO residuals)
//' @return Scalar excess kurtosis
// [[Rcpp::export]]
double excess_kurtosis(const arma::vec& x) {
  int n = (int)x.n_elem;
  double mu = arma::mean(x);
  double s  = arma::stddev(x);
  if (s < 1e-10) return 0.0;
  double k4 = 0.0;
  for (int i = 0; i < n; i++) { double z = (x(i)-mu)/s; k4 += z*z*z*z; }
  return k4 / n - 3.0;
}

//' Precompute K-1 quantile bin boundaries from pooled |RINT(y)|
//' Called once per phenotype before the genome-wide scan.
//' @param abs_resid Absolute RINT residuals
//' @param K Number of bins (default 50)
//' @return K-1 boundary values
// [[Rcpp::export]]
arma::vec compute_bin_boundaries(const arma::vec& abs_resid, int K = 50) {
  int n = (int)abs_resid.n_elem;
  arma::vec s = arma::sort(abs_resid);
  arma::vec b(K - 1);
  for (int k = 1; k < K; k++) {
    double q = (double)k / K, idx = q * (n - 1);
    int lo = (int)idx, hi = std::min(lo + 1, n - 1);
    b(k-1) = s(lo) * (1.0 - (idx-lo)) + s(hi) * (idx-lo);
  }
  return b;
}

// ═══════════════════════════════════════════════════════════════════════════
//  SECTION 3 — Single-SNP test kernels (called from batch loops)
// ═══════════════════════════════════════════════════════════════════════════

// ── 3a. F-test on absolute deviations (shared by Levene, BF, PolyVAR-F) ──
static double f_on_abs(const std::vector<double>& z,
                       const std::vector<int>&    grp,
                       int n, int K_g) {
  int df1 = K_g - 1, df2 = n - K_g;
  if (df2 <= 0) return 1.0;
  std::vector<double> gsum(K_g, 0.0), gss(K_g, 0.0);
  std::vector<int>    gcnt(K_g, 0);
  double grand = 0.0;
  for (int i = 0; i < n; i++) {
    gsum[grp[i]] += z[i]; gss[grp[i]] += z[i]*z[i]; gcnt[grp[i]]++; grand += z[i];
  }
  grand /= n;
  double SSb = 0.0, SSw = 0.0;
  for (int g = 0; g < K_g; g++) if (gcnt[g] > 0) {
    double m = gsum[g]/gcnt[g];
    SSb += gcnt[g] * (m - grand) * (m - grand);
    SSw += gss[g] - gsum[g]*gsum[g]/gcnt[g];
  }
  if (SSw < 1e-15) return 1.0;
  return pf_sf((SSb/df1)/(SSw/df2), df1, df2);
}

// ── 3b. KW on absolute deviations (binned approximation) ─────────────────
static inline int assign_bin(double v, const arma::vec& b, int K) {
  int lo = 0, hi = K-2;
  while (lo <= hi) { int m=(lo+hi)/2; if(v<=b(m)) hi=m-1; else lo=m+1; }
  return lo;
}

static double kw_binned(const std::vector<double>& ae,
                        const std::vector<int>&    grp,
                        int n, int df,
                        const arma::vec& bnds, int K) {
  // bin counts from the phenotype-level boundary set
  std::vector<int> bc(K, 0);
  for (int i = 0; i < n; i++) bc[assign_bin(ae[i], bnds, K)]++;
  std::vector<double> mr(K); double cum = 0.0;
  for (int b = 0; b < K; b++) { mr[b] = cum + (bc[b]+1.0)/2.0; cum += bc[b]; }

  int Kg = df+1;
  double Rbar = (n+1.0)/2.0;
  std::vector<double> gs(Kg, 0.0); std::vector<int> gc(Kg, 0);
  for (int i = 0; i < n; i++) {
    gs[grp[i]] += mr[assign_bin(ae[i], bnds, K)]; gc[grp[i]]++;
  }
  double H = 0.0;
  for (int g = 0; g < Kg; g++) if (gc[g]>0) {
    double d = gs[g]/gc[g] - Rbar; H += gc[g]*d*d;
  }
  return pchi2_sf(H * 12.0 / ((double)n*(n+1)), df);
}

// ── 3c. KW exact sort (fallback for rare MAF with < 200 carriers) ─────────
static double kw_exact(const std::vector<double>& ae,
                       const std::vector<int>&    grp,
                       int n, int df) {
  std::vector<int> ord(n); std::iota(ord.begin(), ord.end(), 0);
  std::sort(ord.begin(), ord.end(), [&](int a, int b){ return ae[a]<ae[b]; });
  std::vector<double> rk(n);
  int i = 0;
  while (i < n) {
    int j = i; while (j<n && ae[ord[j]]==ae[ord[i]]) j++;
    double avg = (i+j+1)/2.0;
    for (int k=i; k<j; k++) rk[ord[k]] = avg; i = j;
  }
  int Kg = df+1; double Rbar = (n+1.0)/2.0;
  std::vector<double> gs(Kg,0.0); std::vector<int> gc(Kg,0);
  for (int i2=0; i2<n; i2++) { gs[grp[i2]]+=rk[i2]; gc[grp[i2]]++; }
  double H = 0.0;
  for (int g=0; g<Kg; g++) if(gc[g]>0) { double d=gs[g]/gc[g]-Rbar; H+=gc[g]*d*d; }
  return pchi2_sf(H*12.0/((double)n*(n+1)), df);
}

// ── 3d. Bartlett test on raw OLS residuals ────────────────────────────────
static double bartlett_test(const std::vector<double>& e,
                             const std::vector<int>&    grp,
                             int n, int K_g) {
  std::vector<double> gsum(K_g,0.0), gss(K_g,0.0);
  std::vector<int>    gcnt(K_g,0);
  for (int i=0; i<n; i++) { gsum[grp[i]]+=e[i]; gss[grp[i]]+=e[i]*e[i]; gcnt[grp[i]]++; }

  double sp2 = 0.0;
  std::vector<double> sg(K_g, 0.0);
  for (int g=0; g<K_g; g++) if(gcnt[g]>1) {
    double m  = gsum[g]/gcnt[g];
    sg[g]     = (gss[g] - gcnt[g]*m*m) / (gcnt[g]-1);
    sp2      += (gcnt[g]-1) * sg[g];
  }
  sp2 /= (n - K_g);
  if (sp2 <= 0.0) return 1.0;

  double B_ = (n - K_g)*std::log(sp2);
  double C_ = 0.0;
  for (int g=0; g<K_g; g++) if(gcnt[g]>1) {
    B_ -= (gcnt[g]-1)*std::log(std::max(sg[g], 1e-12));
    C_ += 1.0/(gcnt[g]-1);
  }
  C_ = 1.0 + (C_ - 1.0/(n-K_g)) / (3.0*(K_g-1));
  return pchi2_sf(B_/C_, K_g-1);
}

// ═══════════════════════════════════════════════════════════════════════════
//  SECTION 4 — Adaptive OLS helper (shared by PolyVAR-KW/F/Omni)
// ═══════════════════════════════════════════════════════════════════════════

struct OLSResult {
  std::vector<double> e;     // absolute residuals
  std::vector<double> e_raw; // signed residuals (for Bartlett)
  std::vector<int>    grp;   // group labels
  int df;                    // degrees of freedom (= K_g - 1)
  double bhat, dhat;
  bool collapsed;
};

static OLSResult ols_fit(const arma::vec& yr,
                          const arma::vec& gs,
                          const arma::vec& g2c,
                          const arma::imat& G_raw_col,  // n x 1
                          int n,
                          int min_group) {
  OLSResult out;
  out.e.resize(n); out.e_raw.resize(n); out.grp.resize(n);

  // group counts
  int ng[3] = {0,0,0};
  for (int i=0; i<n; i++) ng[G_raw_col(i,0)]++;
  int ng_min = std::min({ng[0], ng[1], ng[2]});
  out.collapsed = (ng_min < min_group);

  double s11=0,s12=0,s22=0,sy1=0,sy2=0;
  for (int i=0; i<n; i++) {
    s11+=gs(i)*gs(i); s12+=gs(i)*g2c(i); s22+=g2c(i)*g2c(i);
    sy1+=gs(i)*yr(i); sy2+=g2c(i)*yr(i);
  }

  if (out.collapsed) {
    out.bhat = sy1/s11; out.dhat = 0.0; out.df = 1;
    for (int i=0; i<n; i++) {
      double r = yr(i) - out.bhat*gs(i);
      out.e_raw[i] = r; out.e[i] = std::abs(r);
      out.grp[i] = (G_raw_col(i,0) > 0) ? 1 : 0;
    }
  } else {
    double det = s11*s22 - s12*s12;
    out.bhat = (s22*sy1 - s12*sy2)/det;
    out.dhat = (s11*sy2 - s12*sy1)/det;
    out.df   = 2;
    for (int i=0; i<n; i++) {
      double r = yr(i) - out.bhat*gs(i) - out.dhat*g2c(i);
      out.e_raw[i] = r; out.e[i] = std::abs(r);
      out.grp[i] = G_raw_col(i,0);
    }
  }
  return out;
}

// ═══════════════════════════════════════════════════════════════════════════
//  SECTION 5 — Six batch functions (tensorQTL-style: Armadillo BLAS for OLS)
// ═══════════════════════════════════════════════════════════════════════════

// Helper: batched sufficient stats via Armadillo
struct BatchOLS {
  arma::rowvec s11, s12, s22;
  arma::vec    sy1, sy2;
  BatchOLS(const arma::mat& Gs, const arma::mat& G2c, const arma::vec& yr) {
    s11 = arma::sum(Gs  % Gs,  0);
    s12 = arma::sum(Gs  % G2c, 0);
    s22 = arma::sum(G2c % G2c, 0);
    sy1 = Gs.t()  * yr;
    sy2 = G2c.t() * yr;
  }
};

// ── 5a. Levene ──────────────────────────────────────────────────────────────
//' Batch Levene test
//' Centers RINT(y) by within-genotype-group mean, applies F-test on |z_i|.
//' Uses full 3-group structure always (no adaptive collapse).
//' @param yr    RINT-transformed LOCO residuals (n)
//' @param Gstar Standardised genotypes (n x B)
//' @param G_raw Integer genotypes {0,1,2} (n x B)
//' @param n_threads OpenMP thread count
//' @return List: p_var (B), p_mean (B)
// [[Rcpp::export]]
List levene_batch(const arma::vec&  yr,
                  const arma::mat&  Gstar,
                  const arma::imat& G_raw,
                  int               n_threads = 1) {
  int n = (int)yr.n_elem, B = (int)Gstar.n_cols;
  // dummy G2c for sufficient stats (not used in Levene F, only for mean p)
  arma::mat G2c = Gstar % Gstar - 1.0;
  BatchOLS bols(Gstar, G2c, yr);

  arma::vec p_var(B), p_mean(B);

#ifdef _OPENMP
  omp_set_num_threads(n_threads);
#endif

#pragma omp parallel for schedule(dynamic, 32)
  for (int b = 0; b < B; b++) {
    // group means of yr
    double gsum[3]={0,0,0}; int gcnt[3]={0,0,0};
    for (int i=0; i<n; i++) { gsum[G_raw(i,b)]+=yr(i); gcnt[G_raw(i,b)]++; }
    double gmean[3]; for(int g=0;g<3;g++) gmean[g]=(gcnt[g]>0)?gsum[g]/gcnt[g]:0.0;

    // |yr_i - group_mean|
    std::vector<double> z(n); std::vector<int> grp(n);
    for (int i=0; i<n; i++) { z[i]=std::abs(yr(i)-gmean[G_raw(i,b)]); grp[i]=G_raw(i,b); }
    p_var(b) = f_on_abs(z, grp, n, 3);

    // mean p from linear OLS (beta only)
    double ssr=0; double bh=bols.sy1(b)/bols.s11(b);
    for(int i=0;i<n;i++){double e=yr(i)-bh*Gstar(i,b); ssr+=e*e;}
    double se2=ssr/((n-2)*bols.s11(b));
    p_mean(b)=2.0*R::pt(-std::abs(bh/std::sqrt(se2)),n-2,1,0);
  }
  return List::create(Named("p_var")=p_var, Named("p_mean")=p_mean);
}

// ── 5b. Brown-Forsythe + RINT ──────────────────────────────────────────────
//' Batch Brown-Forsythe test (median centering on linear OLS residuals of RINT(y))
//' @param yr    RINT-transformed residuals (n)
//' @param Gstar Standardised genotypes (n x B)
//' @param G_raw Integer genotypes (n x B)
//' @param n_threads OpenMP thread count
//' @return List: p_var (B), p_mean (B)
// [[Rcpp::export]]
List bf_rint_batch(const arma::vec&  yr,
                   const arma::mat&  Gstar,
                   const arma::imat& G_raw,
                   int               n_threads = 1) {
  int n = (int)yr.n_elem, B = (int)Gstar.n_cols;
  arma::mat G2c = Gstar % Gstar - 1.0;
  BatchOLS bols(Gstar, G2c, yr);

  arma::vec p_var(B), p_mean(B);

#ifdef _OPENMP
  omp_set_num_threads(n_threads);
#endif

#pragma omp parallel for schedule(dynamic, 32)
  for (int b = 0; b < B; b++) {
    // linear OLS residuals
    double bh = bols.sy1(b)/bols.s11(b);
    std::vector<double> e(n);
    for (int i=0; i<n; i++) e[i] = yr(i) - bh*Gstar(i,b);

    // group medians
    std::vector<std::vector<double>> ge(3);
    for (int i=0; i<n; i++) ge[G_raw(i,b)].push_back(e[i]);
    double med[3];
    for (int g=0; g<3; g++) {
      auto& v = ge[g];
      if (v.empty()) { med[g]=0.0; continue; }
      std::sort(v.begin(), v.end());
      int m = v.size()/2;
      med[g] = (v.size()%2==0) ? (v[m-1]+v[m])/2.0 : v[m];
    }

    std::vector<double> z(n); std::vector<int> grp(n);
    for (int i=0; i<n; i++) {
      z[i]=std::abs(e[i]-med[G_raw(i,b)]); grp[i]=G_raw(i,b);
    }
    p_var(b) = f_on_abs(z, grp, n, 3);

    double ssr=0;
    for(int i=0;i<n;i++){double ei=yr(i)-bh*Gstar(i,b); ssr+=ei*ei;}
    double se2=ssr/((n-2)*bols.s11(b));
    p_mean(b)=2.0*R::pt(-std::abs(bh/std::sqrt(se2)),n-2,1,0);
  }
  return List::create(Named("p_var")=p_var, Named("p_mean")=p_mean);
}

// ── 5c. Bartlett ────────────────────────────────────────────────────────────
//' Batch Bartlett test (likelihood-ratio on within-group variances of linear OLS residuals)
//' NOTE: assumes Gaussian residuals; inflated FPR under non-normality.
//' @param yr    RINT-transformed residuals (n)
//' @param Gstar Standardised genotypes (n x B)
//' @param G_raw Integer genotypes (n x B)
//' @param n_threads OpenMP thread count
//' @return List: p_var (B), p_mean (B)
// [[Rcpp::export]]
List bartlett_batch(const arma::vec&  yr,
                    const arma::mat&  Gstar,
                    const arma::imat& G_raw,
                    int               n_threads = 1) {
  int n = (int)yr.n_elem, B = (int)Gstar.n_cols;
  arma::mat G2c = Gstar % Gstar - 1.0;
  BatchOLS bols(Gstar, G2c, yr);

  arma::vec p_var(B), p_mean(B);

#ifdef _OPENMP
  omp_set_num_threads(n_threads);
#endif

#pragma omp parallel for schedule(dynamic, 32)
  for (int b = 0; b < B; b++) {
    double bh = bols.sy1(b)/bols.s11(b);
    std::vector<double> e(n); std::vector<int> grp(n);
    for (int i=0; i<n; i++) { e[i]=yr(i)-bh*Gstar(i,b); grp[i]=G_raw(i,b); }
    p_var(b) = bartlett_test(e, grp, n, 3);

    double ssr=0;
    for(int i=0;i<n;i++){double ei=e[i]; ssr+=ei*ei;}
    double se2=ssr/((n-2)*bols.s11(b));
    p_mean(b)=2.0*R::pt(-std::abs(bh/std::sqrt(se2)),n-2,1,0);
  }
  return List::create(Named("p_var")=p_var, Named("p_mean")=p_mean);
}

// ── 5d/e/f. PolyVAR-KW / PolyVAR-F / PolyVAR-Omni ────────────────────────
//' Batch PolyVAR scan — KW, F, or Omni
//'
//' PolyVAR-KW  : adaptive OLS + Kruskal-Wallis rank test on |e_aug|
//' PolyVAR-F   : adaptive OLS + F-test on |e_aug|
//' PolyVAR-Omni: kurtosis(y_raw) > kurt_thresh -> KW, else F
//'               Selection made once per phenotype (uniform across all B variants)
//'               so p-values retain a valid uniform null distribution.
//'
//' @param yr         RINT-transformed residuals (n)
//' @param y_raw      Raw LOCO residuals (n)  [used by Omni for kurtosis]
//' @param Gstar      Standardised genotypes (n x B)
//' @param G2c        Centred quadratic scores g*²-1 (n x B)
//' @param G_raw      Integer genotypes {0,1,2} (n x B)
//' @param boundaries K-1 quantile bin boundaries from compute_bin_boundaries()
//' @param method     "KW", "F", or "Omni"
//' @param min_group  Adaptive collapse threshold (default 100)
//' @param K          Number of quantile bins (default 50)
//' @param kurt_thresh Kurtosis threshold for Omni selection (default 3.0)
//' @param n_threads  OpenMP thread count
//' @return List: p_var, p_mean, beta_hat, delta_hat, method_used, kurt_raw, use_kw
// [[Rcpp::export]]
List polyvar_batch(const arma::vec&  yr,
                   const arma::vec&  y_raw,
                   const arma::mat&  Gstar,
                   const arma::mat&  G2c,
                   const arma::imat& G_raw,
                   const arma::vec&  boundaries,
                   std::string       method      = "Omni",
                   int               min_group   = 100,
                   int               K           = 50,
                   double            kurt_thresh = 3.0,
                   int               n_threads   = 1) {
  int n = (int)yr.n_elem, B = (int)Gstar.n_cols;

  // Omni selection: once per phenotype from raw residuals
  double kurt_raw = excess_kurtosis(y_raw);
  bool use_kw;
  if      (method == "KW") use_kw = true;
  else if (method == "F")  use_kw = false;
  else                     use_kw = (kurt_raw > kurt_thresh);

  // Batched sufficient statistics via Armadillo BLAS
  arma::rowvec s11 = arma::sum(Gstar % Gstar, 0);
  arma::rowvec s12 = arma::sum(Gstar % G2c,   0);
  arma::rowvec s22 = arma::sum(G2c   % G2c,   0);
  arma::vec    sy1 = Gstar.t() * yr;
  arma::vec    sy2 = G2c.t()   * yr;

  // Per-SNP group counts
  arma::imat ng(3, B, arma::fill::zeros);
  for (int i=0; i<n; i++)
    for (int b=0; b<B; b++)
      ng(G_raw(i,b), b)++;

  arma::vec  beta_hat(B), delta_hat(B), p_var(B), p_mean(B);
  arma::ivec mused(B);

#ifdef _OPENMP
  omp_set_num_threads(n_threads);
#endif

#pragma omp parallel for schedule(dynamic, 32)
  for (int b = 0; b < B; b++) {
    int ngmin = std::min({(int)ng(0,b),(int)ng(1,b),(int)ng(2,b)});
    bool col  = (ngmin < min_group);

    std::vector<double> ae(n), e_raw(n);
    std::vector<int>    grp(n);
    double bh, dh; int df;

    if (col) {
      bh = sy1(b)/s11(b); dh = 0.0; df = 1;
      for(int i=0;i<n;i++){
        e_raw[i]=yr(i)-bh*Gstar(i,b);
        ae[i]=std::abs(e_raw[i]);
        grp[i]=(G_raw(i,b)>0)?1:0;
      }
    } else {
      double det = s11(b)*s22(b)-s12(b)*s12(b);
      bh=(s22(b)*sy1(b)-s12(b)*sy2(b))/det;
      dh=(s11(b)*sy2(b)-s12(b)*sy1(b))/det; df=2;
      for(int i=0;i<n;i++){
        e_raw[i]=yr(i)-bh*Gstar(i,b)-dh*G2c(i,b);
        ae[i]=std::abs(e_raw[i]);
        grp[i]=G_raw(i,b);
      }
    }

    beta_hat(b)=bh; delta_hat(b)=dh; mused(b)=use_kw?1:0;

    double pv;
    if (use_kw) {
      pv = (col && ng(1,b)<200) ?
           kw_exact(ae, grp, n, df) :
           kw_binned(ae, grp, n, df, boundaries, K);
    } else {
      pv = f_on_abs(ae, grp, n, df+1);
    }
    p_var(b) = pv;

    // Mean test: t-stat from OLS beta
    double ssr=0;
    for(int i=0;i<n;i++){
      double e=yr(i)-bh*Gstar(i,b); if(!col) e-=dh*G2c(i,b); ssr+=e*e;
    }
    double se2=ssr/((n-df-1)*s11(b));
    p_mean(b)=2.0*R::pt(-std::abs(bh/std::sqrt(se2)),n-df-1,1,0);
  }

  return List::create(
    Named("p_var")       = p_var,
    Named("p_mean")      = p_mean,
    Named("beta_hat")    = beta_hat,
    Named("delta_hat")   = delta_hat,
    Named("method_used") = mused,
    Named("kurt_raw")    = kurt_raw,
    Named("use_kw")      = use_kw
  );
}

// ═══════════════════════════════════════════════════════════════════════════
//  SECTION 6 — Single-SNP convenience wrappers
//  For interactive use and post-hoc analysis.
//  NOTE: Use polyvar() with method="KW" or "F" for post-vQTL analysis.
//        Do NOT use method="Omni" for post-hoc tests (adaptive selector
//        invalidates null distribution at discovery-selected variants).
// ═══════════════════════════════════════════════════════════════════════════

//' Single-SNP Levene test
// [[Rcpp::export]]
List levene_single(const arma::vec& y_raw, const arma::ivec& G) {
  int n = (int)y_raw.n_elem;
  arma::vec yr = rint_transform(y_raw);
  double gsum[3]={0,0,0}; int gcnt[3]={0,0,0};
  for(int i=0;i<n;i++){gsum[G(i)]+=yr(i); gcnt[G(i)]++;}
  double gmean[3]; for(int g=0;g<3;g++) gmean[g]=(gcnt[g]>0)?gsum[g]/gcnt[g]:0.0;
  std::vector<double> z(n); std::vector<int> grp(n);
  for(int i=0;i<n;i++){z[i]=std::abs(yr(i)-gmean[G(i)]); grp[i]=G(i);}
  double pv = f_on_abs(z, grp, n, 3);
  // linear mean test
  double s11=0,sy1=0;
  double paf=arma::mean(arma::conv_to<arma::vec>::from(G))/2.0;
  double denom=std::sqrt(2.0*paf*(1.0-paf));
  arma::vec gs(n); for(int i=0;i<n;i++) gs(i)=(G(i)-2.0*paf)/denom;
  for(int i=0;i<n;i++){s11+=gs(i)*gs(i); sy1+=gs(i)*yr(i);}
  double bh=sy1/s11, ssr=0;
  for(int i=0;i<n;i++){double e=yr(i)-bh*gs(i); ssr+=e*e;}
  double pm=2.0*R::pt(-std::abs(bh/std::sqrt(ssr/((n-2)*s11))),n-2,1,0);
  return List::create(Named("p_var")=pv, Named("p_mean")=pm);
}

//' Single-SNP Brown-Forsythe+RINT test
// [[Rcpp::export]]
List bf_rint_single(const arma::vec& y_raw, const arma::ivec& G) {
  int n=(int)y_raw.n_elem;
  arma::vec yr=rint_transform(y_raw);
  double paf=arma::mean(arma::conv_to<arma::vec>::from(G))/2.0;
  double denom=std::sqrt(2.0*paf*(1.0-paf));
  arma::vec gs(n); for(int i=0;i<n;i++) gs(i)=(G(i)-2.0*paf)/denom;
  double s11=0,sy1=0;
  for(int i=0;i<n;i++){s11+=gs(i)*gs(i); sy1+=gs(i)*yr(i);}
  double bh=sy1/s11;
  std::vector<std::vector<double>> ge(3);
  std::vector<double> e(n);
  for(int i=0;i<n;i++){e[i]=yr(i)-bh*gs(i); ge[G(i)].push_back(e[i]);}
  double med[3];
  for(int g=0;g<3;g++){
    auto& v=ge[g]; if(v.empty()){med[g]=0;continue;}
    std::sort(v.begin(),v.end());
    int m=v.size()/2;
    med[g]=(v.size()%2==0)?(v[m-1]+v[m])/2.0:v[m];
  }
  std::vector<double> z(n); std::vector<int> grp(n);
  for(int i=0;i<n;i++){z[i]=std::abs(e[i]-med[G(i)]); grp[i]=G(i);}
  double pv=f_on_abs(z,grp,n,3);
  double ssr=0; for(int i=0;i<n;i++){double ei=e[i];ssr+=ei*ei;}
  double pm=2.0*R::pt(-std::abs(bh/std::sqrt(ssr/((n-2)*s11))),n-2,1,0);
  return List::create(Named("p_var")=pv, Named("p_mean")=pm);
}

//' Single-SNP Bartlett test
// [[Rcpp::export]]
List bartlett_single(const arma::vec& y_raw, const arma::ivec& G) {
  int n=(int)y_raw.n_elem;
  arma::vec yr=rint_transform(y_raw);
  double paf=arma::mean(arma::conv_to<arma::vec>::from(G))/2.0;
  double denom=std::sqrt(2.0*paf*(1.0-paf));
  arma::vec gs(n); for(int i=0;i<n;i++) gs(i)=(G(i)-2.0*paf)/denom;
  double s11=0,sy1=0;
  for(int i=0;i<n;i++){s11+=gs(i)*gs(i); sy1+=gs(i)*yr(i);}
  double bh=sy1/s11;
  std::vector<double> e(n); std::vector<int> grp(n);
  for(int i=0;i<n;i++){e[i]=yr(i)-bh*gs(i); grp[i]=G(i);}
  double pv=bartlett_test(e,grp,n,3);
  double ssr=0; for(int i=0;i<n;i++) ssr+=e[i]*e[i];
  double pm=2.0*R::pt(-std::abs(bh/std::sqrt(ssr/((n-2)*s11))),n-2,1,0);
  return List::create(Named("p_var")=pv, Named("p_mean")=pm);
}

//' Single-SNP PolyVAR (KW, F, or Omni)
//' For post-vQTL analysis use method="KW" or "F" only.
// [[Rcpp::export]]
List polyvar_single(const arma::vec&  y_raw,
                    const arma::ivec& G,
                    std::string       method      = "Omni",
                    int               min_group   = 100,
                    int               K           = 50,
                    double            kurt_thresh = 3.0) {
  int n=(int)y_raw.n_elem;
  arma::vec yr=rint_transform(y_raw);
  double kurt=excess_kurtosis(y_raw);
  bool use_kw;
  if(method=="KW") use_kw=true;
  else if(method=="F") use_kw=false;
  else use_kw=(kurt>kurt_thresh);

  double paf=arma::mean(arma::conv_to<arma::vec>::from(G))/2.0;
  if(paf<1e-6||paf>1-1e-6)
    return List::create(Named("p_var")=1.0,Named("p_mean")=1.0,
                        Named("method_used")="skipped");
  double denom=std::sqrt(2.0*paf*(1.0-paf));
  arma::vec gs(n),g2c(n);
  for(int i=0;i<n;i++){gs(i)=(G(i)-2.0*paf)/denom; g2c(i)=gs(i)*gs(i)-1.0;}

  int ng[3]={0,0,0}; for(int i=0;i<n;i++) ng[G(i)]++;
  bool col=(std::min({ng[0],ng[1],ng[2]})<min_group);

  double s11=0,s12=0,s22=0,sy1=0,sy2=0;
  for(int i=0;i<n;i++){s11+=gs(i)*gs(i);s12+=gs(i)*g2c(i);s22+=g2c(i)*g2c(i);
                        sy1+=gs(i)*yr(i);sy2+=g2c(i)*yr(i);}
  double bh,dh; int df;
  std::vector<double> ae(n); std::vector<int> grp(n);
  if(col){bh=sy1/s11;dh=0;df=1;
    for(int i=0;i<n;i++){ae[i]=std::abs(yr(i)-bh*gs(i));grp[i]=(G(i)>0)?1:0;}
  } else {
    double det=s11*s22-s12*s12;
    bh=(s22*sy1-s12*sy2)/det; dh=(s11*sy2-s12*sy1)/det; df=2;
    for(int i=0;i<n;i++){ae[i]=std::abs(yr(i)-bh*gs(i)-dh*g2c(i));grp[i]=G(i);}
  }

  arma::vec abs_yr(n); for(int i=0;i<n;i++) abs_yr(i)=std::abs(yr(i));
  arma::vec bnds=compute_bin_boundaries(abs_yr,K);

  double pv=use_kw?
    ((col&&ng[1]<200)?kw_exact(ae,grp,n,df):kw_binned(ae,grp,n,df,bnds,K)):
    f_on_abs(ae,grp,n,df+1);

  double ssr=0;
  for(int i=0;i<n;i++){double e=yr(i)-bh*gs(i);if(!col)e-=dh*g2c(i);ssr+=e*e;}
  double pm=2.0*R::pt(-std::abs(bh/std::sqrt(ssr/((n-df-1)*s11))),n-df-1,1,0);

  return List::create(Named("p_var")=pv, Named("p_mean")=pm,
                      Named("beta_hat")=bh, Named("delta_hat")=dh,
                      Named("method_used")=use_kw?"KW":"F",
                      Named("kurt")=kurt, Named("collapsed")=col, Named("df")=df);
}
