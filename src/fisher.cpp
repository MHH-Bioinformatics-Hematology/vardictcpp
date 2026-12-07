#include "fisher.hpp"
// Bit-exact IEEE arithmetic (no FMA contraction): Java never fuses, and R-mode must reproduce R's doubles.
#if defined(__clang__)
#pragma clang fp contract(off)
#elif defined(__GNUC__)
#pragma GCC optimize("fp-contract=off")
#endif
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <limits>
#include <algorithm>
#include <cfloat>

namespace vardict {

// ---- Java Utils.roundHalfEven(pattern, value): DecimalFormat(HALF_EVEN).format then parse back.
// snprintf("%.*f") rounds half-to-even under the default FE_TONEAREST mode, matching DecimalFormat.
static double roundHalfEven(int decimals, double value) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*f", decimals, value);
    return std::atof(buf);
}

// ============================================================================
// commons-math3 SaddlePointExpansion (only the pieces HypergeometricDistribution uses).
// ============================================================================
static const double HALF_LOG_2_PI = 0.5 * std::log(2.0 * M_PI);
static const double TWO_PI = 2.0 * M_PI;

static const double EXACT_STIRLING_ERRORS[] = {
    0.0,                             /* 0.0 */
    0.1534264097200273452913848,     /* 0.5 */
    0.0810614667953272582196702,     /* 1.0 */
    0.0548141210519176538961390,     /* 1.5 */
    0.0413406959554092940938221,     /* 2.0 */
    0.03316287351993628748511048,    /* 2.5 */
    0.02767792568499833914878929,    /* 3.0 */
    0.02374616365629749597132920,    /* 3.5 */
    0.02079067210376509311152277,    /* 4.0 */
    0.01848845053267318523077934,    /* 4.5 */
    0.01664469118982119216319487,    /* 5.0 */
    0.01513497322191737887351255,    /* 5.5 */
    0.01387612882307074799874573,    /* 6.0 */
    0.01281046524292022692424986,    /* 6.5 */
    0.01189670994589177009505572,    /* 7.0 */
    0.01110455975820691732662991,    /* 7.5 */
    0.010411265261972096497478567,   /* 8.0 */
    0.009799416126158803298389475,   /* 8.5 */
    0.009255462182712732917728637,   /* 9.0 */
    0.008768700134139385462952823,   /* 9.5 */
    0.008330563433362871256469318,   /* 10.0 */
    0.007934114564314020547248100,   /* 10.5 */
    0.007573675487951840794972024,   /* 11.0 */
    0.007244554301320383179543912,   /* 11.5 */
    0.006942840107209529865664152,   /* 12.0 */
    0.006665247032707682442354394,   /* 12.5 */
    0.006408994188004207068439631,   /* 13.0 */
    0.006171712263039457647532867,   /* 13.5 */
    0.005951370112758847735624416,   /* 14.0 */
    0.005746216513010115682023589,   /* 14.5 */
    0.005554733551962801371038690    /* 15.0 */
};

static double getStirlingError(double z) {
    double ret;
    if (z < 15.0) {
        double z2 = 2.0 * z;
        if (std::floor(z2) == z2) {
            ret = EXACT_STIRLING_ERRORS[(int) z2];
        } else {
            // z is always integral where called from logBinomialProbability, so this branch
            // (which would need Gamma.logGamma) is never taken here.
            ret = std::lgamma(z + 1.0) - (z + 0.5) * std::log(z) + z - HALF_LOG_2_PI;
        }
    } else {
        double z2 = z * z;
        ret = (0.083333333333333333333 -
                (0.00277777777777777777778 -
                        (0.00079365079365079365079365 -
                                (0.000595238095238095238095238 -
                                        0.0008417508417508417508417508 /
                                        z2) / z2) / z2) / z2) / z;
    }
    return ret;
}

static double getDeviancePart(double x, double mu) {
    double ret;
    if (std::fabs(x - mu) < 0.1 * (x + mu)) {
        double d = x - mu;
        double v = d / (x + mu);
        double s1 = v * d;
        double s = std::numeric_limits<double>::quiet_NaN();
        double ej = 2.0 * x * v;
        v *= v;
        int j = 1;
        while (s1 != s) {
            s = s1;
            ej *= v;
            s1 = s + ej / ((j * 2) + 1);
            ++j;
        }
        ret = s1;
    } else {
        ret = x * std::log(x / mu) + mu - x;
    }
    return ret;
}

static double logBinomialProbability(int x, int n, double p, double q) {
    double ret;
    if (x == 0) {
        if (p < 0.1) {
            ret = -getDeviancePart(n, n * q) - n * p;
        } else {
            ret = n * std::log(q);
        }
    } else if (x == n) {
        if (q < 0.1) {
            ret = -getDeviancePart(n, n * p) - n * q;
        } else {
            ret = n * std::log(p);
        }
    } else {
        ret = getStirlingError(n) - getStirlingError(x) -
              getStirlingError(n - x) - getDeviancePart(x, n * p) -
              getDeviancePart(n - x, n * q);
        double f = (TWO_PI * x * (n - x)) / n;
        ret = -0.5 * std::log(f) + ret;
    }
    return ret;
}

// ============================================================================
// commons-math3 HypergeometricDistribution(populationSize, numberOfSuccesses, sampleSize).
// ============================================================================
struct Hypergeometric {
    int populationSize, numberOfSuccesses, sampleSize;
    int lower, upper;
    Hypergeometric(int pop, int succ, int samp)
        : populationSize(pop), numberOfSuccesses(succ), sampleSize(samp) {
        lower = std::max(0, sampleSize - (populationSize - numberOfSuccesses));
        upper = std::min(numberOfSuccesses, sampleSize);
    }
    double logProbability(int xx) const {
        if (xx < lower || xx > upper) return -std::numeric_limits<double>::infinity();
        double p = (double) sampleSize / (double) populationSize;
        double q = (double) (populationSize - sampleSize) / (double) populationSize;
        double p1 = logBinomialProbability(xx, numberOfSuccesses, p, q);
        double p2 = logBinomialProbability(sampleSize - xx, populationSize - numberOfSuccesses, p, q);
        // commons-math3 3.6.1 HypergeometricDistribution.logProbability: ret = p1 + p2 - p3 (normalized).
        double p3 = logBinomialProbability(sampleSize, populationSize, p, q);
        return p1 + p2 - p3;
    }
    double probability(int xx) const {
        double lp = logProbability(xx);
        return lp == -std::numeric_limits<double>::infinity() ? 0.0 : std::exp(lp);
    }
    double innerCumulativeProbability(int x0, int x1, int dx) const {
        double ret = probability(x0);
        while (x0 != x1) {
            x0 += dx;
            ret += probability(x0);
        }
        return ret;
    }
    double cumulativeProbability(int xx) const {
        if (xx < lower) return 0.0;
        if (xx >= upper) return 1.0;
        return innerCumulativeProbability(lower, xx, 1);
    }
    double upperCumulativeProbability(int xx) const {
        if (xx <= lower) return 1.0;
        if (xx > upper) return 0.0;
        return innerCumulativeProbability(upper, xx, -1);
    }
};

// ============================================================================
// UnirootZeroIn.zeroinC (Brent) - direct port.
// ============================================================================
static double zeroinC(double ax, double bx, const std::function<double(double)>& f, double tol) {
    double a, b, c;
    double fa, fb, fc;
    double EPSILON = std::numeric_limits<double>::epsilon(); // Math.ulp(1.0)
    a = ax; b = bx;
    fa = f(a); fb = f(b);
    c = a; fc = fa;
    for (;;) {
        double prev_step = b - a;
        double tol_act;
        double p, q, new_step;
        if (std::fabs(fc) < std::fabs(fb)) {
            a = b; b = c; c = a;
            fa = fb; fb = fc; fc = fa;
        }
        tol_act = 2 * EPSILON * std::fabs(b) + tol / 2.0;
        new_step = (c - b) / 2.0;
        if (std::fabs(new_step) <= tol_act || fb == 0.0) return b;
        if (std::fabs(prev_step) >= tol_act && std::fabs(fa) > std::fabs(fb)) {
            double t1, cb, t2;
            cb = c - b;
            if (a == c) {
                t1 = fb / fa;
                p = cb * t1;
                q = 1.0 - t1;
            } else {
                q = fa / fc;
                t1 = fb / fc;
                t2 = fb / fa;
                p = t2 * (cb * q * (q - t1) - (b - a) * (t1 - 1.0));
                q = (q - 1.0) * (t1 - 1.0) * (t2 - 1.0);
            }
            if (p > 0.0) q = -q;
            else p = -p;
            if (p < (0.75 * cb * q - std::fabs(tol_act * q) / 2.0) && p < std::fabs(prev_step * q / 2.0)) {
                new_step = p / q;
            }
        }
        if (std::fabs(new_step) < tol_act) {
            if (new_step > 0.0) new_step = tol_act;
            else new_step = -tol_act;
        }
        a = b; fa = fb;
        b += new_step;
        fb = f(b);
        if ((fb > 0 && fc > 0) || (fb < 0 && fc < 0)) {
            c = a; fc = fa;
        }
    }
}


// ============================================================================
// R mode: R 4.5 nmath dhyper/phyper (dbinom_raw, stirlerr, bd0), zeroin2 with the R early returns,
// long double sums (R's rsum uses LDOUBLE), and round(x, 5) (R >= 4.0.0 fround).
// ============================================================================
namespace rmath {

static const double M_LN_2PI_ = 1.837877066409345483560659472811;
static const double M_LN_SQRT_2PI_ = 0.918938533204672741780329736406;

static double stirlerr(double n) {
    const double S0 = 0.083333333333333333333, S1 = 0.00277777777777777777778,
        S2 = 0.00079365079365079365079365, S3 = 0.000595238095238095238095238,
        S4 = 0.0008417508417508417508417508, S5 = 0.0019175269175269175269175262,
        S6 = 0.0064102564102564102564102561, S7 = 0.029550653594771241830065352,
        S8 = 0.17964437236883057316493850, S9 = 1.3924322169059011164274315,
        S10 = 13.402864044168391994478957, S11 = 156.84828462600201730636509,
        S12 = 2193.1033333333333333333333, S13 = 36108.771253724989357173269,
        S14 = 691472.26885131306710839498, S15 = 15238221.539407416192283370,
        S16 = 382900751.39141414141414141, S17 = 10882266035.784391089015145;
    (void)S17;
    double nn;
    if (n <= 23.5) {
        nn = n + n;
        if (n <= 15 && (nn == (int) nn)) return EXACT_STIRLING_ERRORS[(int) nn];
        if (n <= 5.25) {
            if (n >= 1.) {
                double l_n = std::log(n);
                return std::lgamma(n) + n * (1 - l_n) + std::ldexp(l_n - M_LN_2PI_, -1);
            }
            return std::lgamma(n + 1.0) - (n + 0.5) * std::log(n) + n - M_LN_SQRT_2PI_;
        }
        nn = n * n;
        if (n > 12.8) return (S0-(S1-(S2-(S3-(S4-(S5 -S6/nn)/nn)/nn)/nn)/nn)/nn)/n;
        if (n > 12.3) return (S0-(S1-(S2-(S3-(S4-(S5-(S6 -S7/nn)/nn)/nn)/nn)/nn)/nn)/nn)/n;
        if (n > 8.9)  return (S0-(S1-(S2-(S3-(S4-(S5-(S6-(S7 -S8/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/n;
        if (n > 7.3)  return (S0-(S1-(S2-(S3-(S4-(S5-(S6-(S7-(S8-(S9 -S10/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/n;
        if (n > 6.6)  return (S0-(S1-(S2-(S3-(S4-(S5-(S6-(S7-(S8-(S9-(S10-(S11 -S12/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/n;
        if (n > 6.1)  return (S0-(S1-(S2-(S3-(S4-(S5-(S6-(S7-(S8-(S9-(S10-(S11-(S12-(S13 -S14/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/n;
        return (S0-(S1-(S2-(S3-(S4-(S5-(S6-(S7-(S8-(S9-(S10-(S11-(S12-(S13-(S14-(S15 -S16/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/nn)/n;
    }
    nn = n * n;
    if (n > 15.7e6) return S0 / n;
    if (n > 6180) return (S0 - S1/nn) / n;
    if (n > 205)  return (S0-(S1-S2/nn)/nn)/n;
    if (n > 86)   return (S0-(S1-(S2-S3/nn)/nn)/nn)/n;
    if (n > 27)   return (S0-(S1-(S2-(S3-S4/nn)/nn)/nn)/nn)/n;
    return (S0-(S1-(S2-(S3-(S4-S5/nn)/nn)/nn)/nn)/nn)/n;
}

static double bd0(double x, double np) {
    if (std::fabs(x - np) < 0.1 * (x + np)) {
        double v = (x - np) / (x + np);
        double s = (x - np) * v;
        if (std::fabs(s) < DBL_MIN) return s;
        double ej = 2 * x * v;
        v *= v;
        for (int j = 1; j < 1000; j++) {
            ej *= v;
            double s1 = s + ej / ((j << 1) + 1);
            if (s1 == s) return s1;
            s = s1;
        }
    }
    double lg = std::log(x / np);   // R >= 4.4: two-sided evaluation order
    return (x > np) ? x * (lg - 1) + np : x * lg + np - x;
}

// R >= 4.4 pow1p(x, y) = (1 + x)^y.
static double pow1p(double x, double y) {
    if (y == 0) return 1;
    if (y == std::trunc(y) && y >= 0 && y <= 4) {
        switch ((int) y) {
            case 1: return x + 1;
            case 2: return x * (x + 2) + 1;
            case 3: return x * (x * (x + 3) + 3) + 1;
            case 4: return x * (x * (x * (x + 4) + 6) + 4) + 1;
        }
    }
    double xp1 = x + 1;
    if (xp1 - 1 == x) return std::pow(xp1, y);
    if (std::fabs(x) > 0.5) return std::pow(xp1, y);
    return std::exp(y * std::log1p(x));
}

// dbinom_raw (R 4.5), both log and natural scale.
static double dbinomRaw(double x, double n, double p, double q, bool giveLog) {
    const double d0 = giveLog ? -INFINITY : 0.0, d1 = giveLog ? 0.0 : 1.0;
    if (p == 0) return (x == 0) ? d1 : d0;
    if (q == 0) return (x == n) ? d1 : d0;
    if (x == 0) {
        if (n == 0) return d1;
        if (p > q) return giveLog ? n * std::log(q) : std::pow(q, n);
        return giveLog ? n * std::log1p(-p) : pow1p(-p, n);
    }
    if (x == n) {
        if (p > q) return giveLog ? n * std::log1p(-q) : pow1p(-q, n);
        return giveLog ? n * std::log(p) : std::pow(p, n);
    }
    if (x < 0 || x > n) return d0;
    double lc = stirlerr(n) - stirlerr(x) - stirlerr(n - x) - bd0(x, n * p) - bd0(n - x, n * q);
    double lf = M_LN_2PI_ + std::log(x) + std::log1p(-x / n);
    double v = lc - 0.5 * lf;
    return giveLog ? v : std::exp(v);
}

static double dhyper(double x, double r, double b, double n, bool giveLog) {
    if (n < x || r < x || n - x > b) return giveLog ? -INFINITY : 0.0;
    if (n == 0) return (x == 0) ? (giveLog ? 0.0 : 1.0) : (giveLog ? -INFINITY : 0.0);
    double p = n / (r + b);
    double q = (r + b - n) / (r + b);
    double p1 = dbinomRaw(x, r, p, q, giveLog);
    double p2 = dbinomRaw(n - x, b, p, q, giveLog);
    double p3 = dbinomRaw(n, r + b, p, q, giveLog);
    return giveLog ? p1 + p2 - p3 : p1 * p2 / p3;
}

// phyper: pdhyper + the tail swap, R_DT_* / R_D_Lval conventions, log_p = FALSE.
static double pdhyper(double x, double NR, double NB, double n) {
    long double sum = 0, term = 1;
    while (x > 0 && term >= DBL_EPSILON * sum) {
        term *= x * (NB - n + x) / (n + 1 - x) / (NR + 1 - x);
        sum += term;
        x--;
    }
    double ss = (double) sum;
    return 1 + ss;
}

static double phyper(double x, double NR, double NB, double n, bool lowerTail) {
    x = std::floor(x + 1e-7);
    if (x * (NR + NB) > n * NR) {
        double oldNB = NB;
        NB = NR; NR = oldNB;
        x = n - x - 1;
        lowerTail = !lowerTail;
    }
    if (x < 0 || x < n - NB) return lowerTail ? 0.0 : 1.0;
    if (x >= NR || x >= n) return lowerTail ? 1.0 : 0.0;
    double d = dhyper(x, NR, NB, n, false);
    if (d == 0.) return lowerTail ? 0.0 : 1.0;
    double pd = pdhyper(x, NR, NB, n);
    double v = d * pd;
    return lowerTail ? v : (0.5 - v + 0.5);
}

// R >= 4.0.0 fround(x, 5) for finite x >= 0 (sign handled by caller); "long double free" algorithm:
// pick the closer of floor(x*1e5)/1e5 and ceil(x*1e5)/1e5, ties to the even multiple.
static double fround5(double x) {
    if (x == 0.0 || !std::isfinite(x)) return x;
    if (x < 0) return -fround5(-x);
    // R: if (dig > DBL_DIG - ceil(log10(x))) return x   (x already has <= 15 significant digits)
    if (5 + (int) std::ceil(std::log10(x)) > 15) return x;
    double x10 = 1e5 * x, i10 = std::floor(x10);
    double xd = i10 / 1e5, xu = std::ceil(x10) / 1e5;
    double du = xu - x, dd = x - xd;
    bool even = std::fmod(i10, 2.0) == 0.0;
    return (dd < du || (even && dd == du)) ? xd : xu;
}

// R_zeroin2 (zeroin.c) as called by uniroot(): f(lower), f(upper) supplied, maxit = 1000.
template <class F>
static double zeroin2(double ax, double bx, double fa, double fb, F&& f, double tol) {
    double a = ax, b = bx, c = a, fc = fa;
    int maxit = 1000 + 1;
    const double EPS = DBL_EPSILON;
    if (fa == 0.0) return a;
    if (fb == 0.0) return b;
    while (maxit--) {
        double prev_step = b - a, p, q;
        if (std::fabs(fc) < std::fabs(fb)) {
            a = b; b = c; c = a;
            fa = fb; fb = fc; fc = fa;
        }
        double tol_act = 2 * EPS * std::fabs(b) + tol / 2;
        double new_step = (c - b) / 2;
        if (std::fabs(new_step) <= tol_act || fb == 0.0) return b;
        if (std::fabs(prev_step) >= tol_act && std::fabs(fa) > std::fabs(fb)) {
            double t1, cb = c - b, t2;
            if (a == c) {
                t1 = fb / fa;
                p = cb * t1;
                q = 1.0 - t1;
            } else {
                q = fa / fc; t1 = fb / fc; t2 = fb / fa;
                p = t2 * (cb * q * (q - t1) - (b - a) * (t1 - 1.0));
                q = (q - 1.0) * (t1 - 1.0) * (t2 - 1.0);
            }
            if (p > 0) q = -q; else p = -p;
            if (p < (0.75 * cb * q - std::fabs(tol_act * q) / 2) && p < std::fabs(prev_step * q / 2))
                new_step = p / q;
        }
        if (std::fabs(new_step) < tol_act) new_step = (new_step > 0) ? tol_act : -tol_act;
        a = b; fa = fb;
        b += new_step; fb = f(b);
        if ((fb > 0 && fc > 0) || (fb < 0 && fc < 0)) { c = a; fc = fa; }
    }
    return b;
}

// fisher.test(2x2) internals. support[i] = lo + i.
struct Ctx {
    int lo, hi, x;
    const std::vector<double>* logdc;
    std::vector<double> scratch;
};

// dnhyper(ncp) into c.scratch: exp(d - max(d)) / sum(d), sum in long double.
static void dnhyper(Ctx& c, double ncp) {
    const std::vector<double>& ld = *c.logdc;
    size_t sz = ld.size();
    std::vector<double>& d = c.scratch;
    d.resize(sz);
    double lg = std::log(ncp);
    double mx = -INFINITY;
    for (size_t i = 0; i < sz; ++i) {
        d[i] = ld[i] + lg * (double) (c.lo + (int) i);
        if (d[i] > mx) mx = d[i];
    }
    long double s = 0;
    for (size_t i = 0; i < sz; ++i) { d[i] = std::exp(d[i] - mx); s += d[i]; }
    double sd = (double) s;
    for (size_t i = 0; i < sz; ++i) d[i] /= sd;
}

static double mnhyper(Ctx& c, double ncp) {
    if (ncp == 0) return (double) c.lo;
    if (std::isinf(ncp)) return (double) c.hi;
    dnhyper(c, ncp);
    long double s = 0;
    for (size_t i = 0; i < c.scratch.size(); ++i) s += (double) (c.lo + (int) i) * c.scratch[i];
    return (double) s;
}

} // namespace rmath

// ============================================================================
// FisherExact
// ============================================================================
namespace {
    // support is the contiguous range [lo..hi]; index i corresponds to value lo+i.
    // dnhyper(ncp): the non-central hypergeometric density on the support, normalized.
    // OpenJDK DoubleStream.sum(): Collectors.sumWithCompensation + computeFinalSum (JDK 17+: sum - comp).
    // Java's FisherExact.dnhyper/mnhyper (FisherExact.java:112,129) use it, so a plain loop differs in the last ulp.
    struct JavaStreamSum {
        double sum = 0.0, comp = 0.0, simple = 0.0;
        void add(double v) {
            double tmp = v - comp;
            double velvel = sum + tmp;
            comp = (velvel - sum) - tmp;
            sum = velvel;
            simple += v;
        }
        double result() const {
            double tmp = sum - comp;
            return (std::isnan(tmp) && std::isinf(simple)) ? simple : tmp;
        }
    };
    std::vector<double> dnhyper(const std::vector<double>& logdc, int lo, int hi, double ncp) {
        int sz = hi - lo + 1;
        std::vector<double> result(sz);
        double logncp = std::log(ncp);
        for (int i = 0; i < sz; ++i) result[i] = logdc[i] + logncp * (lo + i);
        double maxResult = result[0];
        for (int i = 1; i < sz; ++i) if (result[i] > maxResult) maxResult = result[i];
        JavaStreamSum acc;
        for (int i = 0; i < sz; ++i) { result[i] = std::exp(result[i] - maxResult); acc.add(result[i]); }
        double sum = acc.result();
        for (int i = 0; i < sz; ++i) result[i] /= sum;
        return result;
    }
    double mnhyper(const std::vector<double>& logdc, int lo, int hi, double ncp) {
        if (ncp == 0) return (double) lo;
        if (std::isinf(ncp)) return (double) hi;
        std::vector<double> d = dnhyper(logdc, lo, hi, ncp);
        JavaStreamSum acc;
        for (int i = 0; i < (int)d.size(); ++i) acc.add((double)(lo + i) * d[i]);
        return acc.result();
    }
}

FisherExact::FisherExact(int refFwd, int refRev, int altFwd, int altRev, bool rMode_) : rMode(rMode_) {
    m = refFwd + refRev;
    n = altFwd + altRev;
    k = refFwd + altFwd;
    x = refFwd;
    lo = std::max(0, k - n);
    hi = std::min(k, m);

    if (rMode) {
        // fisher.test: logdc <- dhyper(support, m, n, k, log = TRUE); two-sided p-value from dnhyper(1).
        int sz0 = hi - lo + 1;
        logdc.resize(sz0);
        for (int i = 0; i < sz0; ++i) logdc[i] = rmath::dhyper(lo + i, m, n, k, true);
        rmath::Ctx c{lo, hi, x, &logdc, {}};
        rmath::dnhyper(c, 1.0);
        const std::vector<double>& d = c.scratch;
        double pivot = d[x - lo] * (1 + 1e-7);
        long double sum = 0, mu = 0;
        for (int i = 0; i < sz0; ++i) {
            if (d[i] <= pivot) sum += d[i];
            mu += (double) (lo + i) * d[i];
        }
        pvalueTwoSided = (double) sum;
        mu1 = (double) mu;
        return;
    }

    // logdcDhyper: density of central hypergeometric on the support, rounded to 7 decimals.
    int sz = hi - lo + 1;
    logdc.resize(sz);
    for (int i = 0; i < sz; ++i) {
        int element = lo + i;
        if (m + n == 0) { logdc[i] = 0.0; continue; }
        Hypergeometric dhyper(m + n, m, k);
        double value = dhyper.logProbability(element);
        if (std::isnan(value)) value = 0.0;
        logdc[i] = roundHalfEven(7, value);
    }

    // calculatePValue: two-sided.
    double relErr = 1 + 1E-7;
    std::vector<double> d = dnhyper(logdc, lo, hi, 1.0);
    double sum = 0.0;
    double pivot = d[x - lo] * relErr;
    for (double el : d) if (el <= pivot) sum += el;
    pvalueTwoSided = sum;
}

// round_as_r: round(value * 1e5) half-even / 1e5, snapping to 0/1.
static double round_as_r(double value) {
    static const double RESULT_ROUND_R = 1E5;
    value = roundHalfEven(0, value * RESULT_ROUND_R);
    value = value / RESULT_ROUND_R;
    value = value == 0.0 ? 0 : (value == 1.0 ? 1 : value);
    return value;
}

double FisherExact::getPValue() const {
    if (rMode) return rmath::fround5(pvalueTwoSided);
    return round_as_r(pvalueTwoSided);
}

// One-sided p-values summed over the NORMALIZED central hypergeometric density (dnhyper), the same
// distribution the two-sided uses. The raw Hypergeometric struct probabilities are unnormalized
// (commons-math binomial-product form), so summing them directly under-counts the tail; normalizing
// first recovers the exact hypergeometric CDF that VarDictJava's pnhyper reports.
double FisherExact::getPValueLess() const {
    if (rMode) return rmath::fround5(rmath::phyper(x, m, n, k, true));
    if (m + n == 0) return round_as_r(1.0);
    std::vector<double> d = dnhyper(logdc, lo, hi, 1.0);
    double sum = 0.0;
    for (int i = 0; i < (int)d.size(); ++i) if (lo + i <= x) sum += d[i];
    return round_as_r(sum);
}
double FisherExact::getPValueGreater() const {
    if (rMode) return rmath::fround5(rmath::phyper(x - 1, m, n, k, false));
    if (m + n == 0) return round_as_r(1.0);
    std::vector<double> d = dnhyper(logdc, lo, hi, 1.0);
    double sum = 0.0;
    for (int i = 0; i < (int)d.size(); ++i) if (lo + i >= x) sum += d[i];
    return round_as_r(sum);
}

// R's mle(x) inside fisher.test().
double FisherExact::mleR() const {
    const double eps = DBL_EPSILON;
    if (x == lo) return 0.0;
    if (x == hi) return INFINITY;
    rmath::Ctx c{lo, hi, x, &logdc, {}};
    double tol = std::pow(eps, 0.25);
    if (mu1 > x) {
        auto f = [&](double t) { return rmath::mnhyper(c, t) - x; };
        return rmath::zeroin2(0, 1, f(0.0), mu1 - x, f, tol);
    } else if (mu1 < x) {
        auto f = [&](double t) { return rmath::mnhyper(c, 1.0 / t) - x; };
        return 1.0 / rmath::zeroin2(eps, 1, f(eps), mu1 - x, f, tol);
    }
    return 1.0;
}

// mle(x): conditional MLE for the odds ratio.
static double mle(const std::vector<double>& logdc, int lo, int hi, int x) {
    double eps = std::numeric_limits<double>::epsilon(); // Math.ulp(1.0)
    if (x == lo) return 0.0;
    if (x == hi) return std::numeric_limits<double>::infinity();
    double mu = mnhyper(logdc, lo, hi, 1.0);
    double root;
    double tol = std::pow(eps, 0.25);
    if (mu > x) {
        auto f = [&](double t) { return mnhyper(logdc, lo, hi, t) - x; };
        root = zeroinC(0, 1, f, tol);
    } else if (mu < x) {
        auto f = [&](double t) { return mnhyper(logdc, lo, hi, 1.0 / t) - x; };
        root = 1.0 / zeroinC(eps, 1, f, tol);
    } else {
        root = 1.0;
    }
    return root;
}

// String.valueOf(double) for round_as_r outputs (N/1e5 in normal range): shortest decimal,
// which for these values equals the 5-decimal form with trailing zeros stripped.
static std::string formatOddRatioValue(double v) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.5f", v);
    std::string s(buf);
    // strip trailing zeros (keep the decimal digits Java's shortest repr would keep)
    size_t last = s.find_last_not_of('0');
    if (s[last] == '.') last++; // keep one digit after dot -> "x.0" (Java never emits a bare "x.")
    s.erase(last + 1);
    return s;
}

// R's write.table(scipen = 999) of a double: at most 15 significant digits, fixed notation.
static std::string formatR15(double v) {
    if (v == 0) return "0";
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.14e", v);
    char* e = std::strchr(buf, 'e');
    int exp10 = std::atoi(e + 1);
    int nsig = 15;
    for (char* p = e - 1; p > buf && *p == '0'; --p) --nsig;
    if (nsig < 1) nsig = 1;
    int dec = std::max(0, nsig - 1 - exp10);
    std::snprintf(buf, sizeof(buf), "%.*f", dec, v);
    return buf;
}

std::string FisherExact::getOddRatio() const {
    if (rMode) {
        double est = mleR();
        if (std::isinf(est)) return "Inf";
        return formatR15(rmath::fround5(est));
    }
    double oddRatio = mle(logdc, lo, hi, x);
    if (std::isinf(oddRatio)) return "Inf";
    // value == Math.round(value): integral -> DecimalFormat("0")
    if (oddRatio == std::floor(oddRatio + 0.5)) {
        char buf[64];
        std::snprintf(buf, sizeof(buf), "%.0f", oddRatio);
        return buf;
    }
    return formatOddRatioValue(round_as_r(oddRatio));
}

} // namespace vardict
