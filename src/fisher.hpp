#pragma once
#include <string>
#include <vector>

namespace vardict {

// Port of data/fishertest/FisherExact.java (+ the commons-math3 HypergeometricDistribution and
// SaddlePointExpansion it depends on, and UnirootZeroIn). Two-sided Fisher exact test on the
// 2x2 strand table (refFwd,refRev,altFwd,altRev), matching R's fisher.test as VarDict reimplements it.
class FisherExact {
public:
    // rMode=false: VarDictJava's FisherExact (--fisher output). rMode=true: R's fisher.test exactly
    // (dhyper/phyper from nmath, long-double sums, round(x,5)), as used by teststrandbias.R and
    // testsomatic.R on the --vcf path.
    FisherExact(int refFwd, int refRev, int altFwd, int altRev, bool rMode = false);
    double getPValue() const;      // two-sided p-value, rounded as R (5 decimals)
    double getPValueLess() const;    // one-sided P(X <= x), rounded as R
    double getPValueGreater() const; // one-sided P(X >= x), rounded as R
    std::string getOddRatio() const; // conditional MLE odds ratio, formatted as VarDict prints it

private:
    double mleR() const;
    int m, n, k, x;
    int lo, hi;
    bool rMode = false;
    double pvalueTwoSided = 0;
    double mu1 = 0;            // rMode: mnhyper(1)
    std::vector<double> logdc; // stored on the support [lo..hi]
};

} // namespace vardict
