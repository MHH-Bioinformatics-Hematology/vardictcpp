#include "tovars.hpp"
#include "util.hpp"
#include "verbose.hpp"
#include <algorithm>
#include <cmath>

namespace vardict {

// VarDict strand-bias flag (data/VariationUtils.strandBias). 0 = one strand only / too few,
// 1 = biased, 2 = both strands well represented.
static int strandBias(int fwd, int rev, int minBiasReads, double bias) {
    if (fwd + rev <= 12) {
        return (fwd * rev > 0) ? 2 : 0;   // Java: forwardCount * reverseCount > 0 (two negatives count)
    }
    double tot = fwd + rev;
    bool ok = (fwd / tot >= bias) && (rev / tot >= bias) && fwd >= minBiasReads && rev >= minBiasReads;
    return ok ? 2 : 1;
}

// Ports ToVarsBuilder's complex-descriptor decoding (lines 765-846): AMP_ATGC "&([ATGC]+)",
// HASH_GROUP_CARET_GROUP "#(.+)\\^(.+)" and CARET_ATGNC "\\^([ATGNC]+)". Turns a raw CigarParser
// complex description (e.g. insertion "+A&CT", deletion "-2&AC^G#TT") into the realized
// refallele/varallele plus adjusted start/end positions, mirroring VarDictJava byte-for-byte.
// `descriptionString` is the original allele; refallele/varallele are seeded by the caller.
static void applyComplexGrammar(const std::string& descriptionString, Reference& ref,
                                std::string& refallele, std::string& varallele,
                                int& startPos, int& endPos, std::string& genotype1current) {
    auto joinRefLocal = [&](int from, int to) {
        std::string r; for (int i = from; i <= to; ++i) if (ref.has(i)) r += ref.at(i); return r;
    };
    // First "&([ATGC]+)" group in s (>=1 ATGC after '&'); empty string == no match.
    auto ampGroup = [](const std::string& s) -> std::string {
        auto amp = s.find('&'); if (amp == std::string::npos) return "";
        std::string g;
        for (size_t i = amp + 1; i < s.size(); ++i) { char c = s[i]; if (c=='A'||c=='T'||c=='G'||c=='C') g += c; else break; }
        return g;
    };
    auto eraseFirst = [](std::string& s, char c) { auto p = s.find(c); if (p != std::string::npos) s.erase(p, 1); };

    // AMP_ATGC: variant followed by matched reference sequence.
    std::string extra = ampGroup(descriptionString);
    if (!extra.empty()) {
        eraseFirst(varallele, '&');
        std::string tch = joinRefLocal(endPos + 1, endPos + (int)extra.size());
        refallele += tch; genotype1current += tch; endPos += (int)extra.size();
        std::string vextra = ampGroup(varallele);
        if (!vextra.empty()) {
            eraseFirst(varallele, '&');
            std::string tch2 = joinRefLocal(endPos + 1, endPos + (int)vextra.size());
            refallele += tch2; genotype1current += tch2; endPos += (int)vextra.size();
        }
        if (!descriptionString.empty() && descriptionString[0] == '+') {
            if (!refallele.empty()) refallele = refallele.substr(1);
            if (!varallele.empty()) varallele = varallele.substr(1);
            startPos++;
        }
    }

    // HASH_GROUP_CARET_GROUP "#(.+)\\^(.+)": short matched sequence + indel tail. Greedy group(1)
    // runs from the first '#' to the LAST '^'.
    {
        auto hp = descriptionString.find('#');
        auto cp = descriptionString.rfind('^');
        if (hp != std::string::npos && cp != std::string::npos && cp > hp + 1 && cp + 1 < descriptionString.size()) {
            std::string matchedSequence = descriptionString.substr(hp + 1, cp - (hp + 1));
            std::string tail = descriptionString.substr(cp + 1);
            endPos += (int)matchedSequence.size();
            refallele += joinRefLocal(endPos - (int)matchedSequence.size() + 1, endPos);
            int d = 0; size_t z = 0; while (z < tail.size() && isdigit((unsigned char)tail[z])) { d = d*10 + (tail[z]-'0'); z++; }
            if (z > 0) { refallele += joinRefLocal(endPos + 1, endPos + d); endPos += d; }
            eraseFirst(varallele, '#');
            auto vc = varallele.find('^');
            if (vc != std::string::npos) { size_t e = vc + 1; while (e < varallele.size() && isdigit((unsigned char)varallele[e])) e++; varallele.erase(vc, e - vc); }
        }
    }

    // CARET_ATGNC "\\^([ATGNC]+)": deletion followed directly by insertion.
    {
        auto cp = descriptionString.find('^');
        if (cp != std::string::npos && cp + 1 < descriptionString.size()) {
            char c = descriptionString[cp + 1];
            if (c=='A'||c=='T'||c=='G'||c=='N'||c=='C') { auto vc = varallele.find('^'); if (vc != std::string::npos) varallele.erase(vc, 1); }
        }
    }
}

// ToVarsBuilder.java:833-837: when the description matches HASH_GROUP_CARET_GROUP "#(.+)\\^(.+)",
// genotype1current and genotype2 get replaceFirst("#","m") then replaceFirst("\\^","i") before the
// later global cleanup (& and # removed, ^ -> i).
static void hashCaretGenotype(const std::string& descriptionString, std::string& g1, std::string& g2) {
    auto hp = descriptionString.find('#');
    auto cp = descriptionString.rfind('^');
    if (hp == std::string::npos || cp == std::string::npos || !(cp > hp + 1 && cp + 1 < descriptionString.size())) return;
    for (std::string* g : {&g1, &g2}) {
        auto h = g->find('#'); if (h != std::string::npos) (*g)[h] = 'm';
        auto c = g->find('^'); if (c != std::string::npos) (*g)[c] = 'i';
    }
}

// CRISPR mode (-J): move an indel toward the cutting site (ToVarsBuilder.java:849-905). Runs on the final
// alleles/positions of every variant just before the flanking sequences are cut, using the MSI shift3.
static std::string classifyType(const std::string& ref, const std::string& alt);
static void crisprAdjust(const Config& cfg, Reference& ref, Variant& v) {
    const int cutSite = cfg.crisprCuttingSite;
    if (cutSite == 0) return;
    std::string& refallele = v.refallele; std::string& varallele = v.varallele;
    if (refallele.size() > 1 && varallele.size() > 1) {        // fix 5' for complex; adjComplex takes the 3'
        size_t n = 0;
        while (refallele.size() > n + 1 && varallele.size() > n + 1 && refallele[n] == varallele[n]) n++;
        if (n != 0) { v.startPosition += (int)n; refallele = refallele.substr(n); varallele = varallele.substr(n); }
    }
    if (refallele.size() != varallele.size() && !refallele.empty() && !varallele.empty() && refallele[0] == varallele[0]) {
        int startPosition = v.startPosition, endPosition = v.endPosition;
        if (!(startPosition == cutSite || endPosition == cutSite)) {
            int n = 0;
            const int shift3 = v.shift3;
            int dis = std::min(std::abs(cutSite - startPosition), std::abs(cutSite - endPosition));
            if (startPosition < cutSite) {
                while (startPosition + n < cutSite && n < shift3 && endPosition + n != cutSite) n++;
                if (std::abs(startPosition + n - cutSite) > dis && std::abs(endPosition + n - cutSite) > dis) n = 0;
            }
            if (endPosition < cutSite && n == 0) {
                if (std::abs(endPosition - cutSite) <= std::abs(startPosition - cutSite))
                    while (endPosition + n < cutSite && n < shift3) n++;
            }
            if (n > 0) {
                startPosition += n; endPosition += n;
                refallele.clear();
                for (int i = startPosition; i <= endPosition; ++i) refallele += ref.has(i) ? ref.at(i) : '?';
                std::string tva;
                if (refallele.size() < varallele.size()) {      // insertion: rotate the inserted sequence
                    tva = varallele.substr(1);
                    if (tva.size() > 1) {
                        size_t ttn = (size_t)n % tva.size();
                        if (ttn != 0) tva = tva.substr(ttn) + tva.substr(0, ttn);
                    }
                }
                varallele = std::string(1, ref.has(startPosition) ? ref.at(startPosition) : '?') + tva;
                v.startPosition = startPosition; v.endPosition = endPosition;
            }
            v.crispr = n;
        }
    }
    v.vartype = classifyType(v.refallele, v.varallele);   // vartype is derived after ToVarsBuilder (SimplePostProcessModule:83)
}

// Variant.adjComplex (SimplePostProcessModule): trim the shared 5' prefix and 3' suffix of a Complex
// variant's ref/alt (keeping >= 1 base each side), shifting start/end and the flanking sequences.
// Applied to Complex variants only, exactly as VarDictJava's post-processing does.
static void adjComplexVar(Variant& v) {
    std::string refAllele = v.refallele;
    std::string varAllele = v.varallele;
    if (!varAllele.empty() && varAllele[0] == '<') return;
    int n = 0;
    while ((int)refAllele.size() - n > 1 && (int)varAllele.size() - n > 1 &&
           refAllele[n] == varAllele[n]) n++;
    if (n > 0) {
        v.startPosition += n;
        v.refallele = substr(refAllele, n);
        v.varallele = substr(varAllele, n);
        v.leftseq += substr(refAllele, 0, n);
        v.leftseq = substr(v.leftseq, n);
    }
    refAllele = v.refallele;
    varAllele = v.varallele;
    n = 1;
    while ((int)refAllele.size() - n > 0 && (int)varAllele.size() - n > 0 &&
           substr(refAllele, -n, 1) == substr(varAllele, -n, 1)) n++;
    if (n > 1) {
        v.endPosition -= n - 1;
        v.refallele = substr(refAllele, 0, 1 - n);
        v.varallele = substr(varAllele, 0, 1 - n);
        v.rightseq = substr(refAllele, 1 - n, n - 1) + substr(v.rightseq, 0, 1 - n);
    }
}

// Port of variations/Variant.java isGoodVar for the simple single-sample path. Reference-allele
// stats (hicnt, mean mapping quality) are passed in from the position's ref accumulator. MSI columns
// default to 0 until findMSI is ported, so the two MSI gates are inactive (matches a no-MSI position).
static bool isGoodVar(const Config& c, const Variant& v, int refHicnt, double refMeanMapq,
                      const std::set<std::string>& splice) {
    if (v.refallele.empty()) return false;
    if (v.frequency < c.freq || v.hicnt < c.minReads ||
        v.pmean < c.readPosFilter || v.qmean < c.goodq) {
        return false;
    }
    if (refHicnt > c.minReads && v.frequency < 0.25) {
        double d = v.mapq + (double)v.refallele.size() + (double)v.varallele.size();
        double f = (1 + d) / (refMeanMapq + 1);
        if ((d - 2 < 5 && refMeanMapq > 20) || f < 0.25) return false;
    }
    // A deletion whose coordinates exactly match a recorded splice junction is an intron, not a variant.
    if (v.vartype == "Deletion" &&
        splice.count(std::to_string(v.startPosition) + "-" + std::to_string(v.endPosition))) return false;
    if (v.qratio < c.qratio) return false;
    if (v.frequency > 0.30) return true;
    if (v.mapq < c.mapqMin) return false;
    if (v.msi >= 15 && v.frequency <= c.monomerMsiFrequency && v.msint == 1) return false;
    if (v.msi >= 12 && v.frequency <= c.nonMonomerMsiFrequency && v.msint > 1) return false;
    if (v.bias == "2;1" && v.frequency < 0.20) {
        if (v.vartype == "SNV" || (v.refallele.size() < 3 && v.varallele.size() < 3)) return false;
    }
    return true;
}

// Port of ToVarsBuilder.findMSI. tseq1 = left ref window ending at/after the variant, tseq2 = right
// ref window. Returns {msi count, shift3, microsatellite-unit length}. Repeat counting is done
// directly (alleles are ACGTN) rather than via regex, matching ((unit)+)$ on tseq1 and ^((unit)+) on tseq2.
struct MSIResult { double msi; int shift3; int msintLen; };
static MSIResult findMSI(const std::string& tseq1, const std::string& tseq2, const std::string& left = "") {
    int nmsi = 1;
    double msicnt = 0;
    std::string maxmsi;
    while (nmsi <= (int)tseq1.size() && nmsi <= 6) {
        std::string unit = tseq1.substr(tseq1.size() - nmsi); // substr(tseq1, -nmsi)
        // trailing repeats of `unit`; when `left` is given, count over (left + tseq1) as VarDict does.
        std::string b = left.empty() ? tseq1 : (left + tseq1);
        int t1 = 0;
        while ((int)b.size() - (t1 + 1) * nmsi >= 0 &&
               b.compare(b.size() - (t1 + 1) * nmsi, nmsi, unit) == 0) t1++;
        double curmsi = (double)(t1 * nmsi) / nmsi;
        // leading repeats of `unit` in tseq2
        int t2 = 0;
        while ((t2 + 1) * nmsi <= (int)tseq2.size() &&
               tseq2.compare(t2 * nmsi, nmsi, unit) == 0) t2++;
        curmsi += (double)(t2 * nmsi) / nmsi;
        if (curmsi > msicnt) { maxmsi = unit; msicnt = curmsi; }
        nmsi++;
    }
    std::string tseq = tseq1 + tseq2;
    int shift3 = 0;
    while (shift3 < (int)tseq2.size() && tseq[shift3] == tseq2[shift3]) shift3++;
    return { msicnt, shift3, (int)maxmsi.size() };
}

// Round to 4 decimals with round-half-to-even (matches Java Utils.roundHalfEven("0.0000", x));
// %.4f uses the default IEEE round-to-nearest-even. VarDict stores the *rounded* frequency in
// createVariant BEFORE the position-level `maxfreq <= freq` filter, so a variant at 3/299 = 0.010033
// rounds to 0.0100 and is dropped; comparing the unrounded value would wrongly keep it.
static double roundN(double x, int n) {
    char buf[40];
    std::snprintf(buf, sizeof(buf), "%.*f", n, x);
    return std::atof(buf);
}
static double round4(double x) { return roundN(x, 4); }

// isGoodVar in Java tests the *stored* (rounded) pmean/qmean/mapq/msi and referenceVar.meanMappingQuality
// (ToVarsBuilder rounds HALF_EVEN before storing: pmean/qmean/mapq to 1 dp, msi to 3 dp). Round the
// filter probe the same way so boundary rows (e.g. qmean 22.46 -> 22.5) match Java's keep/drop decision.
static void roundProbeForFilter(Variant& probe) {
    probe.frequency = round4(probe.frequency);
    probe.pmean = roundN(probe.pmean, 1);
    probe.qmean = roundN(probe.qmean, 1);
    probe.mapq  = roundN(probe.mapq, 1);
    probe.msi   = roundN(probe.msi, 3);
}

// Patterns.ANY_SV = "<(...)>": ToVarsBuilder.java:951 drops every variant whose alt allele contains such an
// SV tag when --nosv/-U is set (after the realignment code has already run, as in Java).
static bool hasAnySV(const std::string& alt) {
    for (size_t i = alt.find('<'); i != std::string::npos; i = alt.find('<', i + 1))
        if (i + 4 < alt.size() + 0 && alt[i + 4] == '>') return true;
    return false;
}

// Port of Variant.varType() (classify by realized ref/alt alleles, not the raw description).
static std::string classifyType(const std::string& ref, const std::string& alt) {
    if (ref == alt && ref.size() == 1) return "";
    if (ref.size() == 1 && alt.size() == 1) return "SNV";
    if (!alt.empty() && (alt.front() == '<' || alt[0] == '+' || alt[0] == '-')) {
        if (alt[0] == '+') return "Insertion";
        if (alt[0] == '-') return "Deletion";
        // <DEL>/<DUP>/<INV>: Variant.varType extracts the 3-letter type between the angle brackets.
        if (alt.size() >= 3 && alt.back() == '>') return alt.substr(1, alt.size() - 2);
        return alt;
    }
    if (ref.empty() || alt.empty()) return "Complex";
    if (ref[0] != alt[0]) return "Complex";
    if (ref.size() == 1 && alt.size() > 1 && alt.compare(0, ref.size(), ref) == 0) return "Insertion";
    if (ref.size() > 1 && alt.size() == 1 && ref.compare(0, alt.size(), alt) == 0) return "Deletion";
    return "Complex";
}


// -D (Configuration.debug): the DEBUG column. ToVarsBuilder.createVariant / createInsertion append one
// Variant.debugVariantsContent entry per allele with at least one read (non-insertions in sorted key order,
// then insertions prefixed with "I"); constructDebugLines joins them with " & " and every variant at the
// position carries the same string. The per-allele numbers are the values Java stores on the Variant at
// that moment (pre-position-filter, bias flag without the reference part).
static std::string javaDF(const char* pat, double v) { char b[64]; std::snprintf(b, sizeof(b), pat, v); return b; }
static std::string debugContent(const Config& cfg, const std::string& n, const Variation& v, int ttcov, int hicov) {
    int fwd = v.varsCountOnForward, rev = v.varsCountOnReverse;
    const int mb = cfg.minBiasReads == 0 ? 2 : cfg.minBiasReads;
    double freq = roundN((double)v.varsCount / ttcov, 4);
    double meanPos = roundN(v.meanPosition / v.varsCount, 1);
    double vqual = roundN(v.meanQuality / v.varsCount, 1);
    double mq = roundN(v.meanMappingQuality / (double)v.varsCount, 1);
    double hifreq = hicov > 0 ? v.highQualityReadsCount / (double)hicov : 0;
    double ratio = v.highQualityReadsCount / (v.lowQualityReadsCount != 0 ? (double)v.lowQualityReadsCount : 0.5);
    return n + ":" + std::to_string(fwd + rev) + ":F-" + std::to_string(fwd) + ":R-" + std::to_string(rev)
         + ":" + javaDF("%.4f", freq) + ":" + std::to_string(strandBias(fwd, rev, mb, cfg.bias))
         + ":" + javaDF("%.1f", meanPos) + ":" + (v.pstd ? "1" : "0") + ":" + javaDF("%.1f", vqual)
         + ":" + (v.qstd ? "1" : "0") + ":" + javaDF("%.4f", hifreq) + ":" + javaDF("%.1f", mq)
         + ":" + javaDF("%.3f", ratio);
}

static std::string buildDebugString(const Config& cfg, const VariationData& vd, int position,
                                    int totalCov, int hicov) {
    std::string out;
    auto add = [&](const std::string& s) { if (!out.empty()) out += " & "; out += s; };
    const VarMap& alleleMap = vd.nonInsertionVariants.at(position);
    for (const auto& [al, v] : alleleMap) {                       // std::map == Collections.sort(keys)
        if (v.varsCount == 0) continue;
        int ttcov = totalCov;
        if (v.varsCount > totalCov && v.extracnt > 0 && v.varsCount - totalCov < v.extracnt) ttcov = v.varsCount;
        add(debugContent(cfg, al, v, ttcov, hicov));
    }
    auto insIt = vd.insertionVariants.find(position);
    if (insIt != vd.insertionVariants.end()) {
        auto c1it = vd.refCoverage.find(position + 1);
        int runningCov = totalCov, insHicov = hicov;
        for (const auto& [al, v] : insIt->second) {
            if (v.varsCount == 0) continue;
            if (al.find('&') != std::string::npos && c1it != vd.refCoverage.end()) runningCov = c1it->second;
            int ttcov = runningCov;
            if (v.varsCount > runningCov && v.extracnt != 0 && v.varsCount - runningCov < v.extracnt) ttcov = v.varsCount;
            if (ttcov < v.varsCount) {
                ttcov = v.varsCount;
                if (c1it != vd.refCoverage.end() && ttcov < c1it->second - v.varsCount) ttcov = c1it->second;
                runningCov = ttcov;
            }
            if (insHicov < v.highQualityReadsCount) insHicov = v.highQualityReadsCount;
            add("I" + debugContent(cfg, al, v, ttcov, insHicov));
        }
    }
    return out;
}

// Emulates java.util.HashMap<Integer,Vars> alignedVariants (ToVarsBuilder.java:93) to recover the order in
// which SimplePostProcessModule.accept (java:35) iterates positions: bucket = (h ^ h>>>16) & (cap-1),
// insertion order inside a bucket, capacity 16 doubling when ++size > 0.75*cap (tables never shrink, so a
// put that is later removed can still trigger a resize). var2vcf_valid.pl keeps the FIRST row among equal
// AF per start position, so this order decides ties between rows whose map keys differ by one (deletions
// are keyed at the first deleted base, printed at key-1).
template <class Seg>
static void reorderByJavaHashMap(std::vector<Variant>& result, const std::vector<Seg>& segs,
                                 const std::vector<std::pair<int,int>>& ops) {
    auto spread = [](uint32_t h) { return h ^ (h >> 16); };
    size_t cap = 16, size = 0;
    std::vector<std::vector<int>> table(cap);
    auto resize = [&]() {
        std::vector<std::vector<int>> nt(cap * 2);
        for (auto& b : table) for (int k : b) nt[spread((uint32_t)k) & (cap * 2 - 1)].push_back(k);
        table.swap(nt); cap *= 2;
    };
    for (const auto& [pos, kind] : ops) {
        if (kind == 0) continue;
        table[spread((uint32_t)pos) & (cap - 1)].push_back(pos);
        if (++size > cap * 3 / 4) resize();
        if (kind == 2) {
            auto& b = table[spread((uint32_t)pos) & (cap - 1)];
            b.erase(std::find(b.begin(), b.end(), pos));
            --size;
        }
    }
    std::unordered_map<int, std::pair<size_t,size_t>> range;
    for (const auto& sg : segs) range[sg.pos] = {sg.b, sg.e};
    std::vector<Variant> out;
    out.reserve(result.size());
    for (const auto& b : table)
        for (int k : b) {
            auto it = range.find(k);
            if (it == range.end()) continue;
            for (size_t i = it->second.first; i < it->second.second; ++i) out.push_back(std::move(result[i]));
        }
    result.swap(out);
}

// ToVarsBuilder.createVariant for the reference allele followed by updateRefVariant (java:962-985): the
// reference row printed by -p (and consumed by the amplicon pileup module).
static Variant makePileupRef(const Config& cfg, const VariationData& vd, int position, char refBase,
                             const Variation& rv, int hicov, int totalCov, int finalTotalCov,
                             int refFwdOut, int refRevOut, const std::string& refBiasFlag, const std::string& svs) {
    (void)cfg;
    Variant r;
    r.startPosition = r.endPosition = position;
    r.refallele = r.varallele = std::string(1, refBase);
    r.genotype = std::string(1, refBase) + "/" + std::string(1, refBase);
    r.totalPosCoverage = finalTotalCov;
    r.refFwd = refFwdOut; r.refRev = refRevOut;
    r.bias = refBiasFlag + ";0";
    r.pmean = roundN(rv.meanPosition / rv.varsCount, 1);
    r.pstd = rv.pstd ? 1 : 0;
    r.qmean = roundN(rv.meanQuality / rv.varsCount, 1);
    r.qstd = rv.qstd ? 1 : 0;
    r.mapq = roundN(rv.meanMappingQuality / rv.varsCount, 1);
    r.qratio = rv.highQualityReadsCount / (rv.lowQualityReadsCount != 0 ? (double)rv.lowQualityReadsCount : 0.5);
    r.hifreq = round4(hicov > 0 ? rv.highQualityReadsCount / (double)hicov : 0.0);
    int ttc = totalCov;
    if (rv.varsCount > totalCov && rv.extracnt > 0 && rv.varsCount - totalCov < rv.extracnt) ttc = rv.varsCount;
    r.extrafreq = rv.extracnt != 0 ? rv.extracnt / (double)ttc : 0;
    r.nm = roundN(rv.numberOfMismatches / rv.varsCount, 1);
    r.hicnt = rv.highQualityReadsCount; r.hicov = hicov;
    r.duprate = vd.duprate();
    r.vartype = ""; r.svInfo = svs;
    r.descriptionString = std::string(1, refBase);
    return r;
}

namespace {
// -y (ToVarsBuilder.java:89-90 / 169-170): segment banner and the end-of-variant-preparation TIME line.
struct ToVarsLog {
    bool on;
    explicit ToVarsLog(const Region& r) : on(VERBOSE) {
        if (on) vlog("Current segment: ", r.chr, ":", r.start, "-", r.end, " \n");
    }
    ~ToVarsLog() { if (on) vlog("TIME: Finish preparing vars:", jnow(), "\n"); }
};
} // namespace

std::vector<Variant> callVariants(const Config& cfg, const Region& region,
                                  const VariationData& vd, Reference& ref) {
    ToVarsLog tvLog(region);
    std::vector<Variant> result;
    const double freq = cfg.freq;

    // nonInsertionVariants is an unordered_map (fast per-base insertion); emit in ascending position.
    std::vector<int> sortedPositions;
    sortedPositions.reserve(vd.nonInsertionVariants.size());
    for (const auto& kv : vd.nonInsertionVariants) sortedPositions.push_back(kv.first);
    std::sort(sortedPositions.begin(), sortedPositions.end());
    // ToVarsBuilder.sortVariants (java:299): per position, the candidate list (createVariant rows then
    // createInsertion rows) is ordered by rounded meanQuality * varsCount descending, then description
    // string ascending. The printer and var2vcf_valid.pl (first row among equal AF) depend on this order.
    size_t segStart = 0;
    int segPos = -1;
    struct Seg { int pos; size_t b, e; };
    std::vector<Seg> segs;                 // result range of every processed position
    // alignedVariants put/remove history (ToVarsBuilder.java:93,151,161,285): 1 = put and kept,
    // 2 = put then removed by the maxfreq gate, 0 = never put.
    std::vector<std::pair<int,int>> mapOps;
    // -p (pileup): the reference row of the current position (ToVarsBuilder.updateRefVariant) or, when the
    // position has no reference variant, the null-record/default-Variant sentinels (SimplePostProcessModule).
    bool pendingValid = false, pendingHasRef = false;
    Variant pendingRef, pendingSentinel, pendingNull;
    auto sortSegment = [&]() {
        std::sort(result.begin() + segStart + 0, result.end(), [](const Variant& a, const Variant& b) {
            double ka = roundHalfEven("0.0", a.qmean) * a.varsCount;
            double kb = roundHalfEven("0.0", b.qmean) * b.varsCount;
            if (ka != kb) return ka > kb;
            return a.descriptionString < b.descriptionString;
        });
        if (pendingValid) {
            // SimplePostProcessModule.accept lines 47-101.
            size_t n = result.size() - segStart;
            if (n == 0) {
                result.push_back(pendingHasRef ? pendingRef : pendingSentinel);
            } else if (n == 1 && result[segStart].rawStart != segPos) {
                std::vector<Variant> pre;
                if (pendingHasRef) pre.push_back(pendingRef);
                else { pre.push_back(pendingNull); pre.push_back(pendingSentinel); }
                result.insert(result.begin() + segStart, pre.begin(), pre.end());
            }
            pendingValid = false;
        }
        if (segPos >= 0) segs.push_back({segPos, segStart, result.size()});
        segStart = result.size();
    };
    for (int position : sortedPositions) {
        sortSegment();
        segPos = position;
        const VarMap& alleleMap = vd.nonInsertionVariants.at(position);
        // A position carrying a structural-variant marker is emitted even outside the region window
        // (ToVarsBuilder skips the region-bounds check when varsAtCurPosition.sv != null).
        auto svIt = vd.svInfoAt.find(position);
        bool isSVpos = svIt != vd.svInfoAt.end();
        // ToVarsBuilder.java:108: with --deldupvar the region bounds apply to SV positions as well.
        if ((!isSVpos || cfg.deleteDuplicateVariants) && (position < region.start || position > region.end)) continue;
        auto covIt = vd.refCoverage.find(position);
        if (covIt == vd.refCoverage.end() || covIt->second == 0) continue;
        int totalCov = covIt->second;
        char refBase = ref.at(position);

        // Reference-allele accumulator (allele == ref base).
        const Variation* refVar = nullptr;
        auto rit = alleleMap.find(std::string(1, refBase));
        // ToVarsBuilder.createVariant (line 432) skips any variation with varsCount==0, so a reference
        // allele that has been fully drained into a variant (cnt==0 but stale fwd/rev from an adjCnt
        // clamp) is NOT the referenceVariant: RefFwd/RefRev/hicnt/mapq must read as absent, not stale.
        if (rit != alleleMap.end() && rit->second.varsCount != 0) refVar = &rit->second;
        int refHicnt = refVar ? refVar->highQualityReadsCount : 0;
        double refMeanMapq = (refVar && refVar->varsCount) ? refVar->meanMappingQuality / refVar->varsCount : 0;

        // High-quality coverage = sum of hi-qual reads across alleles at this position.
        int hicov = 0;
        for (const auto& [al, v] : alleleMap) hicov += v.highQualityReadsCount;
        const std::string dbg = cfg.debug ? buildDebugString(cfg, vd, position, totalCov, hicov) : std::string();

        // genotype1 = dominant description string, shared by every variant row at this position
        // (ToVarsBuilder.collectReferenceVariants). If the reference variant has frequency >= -f it
        // is the reference base; otherwise it is the highest-ranked non-reference variant, where the
        // rank key is roundHalfEven("0.0", meanQuality) * varsCount descending, tie broken by the
        // description string ascending (sortVariants). Candidates include non-insertion variants AND
        // insertions (createVariant + createInsertion feed the same sorted list).
        std::string positionGenotype1;
        {
            double refFreqG = (refVar && totalCov > 0) ? (double)refVar->varsCount / totalCov : 0;
            if (refVar && refFreqG >= freq) {
                positionGenotype1 = std::string(1, refBase);
            } else {
                const std::string* best = nullptr;
                double bestKey = 0;
                auto consider = [&](const std::string& al, const Variation& vv) {
                    if (al.size() == 1 && al[0] == refBase) return; // reference variant, not in list
                    if (vv.varsCount == 0) return;
                    double q = roundHalfEven("0.0", vv.meanQuality / (double)vv.varsCount);
                    double key = q * (double)vv.varsCount;
                    if (best == nullptr || key > bestKey || (key == bestKey && al < *best)) {
                        best = &al; bestKey = key;
                    }
                };
                for (const auto& [al, vv] : alleleMap) consider(al, vv);
                auto insG = vd.insertionVariants.find(position);
                if (insG != vd.insertionVariants.end())
                    for (const auto& [al, vv] : insG->second) consider(al, vv);
                if (best) positionGenotype1 = *best;
                else positionGenotype1 = std::string(1, refBase);
            }
            // '+' handling (collectReferenceVariants, ToVarsBuilder.java:616-622): when genotype1
            // starts with '+', a "<dupN>" tag collapses to "+(SVFLANK+N)"; a plain insertion
            // collapses to "+<insertedLength>".
            if (!positionGenotype1.empty() && positionGenotype1[0] == '+') {
                size_t dp = positionGenotype1.find("<dup");
                if (dp != std::string::npos) {
                    size_t ns = dp + 4, ne = ns;
                    while (ne < positionGenotype1.size() && isdigit((unsigned char)positionGenotype1[ne])) ne++;
                    int dupCount = std::stoi(positionGenotype1.substr(ns, ne - ns));
                    positionGenotype1 = "+" + std::to_string(cfg.SVFLANK + dupCount);
                } else {
                    positionGenotype1 = "+" + std::to_string((int)positionGenotype1.size() - 1);
                }
            }
        }

        // Per-position frequency gate (ToVarsBuilder collectVarsAtPosition + the `maxfreq <= -f`
        // drop): the WHOLE position is kept iff the maximum rounded AF over all non-reference
        // variants (non-insertions AND insertions) exceeds -f. A sub-threshold variant (e.g. a SNV at
        // exactly 0.0100) therefore survives when a sibling variant at the same position clears -f -
        // this is NOT a per-variant filter. maxfreq mirrors createVariant/createInsertion's ttcov.
        {
            double maxfreq = 0.0;
            for (const auto& [al, vv] : alleleMap) {
                if (vv.varsCount == 0) continue;
                if (al.size() == 1 && al[0] == refBase) continue;   // reference variant excluded
                int ttcov = totalCov;
                if (vv.varsCount > totalCov && vv.extracnt != 0 && vv.varsCount - totalCov < vv.extracnt) ttcov = vv.varsCount;
                double f = ttcov > 0 ? round4((double)vv.varsCount / ttcov) : 0.0;
                if (f > maxfreq) maxfreq = f;
            }
            auto insM = vd.insertionVariants.find(position);
            if (insM != vd.insertionVariants.end()) {
                int runningCov = totalCov;                            // createInsertion mutates totalPosCoverage across insertions
                for (const auto& [al, vv] : insM->second) {           // std::map iterates in sorted key order
                    if (vv.varsCount == 0) continue;
                    if (al.find('&') != std::string::npos) {          // '&' insertion re-bases coverage on position+1
                        auto c1 = vd.refCoverage.find(position + 1);
                        if (c1 != vd.refCoverage.end()) runningCov = c1->second;
                    }
                    int ttcov = runningCov;
                    if (vv.varsCount > runningCov && vv.extracnt != 0 && vv.varsCount - runningCov < vv.extracnt) ttcov = vv.varsCount;
                    if (ttcov < vv.varsCount) {
                        ttcov = vv.varsCount;
                        auto c1 = vd.refCoverage.find(position + 1);
                        if (c1 != vd.refCoverage.end() && ttcov < c1->second - vv.varsCount) ttcov = c1->second;
                        runningCov = ttcov;
                    }
                    double f = ttcov > 0 ? round4((double)vv.varsCount / ttcov) : 0.0;
                    if (f > maxfreq) maxfreq = f;
                }
            }
            if (!cfg.doPileup && freq > 0 && maxfreq <= freq) {            // drop the whole position
                bool anyVar = insM != vd.insertionVariants.end();
                for (const auto& kv : alleleMap) if (kv.second.varsCount != 0) { anyVar = true; break; }
                // isTheSameVariationOnRef (java:176): a position holding only the reference allele is
                // skipped before any put.
                bool onlyRef = insM == vd.insertionVariants.end() && alleleMap.size() == 1 &&
                               alleleMap.begin()->first.size() == 1 && alleleMap.begin()->first[0] == refBase;
                mapOps.push_back({position, (anyVar && !onlyRef) ? 2 : 0});
                continue;
            }
        }
        const bool emptyPos = alleleMap.empty() && vd.insertionVariants.find(position) == vd.insertionVariants.end();
        if (!emptyPos) mapOps.push_back({position, 1});   // java:103 skips empty positions before any put

        // createInsertion coverage reconciliation (Findings 2a,2c,2d) + collectReferenceVariants pos+1
        // swap (2b), computed read-only (vd is const): running over insertions in sorted order, the
        // position coverage is bumped for '&'/dominant insertions, and the dominant insertion's fwd/rev
        // are subtracted from the pos+1 reference variant. The final coverage is the Depth of every
        // variant here, and when it exceeds refCoverage[position] the RefFwd/RefRev are re-sourced from
        // that (reduced) pos+1 reference variant.
        int finalTotalCov = totalCov;
        int refFwdOut = refVar ? refVar->varsCountOnForward : 0;
        int refRevOut = refVar ? refVar->varsCountOnReverse : 0;
        // The reference component of the strand-bias flag is the reference variant's OWN frozen flag
        // (ToVarsBuilder line 937-941: referenceVariant.strandBiasFlag), computed from the ref
        // Variation's getDir counts at position -- NOT recomputed from the displayed RefFwd/RefRev,
        // which for insertions are re-sourced from the position+1 reference variation. If no reference
        // variant exists (varsCount==0), Java prepends "0".
        std::string refBiasFlag = (refVar && refVar->varsCount != 0)  // ToVarsBuilder.java:432: only varsCount == 0 is skipped; a negative count still gets its flag
            ? std::to_string(strandBias(refVar->varsCountOnForward, refVar->varsCountOnReverse,
                                        cfg.minBiasReads == 0 ? 2 : cfg.minBiasReads, cfg.bias))
            : "0";
        // Per-insertion ttcov (ToVarsBuilder.createInsertion): the frequency/extraFrequency denominator
        // for each insertion, which can EXCEED the position Depth (the running totalPosCoverage is only
        // bumped in the `ttcov < varsCount` branch, but the extracnt branch raises ttcov without it).
        std::map<std::string,int> insTtcov;
        {
            auto c1it = vd.refCoverage.find(position + 1);
            int cov1 = (c1it != vd.refCoverage.end()) ? c1it->second : -1;
            int subFwd = 0, subRev = 0;
            auto insR = vd.insertionVariants.find(position);
            if (insR != vd.insertionVariants.end()) {
                int runningCov = totalCov;
                for (const auto& [al, vv] : insR->second) {     // std::map sorted == Java Collections.sort
                    if (al.find('&') != std::string::npos && cov1 >= 0) runningCov = cov1;
                    int ttcov = runningCov;
                    if (vv.varsCount > runningCov && vv.extracnt != 0 && vv.varsCount - runningCov < vv.extracnt) ttcov = vv.varsCount;
                    if (ttcov < vv.varsCount) {
                        ttcov = vv.varsCount;
                        if (cov1 >= 0 && ttcov < cov1 - vv.varsCount) {
                            ttcov = cov1;
                            subFwd += vv.varsCountOnForward; subRev += vv.varsCountOnReverse;
                        }
                        runningCov = ttcov;
                    }
                    insTtcov[al] = ttcov;
                }
                finalTotalCov = runningCov;
            }
            if (finalTotalCov > totalCov) {   // totalCov == refCoverage[position]
                auto p1 = vd.nonInsertionVariants.find(position + 1);
                if (p1 != vd.nonInsertionVariants.end() && ref.has(position + 1)) {
                    auto rv1 = p1->second.find(std::string(1, ref.at(position + 1)));
                    if (rv1 != p1->second.end()) {
                        refFwdOut = rv1->second.varsCountOnForward - subFwd;
                        refRevOut = rv1->second.varsCountOnReverse - subRev;
                    }
                }
            }
        }

        if (cfg.doPileup && !emptyPos) {
            pendingValid = true;
            std::string svs = isSVpos ? std::to_string(svIt->second.splits) + "-" + std::to_string(svIt->second.pairs) + "-" +
                                        std::to_string(svIt->second.clusters) : std::string();
            pendingNull = Variant();                     // SimpleOutputVariant(null, ...): java:22-24, OutputVariant:22-23
            pendingNull.startPosition = pendingNull.endPosition = position;
            pendingNull.bias = "0;0"; pendingNull.vartype = ""; pendingNull.genotype = "";
            pendingNull.nullRecord = true; pendingNull.svInfo = svs;
            pendingSentinel = Variant();                 // new Variant() (SimplePostProcessModule.java:78): genotype null prints "0"
            pendingSentinel.vartype = ""; pendingSentinel.genotype = "0"; pendingSentinel.svInfo = svs;
            pendingHasRef = refVar != nullptr;
            if (refVar) pendingRef = makePileupRef(cfg, vd, position, refBase, *refVar, hicov, totalCov, finalTotalCov,
                                                   refFwdOut, refRevOut, refBiasFlag, svs);
            if (refVar) pendingRef.debug = dbg;   // updateRefVariant -> constructDebugLines
        }

        for (const auto& [allele, v] : alleleMap) {
            if (allele.size() == 1 && allele[0] == refBase) continue; // skip pure reference
            if (!cfg.doPileup && v.varsCount < cfg.minReads) continue;   // -p: isGoodVar is bypassed (SimplePostProcessModule.java:85)
            // Match ToVarsBuilder.createVariant: the frequency (and extraFrequency) denominator is
            // ttcov, which is raised to varsCount when the variant is over-covered relative to the
            // position Depth but that excess is explained by extracnt (adjCnt-injected counts).
            // Without this, an over-covered complex variant reports AF > 1.0 instead of capping at 1.0.
            int ttcov = totalCov;
            if (v.varsCount > totalCov && v.extracnt > 0 && v.varsCount - totalCov < v.extracnt) ttcov = v.varsCount;
            double af = ttcov > 0 ? (double)v.varsCount / (double)ttcov : 0.0;

            Variant var;
            var.startPosition = position;
            var.endPosition = position;
            var.totalPosCoverage = finalTotalCov;
            var.varsCount = v.varsCount;
            var.varFwd = std::max(0, v.varsCountOnForward);
            var.varRev = std::max(0, v.varsCountOnReverse);
            var.refFwd = std::max(0, refFwdOut); var.refRev = std::max(0, refRevOut);  // adjustVariantCounts (ToVarsBuilder.java:496-516)
            var.frequency = af;
            var.pmean = v.varsCount ? v.meanPosition / v.varsCount : 0;
            var.qmean = v.varsCount ? v.meanQuality / v.varsCount : 0;
            var.mapq  = v.varsCount ? v.meanMappingQuality / v.varsCount : 0;
            var.nm    = v.varsCount ? v.numberOfMismatches / v.varsCount : 0;
            var.pstd  = v.pstd ? 1 : 0;
            var.qstd  = v.qstd ? 1 : 0;
            var.hicnt = v.highQualityReadsCount;
            var.hicov = hicov;
            var.hifreq = round4(hicov > 0 ? (double)v.highQualityReadsCount / hicov : 0);   // Java stores HiAF pre-rounded (ToVarsBuilder roundHalfEven "0.0000"): tiny non-zero prints "0"
            var.extrafreq = (v.extracnt != 0 && ttcov > 0) ? (double)v.extracnt / ttcov : 0;
            var.qratio = v.lowQualityReadsCount > 0
                       ? (double)v.highQualityReadsCount / v.lowQualityReadsCount
                       : (double)v.highQualityReadsCount / 0.5; // hi/lo signal-to-noise
            var.bias = refBiasFlag
                     + ";" + std::to_string(strandBias(var.varFwd, var.varRev, cfg.minBiasReads == 0 ? 2 : cfg.minBiasReads, cfg.bias));
            var.duprate = vd.duprate();

            if (allele.find('&') != std::string::npos && allele[0] != '-' && allele[0] != '+') {   // MNV / complex (e.g. "A&CG" -> ACG)
                std::string va;
                for (char ch : allele) if (ch != '&') va += ch;
                var.varallele = va;
                std::string ra;
                for (int k = 0; k < (int)va.size(); ++k) ra += ref.at(position + k);
                var.refallele = ra;
                var.endPosition = position + (int)va.size() - 1;
                // MSI for MNP/complex uses the same SNV/MNP reference window as findMSI.
                std::string t1, t2;
                for (int q = position - 30; q <= position + 1; ++q) if (q >= 1) t1 += ref.at(q);
                for (int q = position + 2; q <= position + 70; ++q) t2 += ref.at(q);
                MSIResult m = findMSI(t1, t2);
                var.msi = m.msi; var.shift3 = m.shift3; var.msint = m.msintLen;
            } else if (allele[0] == '+') {              // insertion (rare in nonInsertion map)
                var.refallele = std::string(1, refBase);
                var.varallele = std::string(1, refBase) + allele.substr(1);
            } else if (allele[0] == '-' && allele.find("<inv") != std::string::npos) {
                // Split-read inversion (findsv): "-N^ins5<invMID>ins3[EXTRA]". ToVarsBuilder renders it
                // as <INV> with genotype2 "<INV{N}>". The INV_NUM / SOME_SV_NUMBERS matches drive the
                // rendering: refallele = single base at position (no 5' anchor since '^' is present),
                // startPosition = position, endPosition = position + N - 1. MSI as proceedVrefIsDeletion.
                int dl = std::stoi(allele.substr(1));
                var.varallele = "<INV>";
                var.refallele = std::string(1, refBase);
                var.startPosition = position;
                var.endPosition = position + dl - 1;
                if (dl < cfg.SVMINLEN) {
                    // proceedVrefIsDeletion MSI (same as the plain sub-SV deletion path below).
                    std::string leftseq, tseq;
                    for (int q = std::max(position - 70, 1); q <= position - 1; ++q) if (ref.has(q)) leftseq += ref.at(q);
                    for (int q = position; q <= position + dl + 70; ++q) if (ref.has(q)) tseq += ref.at(q);
                    std::string t1 = tseq.substr(0, std::min((size_t)dl, tseq.size()));
                    std::string t2 = tseq.size() > (size_t)dl ? tseq.substr(dl) : std::string();
                    MSIResult m = findMSI(t1, t2, leftseq);
                    MSIResult m2 = findMSI(leftseq, t2);
                    double msi = m.msi; int shift3 = m.shift3; int msint = m.msintLen;
                    if (msi < m2.msi) { msi = m2.msi; msint = m2.msintLen; }
                    if (dl > 0 && msi <= (double)shift3 / dl) msi = (double)shift3 / dl;
                    var.msi = msi; var.shift3 = shift3; var.msint = msint;
                }
            } else if (allele[0] == '-') {             // deletion "-N" (possibly with complex tail &/#/^)
                int dl = std::stoi(allele.substr(1));
                bool complexDel = allele.find('&') != std::string::npos ||
                                  allele.find('#') != std::string::npos ||
                                  allele.find('^') != std::string::npos;
                // VarDict (ToVarsBuilder) anchors a *simple* deletion one base 5' of `position`:
                //   varallele = ref[position-1];  refallele = ref[position-1] + ref[position..position+dl-1]
                //   startPosition-- ; endPosition = position + dl - 1.
                char anchor = ref.has(position - 1) ? ref.at(position - 1) : refBase;
                // ToVarsBuilder 728-740 shifts a *simple* deletion's start one base 5' (the anchor
                // base). A *complex* deletion ("-N&/#/^...") skips that whole block, so its start
                // stays at `position`; cpp previously applied position-1 to both, mis-placing the
                // <DEL> start (and, via the missing AMP tail, its end) by one/EXTRA bases.
                var.startPosition = complexDel ? position : position - 1;
                var.endPosition = position + dl - 1;
                if (dl >= cfg.SVMINLEN) {
                    // Structural deletion (deletionLength >= SVMINLEN): spelled "<DEL>". The <DEL>
                    // special case (ToVarsBuilder 796-805) sets refallele to the single base at
                    // startPosition and recomputes depth/frequency; no MSI (proceedVrefIsDeletion is
                    // not called for SVs, so shift3/MSI stay 0).
                    var.varallele = "<DEL>";
                    var.refallele = ref.has(var.startPosition) ? std::string(1, ref.at(var.startPosition)) : "";
                    // AMP_ATGC ('&[ATGC]+') tail: the matched bases extend the deletion end
                    // (endPosition += extra.length, ToVarsBuilder 765-777) and trigger the <DEL>
                    // refCoverage[startPosition-1] frequency recompute (796-805).
                    bool ampMatch = false; int extraLen = 0;
                    { auto a = allele.find('&');
                      if (a != std::string::npos && a + 1 < allele.size()) {
                          auto isATGC = [](char c){ return c=='A'||c=='T'||c=='G'||c=='C'; };
                          if (isATGC(allele[a + 1])) {
                              ampMatch = true;
                              for (size_t z = a + 1; z < allele.size() && isATGC(allele[z]); ++z) extraLen++;
                          }
                      } }
                    if (ampMatch) {
                        var.endPosition += extraLen;
                        int tpc = var.totalPosCoverage;
                        auto cprev = vd.refCoverage.find(var.startPosition - 1);
                        if (cprev != vd.refCoverage.end()) tpc = cprev->second;
                        if (v.varsCount > tpc) tpc = v.varsCount;
                        var.totalPosCoverage = tpc;
                        var.frequency = tpc > 0 ? (double)v.varsCount / tpc : 0;
                    }
                } else {
                    // proceedVrefIsDeletion: MSI over deleted unit vs flanks (leftseq = ref[p-70..p-1],
                    // tseq = ref[p..p+dl+70]; findMSI(tseq[0..dl), tseq[dl..], leftseq) vs without-left).
                    // Java computes this for every sub-SV deletion, complex or not.
                    std::string leftseq, tseq;
                    for (int q = std::max(position - 70, 1); q <= position - 1; ++q) if (ref.has(q)) leftseq += ref.at(q);
                    for (int q = position; q <= position + dl + 70; ++q) if (ref.has(q)) tseq += ref.at(q);
                    std::string t1 = tseq.substr(0, std::min((size_t)dl, tseq.size()));
                    std::string t2 = tseq.size() > (size_t)dl ? tseq.substr(dl) : std::string();
                    MSIResult m = findMSI(t1, t2, leftseq);
                    MSIResult m2 = findMSI(leftseq, t2);
                    double msi = m.msi; int shift3 = m.shift3; int msint = m.msintLen;
                    if (msi < m2.msi) { msi = m2.msi; msint = m2.msintLen; } // shift3 unchanged
                    if (dl > 0 && msi <= (double)shift3 / dl) msi = (double)shift3 / dl;
                    var.msi = msi; var.shift3 = shift3; var.msint = msint;
                    if (cfg.moveIndelsTo3 && !complexDel) var.startPosition += shift3;   // -3: ToVarsBuilder.java:731
                    if (!complexDel) {
                        std::string delseq;
                        for (int i = 0; i < dl; ++i) if (ref.has(position + i)) delseq += ref.at(position + i);
                        var.varallele = std::string(1, anchor);
                        var.refallele = std::string(1, anchor) + delseq;
                    } else {
                        // Complex deletion "-N&ss"/"-N^ins"/"-N#seg^tail": the 5' anchor is NOT
                        // prepended (Java skips the startPosition-- block when the description
                        // contains &/#/^). Seed refallele with the deleted bases, varallele with the
                        // tail, then apply the AMP_ATGC/HASH_CARET/CARET grammar (ToVarsBuilder 765-846).
                        std::string varAll = allele.substr(1);       // drop '-'
                        { size_t z = 0; while (z < varAll.size() && isdigit((unsigned char)varAll[z])) z++; varAll = varAll.substr(z); }
                        std::string refAll;
                        for (int i = position; i <= position + dl - 1; ++i) if (ref.has(i)) refAll += ref.at(i);
                        int sp = position, ep = position + dl - 1;
                        std::string dummy;
                        applyComplexGrammar(allele, ref, refAll, varAll, sp, ep, dummy);
                        var.refallele = refAll; var.varallele = varAll;
                        var.startPosition = sp; var.endPosition = ep;
                    }
                }
            } else {                                    // SNV
                var.refallele = std::string(1, refBase);
                var.varallele = allele;
                // MSI adjustment for SNV/MNP (ToVarsBuilder: findMSI on ref[p-30..p+1], ref[p+2..p+70]).
                std::string tseq1, tseq2;
                for (int q = position - 30; q <= position + 1; ++q) if (q >= 1) tseq1 += ref.at(q);
                for (int q = position + 2; q <= position + 70; ++q) tseq2 += ref.at(q);
                MSIResult m = findMSI(tseq1, tseq2);
                var.msi = m.msi; var.shift3 = m.shift3; var.msint = m.msintLen;
            }
            var.vartype = classifyType(var.refallele, var.varallele);
            // SV_info column ("<splits>-<pairs>-<clusters>", ToVarsBuilder line 428).
            if (isSVpos) var.svInfo = std::to_string(svIt->second.splits) + "-" +
                                      std::to_string(svIt->second.pairs) + "-" +
                                      std::to_string(svIt->second.clusters);
            // VarDict genotype = genotype1 + "/" + genotype2 (ToVarsBuilder). genotype1 is the
            // *description string* of the reference base (when ref freq >= -f) else the dominant
            // variant; genotype2 is THIS allele's raw description: SNV -> base, deletion -> "-N",
            // MNV -> allele with '&' stripped. Then '&'/'#' removed and '^' -> 'i'.
            {
                // genotype2 = THIS allele's raw description: deletion "-N", insertion "+len",
                // MNV/SNV keep the raw string (incl. '&', cleaned at the very end).
                auto rawDesc = [&](const std::string& a) -> std::string {
                    if (!a.empty() && a[0] == '+') return "+" + std::to_string((int)a.size() - 1);
                    if (a.size() > 1 && a[0] == '-' && a.find("<inv") != std::string::npos)
                        return "<INV" + a.substr(1, a.find('^') - 1) + ">"; // split-read INV -> "<INV{N}>"
                    return a; // deletion "-N" or MNV/SNV description (with '&' if present)
                };
                // genotype1current starts from the position's dominant description string.
                std::string g1 = positionGenotype1;
                std::string g2 = rawDesc(allele);

                // AMP_ATGC ("&([ATGC]+)"): when the variant description is followed by a matched
                // sequence, append the corresponding reference bases to genotype1current and refallele
                // and advance endPosition (ToVarsBuilder lines 765-787). The local endPosition here is
                // `position` for SNP/MNP, or position+dellen-1 for a deletion description - NOT the
                // realized var.endPosition set above for MNVs.
                int gEnd = position;
                if (!allele.empty() && allele[0] == '-') {
                    int dl = 0; size_t k = 1; while (k < allele.size() && isdigit((unsigned char)allele[k])) { dl = dl*10 + (allele[k]-'0'); ++k; }
                    gEnd = position + dl - 1;
                }
                auto ampAppend = [&](const std::string& s) -> std::string {
                    // return the matched group of the first "&([ATGC]+)" in s, else empty
                    auto amp = s.find('&');
                    if (amp == std::string::npos) return std::string();
                    std::string grp;
                    for (size_t i = amp + 1; i < s.size(); ++i) {
                        char c = s[i];
                        if (c=='A'||c=='T'||c=='G'||c=='C') grp += c; else break;
                    }
                    return grp;
                };
                auto joinRefLocal = [&](int from, int to) -> std::string {
                    std::string r;
                    for (int i = from; i <= to; ++i) if (ref.has(i)) r += ref.at(i);
                    return r;
                };
                std::string extra = ampAppend(allele);
                if (!extra.empty()) {
                    std::string tch = joinRefLocal(gEnd + 1, gEnd + (int)extra.size());
                    g1 += tch;
                    gEnd += (int)extra.size();
                    // nested AMP_ATGC on the (single-'&'-stripped) variant allele
                    std::string va = allele; auto amp = va.find('&'); if (amp != std::string::npos) va.erase(amp, 1);
                    std::string vextra = ampAppend(va);
                    if (!vextra.empty()) {
                        std::string tch2 = joinRefLocal(gEnd + 1, gEnd + (int)vextra.size());
                        g1 += tch2;
                        gEnd += (int)vextra.size();
                    }
                }

                hashCaretGenotype(allele, g1, g2);
                std::string genotype = g1 + "/" + g2;
                std::string cleaned;
                for (char ch : genotype) { if (ch == '&' || ch == '#') continue; cleaned += (ch == '^') ? 'i' : ch; }
                var.genotype = cleaned;
            }

            // Reference-context flanks: 20 bp windows (ToVarsBuilder REF_20_BASES).
            crisprAdjust(cfg, ref, var);
            for (int i = 20; i >= 1; --i) if (var.startPosition - i >= 1 && ref.has(var.startPosition - i)) var.leftseq += ref.at(var.startPosition - i);
            for (int i = 1; i <= 20; ++i) if (ref.has(var.endPosition + i)) var.rightseq += ref.at(var.endPosition + i);

            // isGoodVar sees the Java-rounded frequency (Variant.isGoodVar tests the *formatted* AF):
            // a variant at exactly -f (raw 0.009966 -> 0.0100) passes the `frequency < -f` gate, matching
            // VarDictJava, while the stored var.frequency stays raw for identical output formatting.
            { Variant probe = var; roundProbeForFilter(probe);
              if (!cfg.doPileup && !isGoodVar(cfg, probe, refHicnt, roundN(refMeanMapq, 1), vd.splice)) continue; }
            var.rawStart = var.startPosition;   // start before SimplePostProcessModule.adjComplex (java:73 test)
            if (var.vartype == "Complex") adjComplexVar(var);   // SimplePostProcessModule.adjComplex
            if (cfg.disableSV && hasAnySV(var.varallele)) continue;   // ToVarsBuilder.java:951
            var.debug = dbg;
            var.descriptionString = allele;
            result.push_back(std::move(var));
        }

        // Insertions anchored at this position.
        auto insIt = vd.insertionVariants.find(position);
        if (insIt != vd.insertionVariants.end()) {
            // ToVarsBuilder.createInsertion mutates a running hicov across the sorted insertion
            // loop: `if (hicov < hicnt) hicov = hicnt;`. Seeded with the position's calcHicov value,
            // it is a monotonic max over the insertion hi-qual counts, so an insertion whose hi-qual
            // read count exceeds the non-insertion hi-qual coverage gets hicov = hicnt (HiAF = 1.0).
            int insHicov = hicov;
            for (const auto& [allele, v] : insIt->second) {   // std::map sorted == Java Collections.sort
                // createInsertion bumps hicov for EVERY insertion (no minReads skip there); the
                // minReads/isGoodVar drop happens later, so the running max must see all insertions.
                if (insHicov < v.highQualityReadsCount) insHicov = v.highQualityReadsCount;
                if (!cfg.doPileup && v.varsCount < cfg.minReads) continue;
                // ToVarsBuilder.createInsertion divides by the per-insertion ttcov, NOT the position
                // Depth: when varsCount > totalCov (over-coverage) ttcov rises to varsCount so AF caps at
                // 1.0 instead of exceeding it.
                auto ttIt = insTtcov.find(allele);
                int insCov = (ttIt != insTtcov.end()) ? ttIt->second : totalCov;
                double af = insCov > 0 ? (double)v.varsCount / (double)insCov : 0.0;
                // Per-variant -f filter removed: the position-level maxfreq gate above already
                // decided whether this position survives (ToVarsBuilder emits every insertion at a
                // surviving position, subject to isGoodVar).
                Variant var;
                var.startPosition = position; var.endPosition = position;
                var.totalPosCoverage = finalTotalCov; var.varsCount = v.varsCount;
                var.varFwd = std::max(0, v.varsCountOnForward); var.varRev = std::max(0, v.varsCountOnReverse);
                var.refFwd = std::max(0, refFwdOut); var.refRev = std::max(0, refRevOut);  // adjustVariantCounts (ToVarsBuilder.java:496-516)
                var.frequency = af;
                // ToVarsBuilder.createInsertion: extraFrequency = extracnt / ttcov (same denominator as
                // frequency). realignins accumulates extracnt into the insertion Variation via adjCnt;
                // the insertion output loop previously never propagated it (AdjAF stuck at 0).
                var.extrafreq = (v.extracnt != 0 && insCov > 0) ? (double)v.extracnt / insCov : 0;
                var.pmean = v.varsCount ? v.meanPosition / v.varsCount : 0;
                var.qmean = v.varsCount ? v.meanQuality / v.varsCount : 0;
                var.mapq  = v.varsCount ? v.meanMappingQuality / v.varsCount : 0;
                var.nm    = v.varsCount ? v.numberOfMismatches / v.varsCount : 0;
                var.pstd  = v.pstd ? 1 : 0;
                var.qstd  = v.qstd ? 1 : 0;
                var.hicnt = v.highQualityReadsCount; var.hicov = insHicov;
                // A complex insertion ("+X&Y", "+...#...^...") carries a matched-sequence / indel tail
                // from CigarParser's M+I bridging; decode it into the realized ref/var alleles and
                // adjusted positions (ToVarsBuilder). Simple insertions keep the fast path + MSI.
                bool hasDup = allele.find("<dup") != std::string::npos;
                bool complexIns = allele.find('&') != std::string::npos ||
                                  allele.find('#') != std::string::npos ||
                                  hasDup;
                std::string refAll = std::string(1, refBase);
                std::string varAll = std::string(1, refBase) + allele.substr(1);
                int startPos = position, endPos = position;
                double refFreq = (refVar && totalCov > 0) ? (double)refVar->varsCount / totalCov : 0;
                std::string g2 = "+" + std::to_string((int)allele.size() - 1);
                // genotype1 is the position's dominant description (shared with the non-insertion rows,
                // ToVarsBuilder.collectReferenceVariants genotype1current) -- NOT this insertion's own
                // length. A non-dominant insertion (e.g. a +5 where a +8 dominates) must still show the
                // dominant "+8" as genotype1.
                std::string g1 = positionGenotype1;
                if (hasDup || !complexIns) {
                    // ToVarsBuilder DUP rendering (lines 690-703): a tandem duplication marked with a
                    // <dupN> tag (realignlgins), or any insertion longer than SVMINLEN, is spelled as
                    // <DUP>. The <dupN> count drives endPosition and genotype2 (2*SVFLANK + dupCount).
                    if ((int)varAll.size() > cfg.SVMINLEN) { endPos += (int)varAll.size(); varAll = "<DUP>"; }
                    size_t dp = varAll.find("<dup");
                    if (dp != std::string::npos) {
                        int dupCount = std::atoi(varAll.c_str() + dp + 4);
                        endPos = startPos + (2 * Config::SVFLANK + dupCount) - 1;
                        g2 = "+" + std::to_string(2 * Config::SVFLANK + dupCount);
                        varAll = "<DUP>";
                    }
                    var.vartype = classifyType(refAll, varAll);
                } else {
                    applyComplexGrammar(allele, ref, refAll, varAll, startPos, endPos, g1);
                    var.vartype = classifyType(refAll, varAll);
                }
                // SV_info: an insertion anchored at an SV-marked position (e.g. realignlgins DUP)
                // shares the position-level "<splits>-<pairs>-<clusters>" string (ToVarsBuilder).
                if (isSVpos) var.svInfo = std::to_string(svIt->second.splits) + "-" +
                                          std::to_string(svIt->second.pairs) + "-" +
                                          std::to_string(svIt->second.clusters);
                var.refallele = refAll;
                var.varallele = varAll;
                var.startPosition = startPos;
                var.endPosition = endPos;
                {
                    hashCaretGenotype(allele, g1, g2);
                    std::string genotype = g1 + "/" + g2;
                    std::string cleaned;
                    for (char ch : genotype) { if (ch == '&' || ch == '#') continue; cleaned += (ch == '^') ? 'i' : ch; }
                    var.genotype = cleaned;
                }
                var.hifreq = round4(insHicov > 0 ? (double)v.highQualityReadsCount / insHicov : 0);   // Java stores HiAF pre-rounded (ToVarsBuilder roundHalfEven "0.0000"): tiny non-zero prints "0"
                var.duprate = vd.duprate();
                if (!complexIns) {   // MSI is skipped for complex insertions (proceedVrefIsInsertion not called)
                    std::string ins = allele.substr(1);
                    std::string leftseq, tseq2;
                    for (int q = position - 50; q <= position; ++q) if (q >= 1) leftseq += ref.at(q);
                    for (int q = position + 1; q <= position + 70; ++q) tseq2 += ref.at(q);
                    MSIResult m = findMSI(ins, tseq2, leftseq);
                    MSIResult m2 = findMSI(leftseq, tseq2);
                    double msi = m.msi; int msint = m.msintLen;
                    if (msi < m2.msi) { msi = m2.msi; msint = m2.msintLen; }
                    if (!ins.empty() && msi <= m.shift3 / (double)ins.size()) msi = m.shift3 / (double)ins.size();
                    var.msi = msi; var.shift3 = m.shift3; var.msint = msint;
                    if (cfg.moveIndelsTo3) { var.startPosition += m.shift3; var.endPosition += m.shift3; }   // -3: ToVarsBuilder.java:685
                }
                var.qratio = v.lowQualityReadsCount > 0
                           ? (double)v.highQualityReadsCount / v.lowQualityReadsCount
                           : (double)v.highQualityReadsCount / 0.5;
                var.bias = refBiasFlag
                         + ";" + std::to_string(strandBias(var.varFwd, var.varRev, cfg.minBiasReads, cfg.bias));
                crisprAdjust(cfg, ref, var);
                for (int i = 20; i >= 1; --i) if (var.startPosition - i >= 1 && ref.has(var.startPosition - i)) var.leftseq += ref.at(var.startPosition - i);
                for (int i = 1; i <= 20; ++i) if (ref.has(var.endPosition + i)) var.rightseq += ref.at(var.endPosition + i);
                { Variant probe = var; roundProbeForFilter(probe);
                  if (!cfg.doPileup && !isGoodVar(cfg, probe, refHicnt, roundN(refMeanMapq, 1), vd.splice)) continue; }
                var.rawStart = var.startPosition;   // start before SimplePostProcessModule.adjComplex (java:73 test)
                if (var.vartype == "Complex") adjComplexVar(var);   // SimplePostProcessModule.adjComplex
                if (cfg.disableSV && hasAnySV(var.varallele)) continue;   // ToVarsBuilder.java:951
                var.debug = dbg;
                var.descriptionString = allele;
                result.push_back(std::move(var));
            }
        }
    }
    sortSegment();
    reorderByJavaHashMap(result, segs, mapOps);
    return result;
}

// ---------------------------------------------------------------------------------------------------
// Somatic (paired) mode variant builder. Mirrors callVariants' per-variant field computation exactly,
// but follows ToVarsBuilder in somatic/hasBam2 mode: the position-level `maxfreq <= -f` drop and the
// isGoodVar drop are NOT applied - every candidate is retained. Each variant is flagged `good`
// (isGoodVar with the Java-rounded frequency, which is why boundary variants at exactly -f survive)
// and tagged with its description string; positions are returned sorted, variants within a position
// ordered by ToVarsBuilder.sortVariants (rounded meanQuality * positionCoverage desc, desc string asc).
// The field logic is duplicated from callVariants deliberately so simple mode stays byte-for-byte
// unchanged.
std::vector<SomaticPosition> callVariantsSomatic(const Config& cfg, const Region& region,
                                                 const VariationData& vd, Reference& ref) {
    ToVarsLog tvLog(region);
    std::vector<SomaticPosition> out;
    const double freq = cfg.freq;

    std::vector<int> sortedPositions;
    sortedPositions.reserve(vd.nonInsertionVariants.size());
    for (const auto& kv : vd.nonInsertionVariants) sortedPositions.push_back(kv.first);
    std::sort(sortedPositions.begin(), sortedPositions.end());
    for (int position : sortedPositions) {
        const VarMap& alleleMap = vd.nonInsertionVariants.at(position);
        // ToVarsBuilder.java:103 skips a position whose non-insertion allele map is empty and that has
        // no insertion, so it never becomes a key in alignedVariants. cpp populates nonInsertionVariants
        // with an (empty) entry at reference positions consumed by an adjacent MNV/complex variant
        // (e.g. chr2:92305670, absorbed into the TTT>ATA MNV at 92305668); without this skip such a
        // position wrongly becomes a tumor SomaticPosition key, flipping the somatic routing from
        // callingForOneSample ("Deletion") to callingForBothSamples ("StrongLOH").
        if (alleleMap.empty() && vd.insertionVariants.find(position) == vd.insertionVariants.end())
            continue;
        auto svIt = vd.svInfoAt.find(position);
        bool isSVpos = svIt != vd.svInfoAt.end();
        // ToVarsBuilder.java:108: with --deldupvar the region bounds apply to SV positions as well.
        if ((!isSVpos || cfg.deleteDuplicateVariants) && (position < region.start || position > region.end)) continue;
        auto covIt = vd.refCoverage.find(position);
        if (covIt == vd.refCoverage.end() || covIt->second == 0) continue;
        int totalCov = covIt->second;
        char refBase = ref.at(position);

        const Variation* refVar = nullptr;
        auto rit = alleleMap.find(std::string(1, refBase));
        // ToVarsBuilder.createVariant (line 432) skips any variation with varsCount==0, so a reference
        // allele that has been fully drained into a variant (cnt==0 but stale fwd/rev from an adjCnt
        // clamp) is NOT the referenceVariant: RefFwd/RefRev/hicnt/mapq must read as absent, not stale.
        if (rit != alleleMap.end() && rit->second.varsCount != 0) refVar = &rit->second;
        int refHicnt = refVar ? refVar->highQualityReadsCount : 0;
        double refMeanMapq = (refVar && refVar->varsCount) ? refVar->meanMappingQuality / refVar->varsCount : 0;

        int hicov = 0;
        for (const auto& [al, v] : alleleMap) hicov += v.highQualityReadsCount;
        const std::string dbg = cfg.debug ? buildDebugString(cfg, vd, position, totalCov, hicov) : std::string();

        // createInsertion coverage reconciliation, identical to callVariants (lines 336-391): an
        // insertion at this position (especially an '&' complex insertion) re-bases the running
        // position coverage on position+1, so the Depth of every variant here is finalTotalCov, the
        // per-insertion frequency denominator is insTtcov[allele], and the dominant insertion's fwd/rev
        // are subtracted from the pos+1 reference variant (refFwdOut/refRevOut). callVariantsSomatic
        // previously omitted all of this and used raw refCoverage, over-reporting Depth for complex
        // insertions (e.g. chr1:1647969 GAG>ATGAA read 200 instead of 160).
        int finalTotalCov = totalCov;
        int refFwdOut = refVar ? refVar->varsCountOnForward : 0;
        int refRevOut = refVar ? refVar->varsCountOnReverse : 0;
        std::map<std::string,int> insTtcov;
        {
            auto c1it = vd.refCoverage.find(position + 1);
            int cov1 = (c1it != vd.refCoverage.end()) ? c1it->second : -1;
            int subFwd = 0, subRev = 0;
            auto insR = vd.insertionVariants.find(position);
            if (insR != vd.insertionVariants.end()) {
                int runningCov = totalCov;
                for (const auto& [al, vv] : insR->second) {     // std::map sorted == Java Collections.sort
                    if (al.find('&') != std::string::npos && cov1 >= 0) runningCov = cov1;
                    int ttcov = runningCov;
                    if (vv.varsCount > runningCov && vv.extracnt != 0 && vv.varsCount - runningCov < vv.extracnt) ttcov = vv.varsCount;
                    if (ttcov < vv.varsCount) {
                        ttcov = vv.varsCount;
                        if (cov1 >= 0 && ttcov < cov1 - vv.varsCount) {
                            ttcov = cov1;
                            subFwd += vv.varsCountOnForward; subRev += vv.varsCountOnReverse;
                        }
                        runningCov = ttcov;
                    }
                    insTtcov[al] = ttcov;
                }
                finalTotalCov = runningCov;
            }
            if (finalTotalCov > totalCov) {   // totalCov == refCoverage[position]
                auto p1 = vd.nonInsertionVariants.find(position + 1);
                if (p1 != vd.nonInsertionVariants.end() && ref.has(position + 1)) {
                    auto rv1 = p1->second.find(std::string(1, ref.at(position + 1)));
                    if (rv1 != p1->second.end()) {
                        refFwdOut = rv1->second.varsCountOnForward - subFwd;
                        refRevOut = rv1->second.varsCountOnReverse - subRev;
                    }
                }
            }
        }

        // Reference component of the strand-bias flag: the ref variant's OWN frozen flag (from its
        // getDir counts at position), NOT recomputed from the re-sourced RefFwd/RefRev. Identical to
        // callVariants (line 350) / ToVarsBuilder line 937-941.
        std::string refBiasFlag = (refVar && refVar->varsCount != 0)  // ToVarsBuilder.java:432: only varsCount == 0 is skipped; a negative count still gets its flag
            ? std::to_string(strandBias(refVar->varsCountOnForward, refVar->varsCountOnReverse,
                                        cfg.minBiasReads == 0 ? 2 : cfg.minBiasReads, cfg.bias))
            : "0";

        // genotype1: identical to callVariants.
        std::string positionGenotype1;
        {
            double refFreqG = (refVar && totalCov > 0) ? (double)refVar->varsCount / totalCov : 0;
            if (refVar && refFreqG >= freq) {
                positionGenotype1 = std::string(1, refBase);
            } else {
                const std::string* best = nullptr;
                double bestKey = 0;
                auto consider = [&](const std::string& al, const Variation& vv) {
                    if (al.size() == 1 && al[0] == refBase) return;
                    if (vv.varsCount == 0) return;
                    double q = roundHalfEven("0.0", vv.meanQuality / (double)vv.varsCount);
                    double key = q * (double)vv.varsCount;
                    if (best == nullptr || key > bestKey || (key == bestKey && al < *best)) {
                        best = &al; bestKey = key;
                    }
                };
                for (const auto& [al, vv] : alleleMap) consider(al, vv);
                auto insG = vd.insertionVariants.find(position);
                if (insG != vd.insertionVariants.end())
                    for (const auto& [al, vv] : insG->second) consider(al, vv);
                if (best) positionGenotype1 = *best;
                else positionGenotype1 = std::string(1, refBase);
            }
            if (!positionGenotype1.empty() && positionGenotype1[0] == '+') {
                size_t dp = positionGenotype1.find("<dup");
                if (dp != std::string::npos) {
                    size_t ns = dp + 4, ne = ns;
                    while (ne < positionGenotype1.size() && isdigit((unsigned char)positionGenotype1[ne])) ne++;
                    int dupCount = std::stoi(positionGenotype1.substr(ns, ne - ns));
                    positionGenotype1 = "+" + std::to_string(cfg.SVFLANK + dupCount);
                } else {
                    positionGenotype1 = "+" + std::to_string((int)positionGenotype1.size() - 1);
                }
            }
        }

        SomaticPosition sp;
        sp.position = position;
        sp.refHicnt = refHicnt;
        sp.refMeanMapq = refMeanMapq;
        if (isSVpos) sp.sv = std::to_string(svIt->second.splits) + "-" +
                             std::to_string(svIt->second.pairs) + "-" +
                             std::to_string(svIt->second.clusters);
        // Reference-allele variant (Vars.referenceVariant): the ref base treated as a Variant, with the
        // same field mapping as a normal SNV variant. Consumed by the somatic LOH/StrongLOH paths.
        if (refVar) {
            Variant rv;
            rv.startPosition = position; rv.endPosition = position;
            rv.refallele = std::string(1, refBase);
            rv.varallele = std::string(1, refBase);
            rv.totalPosCoverage = totalCov;
            // The reference variant carries NO alt: its position/alt counts are 0 and the ref reads live
            // in refFwd/refRev. Its mean stats still come from the ref reads (refVar->varsCount denom).
            rv.varsCount = 0;
            rv.varFwd = 0; rv.varRev = 0;
            rv.refFwd = refVar->varsCountOnForward; rv.refRev = refVar->varsCountOnReverse;
            rv.frequency = 0;
            rv.pmean = refVar->varsCount ? refVar->meanPosition / refVar->varsCount : 0;
            rv.qmean = refVar->varsCount ? refVar->meanQuality / refVar->varsCount : 0;
            rv.mapq  = refVar->varsCount ? refVar->meanMappingQuality / refVar->varsCount : 0;
            // ToVarsBuilder rounds numberOfMismatches to 1 dp at construction (roundHalfEven("0.0", ..)).
            // The printer's "nm > 0 ? %.1f : 0" test then sees the rounded value, so an nm of e.g. 0.04
            // becomes 0.0 and prints "0" -- not "0.0" as raw 0.04 would. Match that here for the ref block.
            rv.nm    = refVar->varsCount ? roundHalfEven("0.0", refVar->numberOfMismatches / refVar->varsCount) : 0;
            rv.pstd  = refVar->pstd ? 1 : 0;
            rv.qstd  = refVar->qstd ? 1 : 0;
            rv.hicnt = refVar->highQualityReadsCount; rv.hicov = hicov;
            rv.hifreq = hicov > 0 ? (double)refVar->highQualityReadsCount / hicov : 0;
            rv.extrafreq = (refVar->extracnt != 0 && totalCov > 0) ? (double)refVar->extracnt / totalCov : 0;
            rv.qratio = refVar->lowQualityReadsCount > 0
                      ? (double)refVar->highQualityReadsCount / refVar->lowQualityReadsCount
                      : (double)refVar->highQualityReadsCount / 0.5;
            rv.bias = std::to_string(strandBias(rv.refFwd, rv.refRev, cfg.minBiasReads == 0 ? 2 : cfg.minBiasReads, cfg.bias))
                    + ";" + std::to_string(strandBias(rv.varFwd, rv.varRev, cfg.minBiasReads == 0 ? 2 : cfg.minBiasReads, cfg.bias));
            rv.duprate = vd.duprate();
            rv.vartype = classifyType(rv.refallele, rv.varallele);
            rv.descriptionString = std::string(1, refBase);
            rv.debug = dbg;
            {
                std::string genotype = positionGenotype1 + "/" + std::string(1, refBase);
                std::string cleaned;
                for (char ch : genotype) { if (ch == '&' || ch == '#') continue; cleaned += (ch == '^') ? 'i' : ch; }
                rv.genotype = cleaned;
            }
            for (int i = 20; i >= 1; --i) if (position - i >= 1 && ref.has(position - i)) rv.leftseq += ref.at(position - i);
            for (int i = 1; i <= 20; ++i) if (ref.has(position + i)) rv.rightseq += ref.at(position + i);
            sp.referenceVariant = std::move(rv);
            sp.hasRef = true;
        }
        if (cfg.doPileup && cfg.amplicon) {
            // AmpliconPostProcessModule input with -p: collectReferenceVariants always runs updateRefVariant
            // (ToVarsBuilder.java:963), so the reference Variant is the full reference row; a position with
            // neither variants nor reference variant gets `new Variant()` (java:955).
            std::string svs = sp.sv;
            if (refVar) {
                sp.referenceVariant = makePileupRef(cfg, vd, position, refBase, *refVar, hicov, totalCov, finalTotalCov,
                                                    refFwdOut, refRevOut, refBiasFlag, svs);
                sp.referenceVariant.debug = dbg;
                sp.hasRef = true;
            } else {
                sp.hasRef = false;
                sp.noRefMarker = true;   // resolved after the variants are recorded
            }
        }

        // Records a built variant into the position group with good flag + description string.
        auto record = [&](Variant&& var, const std::string& desc) {
            var.descriptionString = desc;
            var.debug = dbg;
            // isGoodVar sees the Java-rounded frequency so a variant at exactly -f (rounds to 0.0100)
            // is retained; the stored frequency stays raw (formatting rounds identically for output).
            Variant probe = var;
            roundProbeForFilter(probe);
            var.good = isGoodVar(cfg, probe, refHicnt, roundN(refMeanMapq, 1), vd.splice);
            if (cfg.disableSV && hasAnySV(var.varallele)) return;   // ToVarsBuilder.java:951
            sp.variants.push_back(std::move(var));
        };

        for (const auto& [allele, v] : alleleMap) {
            if (allele.size() == 1 && allele[0] == refBase) continue;
            // Somatic keeps every allele (even below -r) so the cross-sample descriptionString lookups
            // (LOH / paired match) can find it; -r only gates the good flag via isGoodVar.
            // Field math is identical to callVariants (Java uses ONE builder for simple and somatic):
            // the frequency denominator is ttcov (raised to varsCount when over-covered but explained by
            // extracnt), the Depth is the createInsertion-reconciled finalTotalCov, and RefFwd/RefRev are
            // the position+1 re-sourced refFwdOut/refRevOut (ToVarsBuilder collectReferenceVariants
            // 629-635 + line 932-934). Previously somatic used raw totalCov and raw refVar counts, which
            // over/under-reported Depth and ref-strand at complex-indel / co-located-insertion loci.
            int ttcov = totalCov;
            if (v.varsCount > totalCov && v.extracnt > 0 && v.varsCount - totalCov < v.extracnt) ttcov = v.varsCount;
            double af = ttcov > 0 ? (double)v.varsCount / (double)ttcov : 0.0;

            Variant var;
            var.startPosition = position;
            var.endPosition = position;
            var.totalPosCoverage = finalTotalCov;
            var.varsCount = v.varsCount;
            var.varFwd = std::max(0, v.varsCountOnForward);
            var.varRev = std::max(0, v.varsCountOnReverse);
            var.refFwd = std::max(0, refFwdOut); var.refRev = std::max(0, refRevOut);  // adjustVariantCounts (ToVarsBuilder.java:496-516)
            var.frequency = af;
            var.pmean = v.varsCount ? v.meanPosition / v.varsCount : 0;
            var.qmean = v.varsCount ? v.meanQuality / v.varsCount : 0;
            var.mapq  = v.varsCount ? v.meanMappingQuality / v.varsCount : 0;
            var.nm    = v.varsCount ? v.numberOfMismatches / v.varsCount : 0;
            var.pstd  = v.pstd ? 1 : 0;
            var.qstd  = v.qstd ? 1 : 0;
            var.hicnt = v.highQualityReadsCount;
            var.hicov = hicov;
            var.hifreq = round4(hicov > 0 ? (double)v.highQualityReadsCount / hicov : 0);   // Java stores HiAF pre-rounded (ToVarsBuilder roundHalfEven "0.0000"): tiny non-zero prints "0"
            var.extrafreq = (v.extracnt != 0 && ttcov > 0) ? (double)v.extracnt / ttcov : 0;
            var.qratio = v.lowQualityReadsCount > 0
                       ? (double)v.highQualityReadsCount / v.lowQualityReadsCount
                       : (double)v.highQualityReadsCount / 0.5;
            var.bias = refBiasFlag
                     + ";" + std::to_string(strandBias(var.varFwd, var.varRev, cfg.minBiasReads == 0 ? 2 : cfg.minBiasReads, cfg.bias));
            var.duprate = vd.duprate();

            if (allele.find('&') != std::string::npos && allele[0] != '-' && allele[0] != '+') {   // MNV / complex (e.g. "A&CG" -> ACG)
                std::string va;
                for (char ch : allele) if (ch != '&') va += ch;
                var.varallele = va;
                std::string ra;
                for (int k = 0; k < (int)va.size(); ++k) ra += ref.at(position + k);
                var.refallele = ra;
                var.endPosition = position + (int)va.size() - 1;
                std::string t1, t2;
                for (int q = position - 30; q <= position + 1; ++q) if (q >= 1) t1 += ref.at(q);
                for (int q = position + 2; q <= position + 70; ++q) t2 += ref.at(q);
                MSIResult m = findMSI(t1, t2);
                var.msi = m.msi; var.shift3 = m.shift3; var.msint = m.msintLen;
            } else if (allele[0] == '+') {
                var.refallele = std::string(1, refBase);
                var.varallele = std::string(1, refBase) + allele.substr(1);
            } else if (allele[0] == '-' && allele.find("<inv") != std::string::npos) {
                // Split-read inversion (findsv): rendered as <INV> with genotype2 "<INV{N}>".
                int dl = std::stoi(allele.substr(1));
                var.varallele = "<INV>";
                var.refallele = std::string(1, refBase);
                var.startPosition = position;
                var.endPosition = position + dl - 1;
                if (dl < cfg.SVMINLEN) {
                    std::string leftseq, tseq;
                    for (int q = std::max(position - 70, 1); q <= position - 1; ++q) if (ref.has(q)) leftseq += ref.at(q);
                    for (int q = position; q <= position + dl + 70; ++q) if (ref.has(q)) tseq += ref.at(q);
                    std::string t1 = tseq.substr(0, std::min((size_t)dl, tseq.size()));
                    std::string t2 = tseq.size() > (size_t)dl ? tseq.substr(dl) : std::string();
                    MSIResult m = findMSI(t1, t2, leftseq);
                    MSIResult m2 = findMSI(leftseq, t2);
                    double msi = m.msi; int shift3 = m.shift3; int msint = m.msintLen;
                    if (msi < m2.msi) { msi = m2.msi; msint = m2.msintLen; }
                    if (dl > 0 && msi <= (double)shift3 / dl) msi = (double)shift3 / dl;
                    var.msi = msi; var.shift3 = shift3; var.msint = msint;
                }
            } else if (allele[0] == '-') {             // deletion "-N" (possibly with complex tail &/#/^)
                int dl = std::stoi(allele.substr(1));
                bool complexDel = allele.find('&') != std::string::npos ||
                                  allele.find('#') != std::string::npos ||
                                  allele.find('^') != std::string::npos;
                char anchor = ref.has(position - 1) ? ref.at(position - 1) : refBase;
                // ToVarsBuilder: only a simple deletion shifts startPosition-- (complex "&/#/^" skips the block).
                var.startPosition = complexDel ? position : position - 1;
                var.endPosition = position + dl - 1;
                if (dl >= cfg.SVMINLEN) {
                    var.varallele = "<DEL>";
                    var.refallele = ref.has(var.startPosition) ? std::string(1, ref.at(var.startPosition)) : "";
                    // ToVarsBuilder 796-802 / vardict.pl 2330-2334: the <DEL> depth reset to
                    // refCoverage[startPosition-1] (and the positionCoverage clamp + frequency recompute)
                    // lives INSIDE the AMP_ATGC ('&[ATGC]+') match block, so it applies ONLY to a
                    // matched-sequence deletion ("-N&ATGC"). A plain structural deletion keeps
                    // totalPosCoverage = refCoverage[position] and the frequency computed above.
                    bool ampMatch = false;
                    { auto a = allele.find('&');
                      if (a != std::string::npos && a + 1 < allele.size()) {
                          char c = allele[a + 1];
                          ampMatch = (c == 'A' || c == 'T' || c == 'G' || c == 'C');
                      } }
                    if (ampMatch) {
                        // AMP_ATGC: endPosition += extra.length (ToVarsBuilder.java:765-777)
                        { size_t a = allele.find('&'); int extraLen = 0;
                          for (size_t z = a + 1; z < allele.size(); ++z) { char c = allele[z]; if (c=='A'||c=='T'||c=='G'||c=='C') extraLen++; else break; }
                          var.endPosition += extraLen; }
                        int tpc = var.totalPosCoverage;
                        auto cprev = vd.refCoverage.find(var.startPosition - 1);
                        if (cprev != vd.refCoverage.end()) tpc = cprev->second;
                        if (v.varsCount > tpc) tpc = v.varsCount;
                        var.totalPosCoverage = tpc;
                        var.frequency = tpc > 0 ? (double)v.varsCount / tpc : 0;
                    }
                } else {
                    std::string leftseq, tseq;
                    for (int q = std::max(position - 70, 1); q <= position - 1; ++q) if (ref.has(q)) leftseq += ref.at(q);
                    for (int q = position; q <= position + dl + 70; ++q) if (ref.has(q)) tseq += ref.at(q);
                    std::string t1 = tseq.substr(0, std::min((size_t)dl, tseq.size()));
                    std::string t2 = tseq.size() > (size_t)dl ? tseq.substr(dl) : std::string();
                    MSIResult m = findMSI(t1, t2, leftseq);
                    MSIResult m2 = findMSI(leftseq, t2);
                    double msi = m.msi; int shift3 = m.shift3; int msint = m.msintLen;
                    if (msi < m2.msi) { msi = m2.msi; msint = m2.msintLen; }
                    if (dl > 0 && msi <= (double)shift3 / dl) msi = (double)shift3 / dl;
                    var.msi = msi; var.shift3 = shift3; var.msint = msint;
                    if (cfg.moveIndelsTo3 && !complexDel) var.startPosition += shift3;   // -3: ToVarsBuilder.java:731
                    if (!complexDel) {
                        std::string delseq;
                        for (int i = 0; i < dl; ++i) if (ref.has(position + i)) delseq += ref.at(position + i);
                        var.varallele = std::string(1, anchor);
                        var.refallele = std::string(1, anchor) + delseq;
                    } else {
                        // Complex deletion "-N&ss"/"-N^ins"/"-N#seg^tail": the 5' anchor is NOT
                        // prepended; seed refallele with deleted bases, varallele with the tail, then
                        // apply the AMP_ATGC/HASH_CARET/CARET grammar (ToVarsBuilder 765-846).
                        std::string varAll = allele.substr(1);       // drop '-'
                        { size_t z = 0; while (z < varAll.size() && isdigit((unsigned char)varAll[z])) z++; varAll = varAll.substr(z); }
                        std::string refAll;
                        for (int i = position; i <= position + dl - 1; ++i) if (ref.has(i)) refAll += ref.at(i);
                        int sp2 = position, ep = position + dl - 1;
                        std::string dummy;
                        applyComplexGrammar(allele, ref, refAll, varAll, sp2, ep, dummy);
                        var.refallele = refAll; var.varallele = varAll;
                        var.startPosition = sp2; var.endPosition = ep;
                    }
                }
            } else {
                var.refallele = std::string(1, refBase);
                var.varallele = allele;
                std::string tseq1, tseq2;
                for (int q = position - 30; q <= position + 1; ++q) if (q >= 1) tseq1 += ref.at(q);
                for (int q = position + 2; q <= position + 70; ++q) tseq2 += ref.at(q);
                MSIResult m = findMSI(tseq1, tseq2);
                var.msi = m.msi; var.shift3 = m.shift3; var.msint = m.msintLen;
            }
            var.vartype = classifyType(var.refallele, var.varallele);
            {
                // genotype2 of a structural inversion is the COMPACT token "<INV{deletionLength}>"
                // (ToVarsBuilder.java:718-724), NOT the raw expanded "-N^...<invM>..." description.
                // The callVariants copy already does this; the somatic copy must match byte-for-byte.
                auto rawDesc = [&](const std::string& a) -> std::string {
                    if (!a.empty() && a[0] == '+') return "+" + std::to_string((int)a.size() - 1);
                    if (a.size() > 1 && a[0] == '-' && a.find("<inv") != std::string::npos)
                        return "<INV" + a.substr(1, a.find('^') - 1) + ">"; // split-read INV -> "<INV{N}>"
                    return a;
                };
                std::string g1 = positionGenotype1;
                std::string g2 = rawDesc(allele);
                int gEnd = position;
                if (!allele.empty() && allele[0] == '-') {
                    int dl = 0; size_t k = 1; while (k < allele.size() && isdigit((unsigned char)allele[k])) { dl = dl*10 + (allele[k]-'0'); ++k; }
                    gEnd = position + dl - 1;
                }
                auto ampAppend = [&](const std::string& s) -> std::string {
                    auto amp = s.find('&');
                    if (amp == std::string::npos) return std::string();
                    std::string grp;
                    for (size_t i = amp + 1; i < s.size(); ++i) {
                        char cc = s[i];
                        if (cc=='A'||cc=='T'||cc=='G'||cc=='C') grp += cc; else break;
                    }
                    return grp;
                };
                auto joinRefLocal = [&](int from, int to) -> std::string {
                    std::string r;
                    for (int i = from; i <= to; ++i) if (ref.has(i)) r += ref.at(i);
                    return r;
                };
                std::string extra = ampAppend(allele);
                if (!extra.empty()) {
                    std::string tch = joinRefLocal(gEnd + 1, gEnd + (int)extra.size());
                    g1 += tch;
                    gEnd += (int)extra.size();
                    std::string va = allele; auto amp = va.find('&'); if (amp != std::string::npos) va.erase(amp, 1);
                    std::string vextra = ampAppend(va);
                    if (!vextra.empty()) {
                        std::string tch2 = joinRefLocal(gEnd + 1, gEnd + (int)vextra.size());
                        g1 += tch2;
                        gEnd += (int)vextra.size();
                    }
                }
                hashCaretGenotype(allele, g1, g2);
                std::string genotype = g1 + "/" + g2;
                std::string cleaned;
                for (char ch : genotype) { if (ch == '&' || ch == '#') continue; cleaned += (ch == '^') ? 'i' : ch; }
                var.genotype = cleaned;
            }
            crisprAdjust(cfg, ref, var);
            for (int i = 20; i >= 1; --i) if (var.startPosition - i >= 1 && ref.has(var.startPosition - i)) var.leftseq += ref.at(var.startPosition - i);
            for (int i = 1; i <= 20; ++i) if (ref.has(var.endPosition + i)) var.rightseq += ref.at(var.endPosition + i);

            record(std::move(var), allele);
        }

        auto insIt = vd.insertionVariants.find(position);
        if (insIt != vd.insertionVariants.end()) {
            // Same running-hicov bump as callVariants / ToVarsBuilder.createInsertion.
            int insHicov = hicov;
            for (const auto& [allele, v] : insIt->second) {   // std::map sorted == Java Collections.sort
                if (insHicov < v.highQualityReadsCount) insHicov = v.highQualityReadsCount;
                // Depth is the reconciled finalTotalCov; the frequency/extraFrequency denominator is the
                // per-insertion insTtcov (ToVarsBuilder.createInsertion), which can exceed the position
                // Depth. refFwd/refRev are re-sourced (refFwdOut/refRevOut) exactly like the simple builder.
                auto ttIt = insTtcov.find(allele);
                int insCov = (ttIt != insTtcov.end()) ? ttIt->second : totalCov;
                double af = insCov > 0 ? (double)v.varsCount / (double)insCov : 0.0;
                Variant var;
                var.startPosition = position; var.endPosition = position;
                var.totalPosCoverage = finalTotalCov; var.varsCount = v.varsCount;
                var.varFwd = std::max(0, v.varsCountOnForward); var.varRev = std::max(0, v.varsCountOnReverse);
                var.refFwd = std::max(0, refFwdOut); var.refRev = std::max(0, refRevOut);  // adjustVariantCounts (ToVarsBuilder.java:496-516)
                var.frequency = af;
                // ToVarsBuilder.createInsertion sets extraFrequency = extracnt / insCov (same denominator
                // as frequency). The somatic insertion loop previously used raw totalCov and omitted
                // ExtraAF entirely (col24 stuck at 0); mirror the simple builder's line 673.
                var.extrafreq = (v.extracnt != 0 && insCov > 0) ? (double)v.extracnt / insCov : 0;
                var.pmean = v.varsCount ? v.meanPosition / v.varsCount : 0;
                var.qmean = v.varsCount ? v.meanQuality / v.varsCount : 0;
                var.mapq  = v.varsCount ? v.meanMappingQuality / v.varsCount : 0;
                var.nm    = v.varsCount ? v.numberOfMismatches / v.varsCount : 0;
                var.pstd  = v.pstd ? 1 : 0;
                var.qstd  = v.qstd ? 1 : 0;
                var.hicnt = v.highQualityReadsCount; var.hicov = insHicov;
                // A complex insertion ("+X&Y", "+...#...^...") carries a matched-sequence / indel tail
                // from CigarParser's M+I bridging; decode it into the realized ref/var alleles and
                // adjusted positions (ToVarsBuilder). Simple insertions keep the fast path + MSI.
                bool hasDup = allele.find("<dup") != std::string::npos;
                bool complexIns = allele.find('&') != std::string::npos ||
                                  allele.find('#') != std::string::npos ||
                                  hasDup;
                std::string refAll = std::string(1, refBase);
                std::string varAll = std::string(1, refBase) + allele.substr(1);
                int startPos = position, endPos = position;
                double refFreq = (refVar && totalCov > 0) ? (double)refVar->varsCount / totalCov : 0;
                std::string g2 = "+" + std::to_string((int)allele.size() - 1);
                // genotype1 is the position's dominant description (shared with the non-insertion rows,
                // ToVarsBuilder.collectReferenceVariants genotype1current) -- NOT this insertion's own
                // length. A non-dominant insertion (e.g. a +5 where a +8 dominates) must still show the
                // dominant "+8" as genotype1.
                std::string g1 = positionGenotype1;
                if (hasDup || !complexIns) {
                    // ToVarsBuilder DUP rendering (lines 690-703): a tandem duplication marked with a
                    // <dupN> tag (realignlgins), or any insertion longer than SVMINLEN, is spelled as
                    // <DUP>. The <dupN> count drives endPosition and genotype2 (2*SVFLANK + dupCount).
                    if ((int)varAll.size() > cfg.SVMINLEN) { endPos += (int)varAll.size(); varAll = "<DUP>"; }
                    size_t dp = varAll.find("<dup");
                    if (dp != std::string::npos) {
                        int dupCount = std::atoi(varAll.c_str() + dp + 4);
                        endPos = startPos + (2 * Config::SVFLANK + dupCount) - 1;
                        g2 = "+" + std::to_string(2 * Config::SVFLANK + dupCount);
                        varAll = "<DUP>";
                    }
                    var.vartype = classifyType(refAll, varAll);
                } else {
                    applyComplexGrammar(allele, ref, refAll, varAll, startPos, endPos, g1);
                    var.vartype = classifyType(refAll, varAll);
                }
                // SV_info: an insertion anchored at an SV-marked position (e.g. realignlgins DUP)
                // shares the position-level "<splits>-<pairs>-<clusters>" string (ToVarsBuilder).
                if (isSVpos) var.svInfo = std::to_string(svIt->second.splits) + "-" +
                                          std::to_string(svIt->second.pairs) + "-" +
                                          std::to_string(svIt->second.clusters);
                var.refallele = refAll;
                var.varallele = varAll;
                var.startPosition = startPos;
                var.endPosition = endPos;
                {
                    hashCaretGenotype(allele, g1, g2);
                    std::string genotype = g1 + "/" + g2;
                    std::string cleaned;
                    for (char ch : genotype) { if (ch == '&' || ch == '#') continue; cleaned += (ch == '^') ? 'i' : ch; }
                    var.genotype = cleaned;
                }
                var.hifreq = round4(insHicov > 0 ? (double)v.highQualityReadsCount / insHicov : 0);   // Java stores HiAF pre-rounded (ToVarsBuilder roundHalfEven "0.0000"): tiny non-zero prints "0"
                var.duprate = vd.duprate();
                if (!complexIns) {   // MSI is skipped for complex insertions (proceedVrefIsInsertion not called)
                    std::string ins = allele.substr(1);
                    std::string leftseq, tseq2;
                    for (int q = position - 50; q <= position; ++q) if (q >= 1) leftseq += ref.at(q);
                    for (int q = position + 1; q <= position + 70; ++q) tseq2 += ref.at(q);
                    MSIResult m = findMSI(ins, tseq2, leftseq);
                    MSIResult m2 = findMSI(leftseq, tseq2);
                    double msi = m.msi; int msint = m.msintLen;
                    if (msi < m2.msi) { msi = m2.msi; msint = m2.msintLen; }
                    if (!ins.empty() && msi <= m.shift3 / (double)ins.size()) msi = m.shift3 / (double)ins.size();
                    var.msi = msi; var.shift3 = m.shift3; var.msint = msint;
                    if (cfg.moveIndelsTo3) { var.startPosition += m.shift3; var.endPosition += m.shift3; }   // -3: ToVarsBuilder.java:685
                }
                var.qratio = v.lowQualityReadsCount > 0
                           ? (double)v.highQualityReadsCount / v.lowQualityReadsCount
                           : (double)v.highQualityReadsCount / 0.5;
                var.bias = refBiasFlag
                         + ";" + std::to_string(strandBias(var.varFwd, var.varRev, cfg.minBiasReads, cfg.bias));
                crisprAdjust(cfg, ref, var);
                for (int i = 20; i >= 1; --i) if (var.startPosition - i >= 1 && ref.has(var.startPosition - i)) var.leftseq += ref.at(var.startPosition - i);
                for (int i = 1; i <= 20; ++i) if (ref.has(var.endPosition + i)) var.rightseq += ref.at(var.endPosition + i);
                // Insertion description strings are stored under "+<seq>" like createInsertion's key.
                record(std::move(var), allele);
            }
        }

        // sortVariants: rounded meanQuality * positionCoverage descending, tie-break description asc.
        std::sort(sp.variants.begin(), sp.variants.end(), [](const Variant& a, const Variant& b) {
            double ka = roundHalfEven("0.0", a.qmean) * a.varsCount;
            double kb = roundHalfEven("0.0", b.qmean) * b.varsCount;
            if (ka != kb) return ka > kb;
            return a.descriptionString < b.descriptionString;
        });

        if (sp.noRefMarker && sp.variants.empty()) { sp.referenceVariant = Variant(); sp.referenceVariant.vartype = ""; sp.referenceVariant.genotype = "0"; sp.hasRef = true; }
        out.push_back(std::move(sp));
    }
    // Positions come from a std::map (nonInsertionVariants) and are already ascending; keep it explicit.
    std::sort(out.begin(), out.end(), [](const SomaticPosition& a, const SomaticPosition& b) {
        return a.position < b.position;
    });
    return out;
}

} // namespace vardict
