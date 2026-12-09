#include "realigner.hpp"
#include "util.hpp"
#include "verbose.hpp"
#include "simd.hpp"
#include <cstring>
#include <algorithm>
#include <vector>
#include <string>
#include <set>
#include <unordered_set>
#include <cmath>

namespace vardict {

// ---- small helpers (VariationUtils) -------------------------------------------------------------

// VariationRealigner.addVarFactor: scale every count of a variation by (1 + factor). Used to lift a
// split-read deletion's counts to the coverage implied by its supporting discordant pairs (svcov).
static void addVarFactor(Variation& v, double factor) {
    if (factor < -1) return;
    v.varsCount += (int)(factor * v.varsCount);
    v.highQualityReadsCount += (int)(factor * v.highQualityReadsCount);
    v.lowQualityReadsCount += (int)(factor * v.lowQualityReadsCount);
    v.meanPosition += factor * v.meanPosition;
    v.meanQuality += factor * v.meanQuality;
    v.meanMappingQuality += factor * v.meanMappingQuality;
    v.numberOfMismatches += factor * v.numberOfMismatches;
    v.addDir(true, (int)(factor * v.getDir(true)));
    v.addDir(false, (int)(factor * v.getDir(false)));
}

// StructuralVariantsProcessor.markSV: mark reciprocal DEL clusters overlapping [start,end] used and
// return {svcov, clusters, pairs} (defined after isOverlapSV; forward-declared for realignlgdel).
struct SVMark { int cov; int clusters; int pairs; };
static SVMark markSV(int start, int end, std::initializer_list<std::vector<Sclip>*> lists, int rlen);

static void correctCnt(Variation& v) {
    if (v.varsCount < 0) v.varsCount = 0;
    if (v.highQualityReadsCount < 0) v.highQualityReadsCount = 0;
    if (v.lowQualityReadsCount < 0) v.lowQualityReadsCount = 0;
    if (v.meanPosition < 0) v.meanPosition = 0;
    if (v.meanQuality < 0) v.meanQuality = 0;
    if (v.meanMappingQuality < 0) v.meanMappingQuality = 0;
    if (v.getDir(true) < 0) v.addDir(true, -v.getDir(true));
    if (v.getDir(false) < 0) v.addDir(false, -v.getDir(false));
}

// VariationUtils.adjCnt (3-arg). referenceVar may be null.
static void adjCnt(Variation& varToAdd, const Variation& variant, Variation* referenceVar) {
    varToAdd.varsCount += variant.varsCount;
    varToAdd.extracnt += variant.varsCount;
    varToAdd.highQualityReadsCount += variant.highQualityReadsCount;
    varToAdd.lowQualityReadsCount += variant.lowQualityReadsCount;
    varToAdd.meanPosition += variant.meanPosition;
    varToAdd.meanQuality += variant.meanQuality;
    varToAdd.meanMappingQuality += variant.meanMappingQuality;
    varToAdd.numberOfMismatches += variant.numberOfMismatches;
    varToAdd.pstd = true;
    varToAdd.qstd = true;
    varToAdd.addDir(true, variant.getDir(true));
    varToAdd.addDir(false, variant.getDir(false));
    if (VERBOSE) {   // VariationUtils.java:290-296
        std::string refCnt = (referenceVar && referenceVar->varsCount != 0) ? std::to_string(referenceVar->varsCount) : "NA";
        vlog("    AdjCnt: '+' ", varToAdd.varsCount, " ", variant.varsCount, " ", varToAdd.getDir(false), " ", variant.getDir(false), " Ref: ", refCnt, "\n",
             "    AdjCnt: '-' ", varToAdd.varsCount, " ", variant.varsCount, " ", varToAdd.getDir(true), " ", variant.getDir(true), " Ref: ", refCnt, "\n");
    }
    if (!referenceVar) return;
    referenceVar->varsCount -= variant.varsCount;
    referenceVar->highQualityReadsCount -= variant.highQualityReadsCount;
    referenceVar->lowQualityReadsCount -= variant.lowQualityReadsCount;
    referenceVar->meanPosition -= variant.meanPosition;
    referenceVar->meanQuality -= variant.meanQuality;
    referenceVar->meanMappingQuality -= variant.meanMappingQuality;
    referenceVar->numberOfMismatches -= variant.numberOfMismatches;
    referenceVar->subDir(true, variant.getDir(true));
    referenceVar->subDir(false, variant.getDir(false));
    correctCnt(*referenceVar);
}
static void adjCnt(Variation& a, const Variation& b) { adjCnt(a, b, nullptr); }

// VariationRealigner.adjRefCnt
static void adjRefCnt(Variation& tv, Variation* ref, int len) {
    if (!ref) return;
    if (VERBOSE) {   // VariationRealigner.java:2404
        std::string refCnt = ref->varsCount != 0 ? std::to_string(ref->varsCount) : "NA";
        vlog("    AdjRefCnt: '+' ", ref->varsCount, " ", tv.varsCount, " ", ref->getDir(false), " ", tv.getDir(false), " Ref: ", refCnt, "\n",
             "    AdjRefCnt: '-' ", ref->varsCount, " ", tv.varsCount, " ", ref->getDir(true), " ", tv.getDir(true), " Ref: ", refCnt, "\n");
    }
    double mp = tv.varsCount ? tv.meanPosition / tv.varsCount : 0;
    double f = tv.meanPosition != 0 ? (mp - len + 1) / mp : 0;
    if (f < 0) return;
    if (f > 1) f = 1;
    ref->varsCount -= (int)(f * tv.varsCount);
    ref->highQualityReadsCount -= (int)(f * tv.highQualityReadsCount);
    ref->lowQualityReadsCount -= (int)(f * tv.lowQualityReadsCount);
    ref->meanPosition -= f * tv.meanPosition;
    ref->meanQuality -= f * tv.meanQuality;
    ref->meanMappingQuality -= f * tv.meanMappingQuality;
    ref->numberOfMismatches -= f * tv.numberOfMismatches;
    ref->subDir(true, (int)(f * tv.getDir(true)));
    ref->subDir(false, (int)(f * tv.getDir(false)));
    correctCnt(*ref);
}

// VariationRealigner.adjRefFactor
static void adjRefFactor(Variation* ref, double f) {
    if (!ref) return;
    if (f > 1) f = 1;
    if (f < -1) return;
    if (VERBOSE) vlog("    AdjRefFactor: ", ref->varsCount, " ", f, "\n");   // VariationRealigner.java:2450
    int oldCnt = ref->varsCount;
    ref->varsCount -= (int)(f * ref->varsCount);
    ref->highQualityReadsCount -= (int)(f * ref->highQualityReadsCount);
    ref->lowQualityReadsCount -= (int)(f * ref->lowQualityReadsCount);
    double factorCnt = oldCnt != 0 ? std::abs(ref->varsCount - oldCnt) / (double)oldCnt : 1;
    if ((f < 0 && factorCnt > 0) || (f > 0 && factorCnt < 0)) factorCnt = -factorCnt;
    ref->meanPosition -= ref->meanPosition * factorCnt;
    ref->meanQuality -= ref->meanQuality * factorCnt;
    ref->meanMappingQuality -= ref->meanMappingQuality * factorCnt;
    ref->numberOfMismatches -= f * ref->numberOfMismatches;
    ref->varsCountOnForward -= (int)(f * ref->varsCountOnForward);
    ref->varsCountOnReverse -= (int)(f * ref->varsCountOnReverse);
    correctCnt(*ref);
}

static std::string joinRef(Reference& ref, int from, int to) {
    std::string s;
    for (int i = from; i <= to; ++i) if (ref.has(i)) s += ref.at(i);
    return s;
}

// VariationUtils.joinRef(Map,int,double) overload: iterates with a STRICT `i < to` (exclusive upper
// bound), unlike the int overload's inclusive `i <= to`. Used by realignlgins30's tandem-duplication
// branch, where the bound is a floating-point expression.
static std::string joinRef(Reference& ref, int from, double to) {
    std::string s;
    for (int i = from; i < to; ++i) if (ref.has(i)) s += ref.at(i);
    return s;
}
static std::string joinRefFor5Lgins(Reference& ref, int from, int to, const std::string& seq, const std::string& EXTRA) {
    std::string sb;
    for (int i = from; i <= to; ++i) {
        if (to - i < (int)seq.size() - (int)EXTRA.size()) { char c = charAt(seq, to - i + (int)EXTRA.size()); if (c != (char)-1) sb += c; }
        else if (ref.has(i)) sb += ref.at(i);
    }
    return sb;
}
static std::string joinRefFor3Lgins(Reference& ref, int from, int to, int shift5, const std::string& seq, const std::string& EXTRA) {
    std::string sb;
    for (int i = from; i <= to; ++i) {
        if (i - from >= shift5 && i - from - shift5 < (int)seq.size() - (int)EXTRA.size()) {
            char c = charAt(seq, i - from - shift5 + (int)EXTRA.size()); if (c != (char)-1) sb += c;
        } else if (ref.has(i)) sb += ref.at(i);
    }
    return sb;
}

static Variation& getVariation(PosMap<VarMap>& hash, int pos, const std::string& key) {
    return hash[pos][key];
}
static Variation* getVariationMaybe(PosMap<VarMap>& hash, int pos, char refBase) {
    auto it = hash.find(pos);
    if (it == hash.end()) return nullptr;
    auto vit = it->second.find(std::string(1, refBase));
    return vit == it->second.end() ? nullptr : &vit->second;
}

static int countChar(const std::string& s, char c) { return (int)std::count(s.begin(), s.end(), c); }
static bool islowcomplexseq(const std::string& seq) {
    int len = (int)seq.size();
    if (len == 0) return true;
    int ntcnt = 0;
    for (char c : {'A','T','G','C'}) {
        int k = countChar(seq, c);
        if (k > 0) ntcnt++;
        if (k / (double)len > 0.75) return true;
    }
    return ntcnt < 3;
}

// ismatch: two sequences match with <=MM mismatches and <15% mismatch fraction. dir is +1 or -1.
static bool ismatch(std::string seq1, std::string seq2, int dir, int MM = 3) {
    if (VERBOSE) vlog("    Matching two seqs ", seq1, " ", seq2, " ", dir, " ", MM, "\n");   // VariationRealigner.java:2116
    std::string s2;
    for (char c : seq2) if (c != '#' && c != '^') s2 += c;   // strip #,^
    int mm = 0;
    for (int n = 0; n < (int)seq1.size() && n < (int)s2.size(); ++n) {
        char c2 = charAt(s2, dir * n - (dir == -1 ? 1 : 0));
        if (seq1[n] != c2) mm++;
    }
    return mm <= MM && mm / (double)seq1.size() < 0.15;
}

// VariationRealigner.rmCnt: subtract tv's tallies from vref.
static void rmCnt(Variation& vref, const Variation& tv) {
    vref.varsCount -= tv.varsCount;
    vref.highQualityReadsCount -= tv.highQualityReadsCount;
    vref.lowQualityReadsCount -= tv.lowQualityReadsCount;
    vref.meanPosition -= tv.meanPosition;
    vref.meanQuality -= tv.meanQuality;
    vref.meanMappingQuality -= tv.meanMappingQuality;
    vref.subDir(true, tv.getDir(true));
    vref.subDir(false, tv.getDir(false));
    correctCnt(vref);
}

// VariationRealigner.findbp: slide `sequence` against the reference within indelsize to find a
// breakpoint where it matches with <=3 mismatches (large-indel breakpoint detection).
static int findbp(const std::string& sequence, int startPosition, Reference& ref, int direction,
                  int chrLen, int indelsize) {
    const int maxmm = 3;
    int bp = 0, score = 0;
    int idx = chrLen < 0 ? 0 : chrLen;   // containsKey ? get : 0 (VariationRealigner.java:2348)
    for (int n = 0; n < indelsize; ++n) {
        int mm = 0, i = 0;
        std::set<char> m;
        for (i = 0; i < (int)sequence.size(); ++i) {
            int rp = startPosition + direction * n + direction * i;
            if (rp < 1 || rp > idx) break;
            if (ref.has(rp) && sequence[i] == ref.at(rp)) m.insert(sequence[i]);
            else mm++;
            if (mm > maxmm - n / 100) break;
        }
        if ((int)m.size() < 3) continue;
        if (mm <= maxmm - n / 100 && i >= (int)sequence.size() - 2 && i >= 8 + n / 10 &&
            mm / (double)i < 0.12) {
            int lbp = startPosition + direction * n - (direction < 0 ? direction : 0);
            if (mm == 0 && i == (int)sequence.size()) {
                if (VERBOSE) vlog("  Findbp: ", sequence, " ", startPosition, " ", lbp, " ", mm, " ", i, "\n");   // java:2375
                return lbp;
            }
            else if (i - mm > score) { bp = lbp; score = i - mm; }
        }
    }
    if (VERBOSE && bp != 0) vlog("  Findbp with mismatches: ", sequence, " ", startPosition, " ", bp, " ", direction, " ", score, "\n");   // java:2386
    return bp;
}

// VariationRealigner.ismatchref: does `sequence` match the reference at `position` (stepping by dir)
// with <=MM mismatches and <15% mismatch fraction?
static bool ismatchref(const std::string& sequence, Reference& ref, int position, int dir, int MM = 3) {
    if (VERBOSE) vlog("      Matching REF ", sequence, " ", position, " ", dir, " ", MM, "\n");   // VariationRealigner.java:2712
    int mm = 0;
    for (int n = 0; n < (int)sequence.size(); ++n) {
        int rp = position + dir * n;
        if (!ref.has(rp)) return false;
        char sc = charAt(sequence, dir == 1 ? n : dir * n - 1);
        if (sc != ref.at(rp)) mm++;
    }
    return mm <= MM && mm / (double)sequence.size() < 0.15;
}

// StructuralVariantsProcessor.findMatch: seed-lookup the soft-clip consensus in the reference to
// locate a breakpoint elsewhere in the loaded window (used when findbp fails). Returns {bp, extra}.
struct Match { int bp; std::string extra; };
static Match findMatch(std::string seq, Reference& ref, int position, int dir, int SEED, int MM) {
    if (dir == -1) seq = reverseStr(seq);
    if (VERBOSE) vlog("    Working Match ", position, " ", seq, " ", dir, " SEED: ", SEED, "\n");   // StructuralVariantsProcessor.java:1911
    std::string extra;
    for (int i = (int)seq.size() - SEED; i >= 0; --i) {
        std::string kmer = substr(seq, i, SEED);
        int firstSeed = ref.seedUnique(kmer);
        if (firstSeed <= 0) continue;
        int bp = dir == 1 ? firstSeed - i : firstSeed + (int)seq.size() - i - 1;
        if (ismatchref(seq, ref, bp, dir, MM)) {
            int mm = dir == -1 ? -1 : 0;
            while (ref.has(bp) && charAt(seq, mm) != (char)-1 && ref.at(bp) != charAt(seq, mm)) {
                extra += substr(seq, mm, 1); bp += dir; mm += dir;
            }
            if (!extra.empty() && dir == -1) extra = reverseStr(extra);
            if (VERBOSE) vlog("      Found SV BP: ", dir, " BP: ", bp, " SEEDpos ", firstSeed, " ", position, " ", kmer, " ", i, " ", seq, " extra: ", extra, "\n");   // java:1933
            return { bp, extra };
        } else {
            // Complex-indel fallback: walk up to 15bp from the seed, allowing mismatched end bases
            // (collected into EXTRA), until the remaining consensus matches the reference (MM=1).
            auto hasNe = [&](char c, int pos) { return ref.has(pos) && ref.at(pos) != c; };
            std::string sseq = seq;
            int eqcnt = 0;
            for (int ii = 1; ii <= 15; ++ii) {
                bp += dir;
                sseq = dir == 1 ? substr(sseq, 1) : substr(sseq, 0, (int)sseq.size() - 1);
                if (dir == 1) {
                    if (hasNe(charAt(sseq, 0), bp)) continue;
                    eqcnt++;
                    if (hasNe(charAt(sseq, 1), bp + 1)) continue;
                    extra = substr(seq, 0, ii);
                } else {
                    if (hasNe(charAt(sseq, -1), bp)) continue;
                    eqcnt++;
                    if (hasNe(charAt(sseq, -2), bp - 1)) continue;
                    extra = substr(seq, -ii);
                }
                if (eqcnt >= 3 && eqcnt / (double)ii > 0.5) break;
                if (VERBOSE) vlog("      FoundSEED SV BP: ", dir, " BP: ", bp, " SEEDpos", firstSeed, " ", position, " ", kmer, " ", i, " ", seq, " EXTRA: ", extra, "\n");   // java:1966
                if (ismatchref(sseq, ref, bp, dir, 1)) return { bp, extra };
            }
        }
    }
    return { 0, "" };
}

// StructuralVariantsProcessor.findMatchRev: like findMatch but searches the reverse-complemented
// consensus (used by findsv's candidate-inversion path). dir==1 means the seq came from a 3' clip.
static Match findMatchRev(std::string seq, Reference& ref, int position, int dir, int SEED, int MM) {
    if (dir == 1) seq = reverseStr(seq);
    seq = complementStr(seq);
    if (VERBOSE) vlog("    Working MatchRev ", position, " ", seq, " ", dir, "\n");   // java:1818
    auto hasNe = [&](char c, int pos) { return ref.has(pos) && ref.at(pos) != c; };
    std::string extra;
    for (int i = (int)seq.size() - SEED; i >= 0; --i) {
        std::string kmer = substr(seq, i, SEED);
        int firstSeed = ref.seedUnique(kmer);
        if (firstSeed <= 0) continue;
        int bp = dir == 1 ? firstSeed + (int)seq.size() - i - 1 : firstSeed - i;
        if (ismatchref(seq, ref, bp, -dir, MM)) {
            if (VERBOSE) vlog("      Found SV BP (reverse): ", dir, " BP: ", bp, " SEEDpos: ", firstSeed, " ", position, " ", kmer, " ", i, " ", seq, " \n");   // java:1830
            return { bp, extra };
        } else {
            // for complex indels, allow some mismatches at the end up to 15bp or 20% length
            std::string sseq = seq;
            int eqcnt = 0;
            for (int j = 1; j <= 15; ++j) {
                bp -= dir;
                sseq = dir == -1 ? substr(sseq, 1) : substr(sseq, 0, (int)sseq.size() - 1);
                if (dir == -1) {
                    if (hasNe(charAt(sseq, 0), bp)) continue;
                    eqcnt++;
                    if (hasNe(charAt(sseq, 1), bp + 1)) continue;
                    extra = substr(seq, 0, j);
                } else {
                    if (hasNe(charAt(sseq, -1), bp)) continue;
                    eqcnt++;
                    if (hasNe(charAt(sseq, -2), bp - 1)) continue;
                    extra = substr(seq, -j);
                }
                if (eqcnt >= 3 && eqcnt / (double)j > 0.5) break;
                if (VERBOSE) vlog("      FoundSEED SV BP (reverse): ", dir, " BP: ", bp, " SEEDpos", firstSeed, " ", position, " ", kmer, " ", i, " ", seq, " EXTRA: ", extra, "\n");   // java:1866
                if (ismatchref(sseq, ref, bp, -dir, 1)) return { bp, extra };
            }
        }
    }
    return { 0, "" };
}
static Match findMatchRev(std::string seq, Reference& ref, int position, int dir) {
    return findMatchRev(std::move(seq), ref, position, dir, Reference::SEED_1, 3);
}

// ---- soft-clip consensus (findconseq) -----------------------------------------------------------

// --adaptor (VarDictLauncher.java:105-117): 6-mer seeds of each adaptor, forward and reverse-complement.
static std::unordered_set<std::string> g_adaptorForward, g_adaptorReverse;
void setAdaptors(const std::vector<std::string>& adaptors) {
    g_adaptorForward.clear(); g_adaptorReverse.clear();
    for (const std::string& sequence : adaptors) {
        for (int i = 0; i <= 6 && i + Reference::ADSEED < (int)sequence.size(); i++) {
            std::string fwd = sequence.substr(i, Reference::ADSEED);
            g_adaptorForward.insert(fwd);
            g_adaptorReverse.insert(complementStr(reverseStr(fwd)));
        }
    }
}

// dir: 3 / 5 for the realignlgdel / realignlgins30 calls (VariationUtils.findconseq `dir`), else 0.
// Iteration order of a java.util.HashMap<Integer,?> holding `keys`: ascending bucket index
// ((h ^ h>>>16) & (cap-1)), table size from the entry count (cap never shrinks in Java; removals are not
// tracked), ascending key within a bucket (Java: insertion order, unknown here).
static std::vector<int> javaIntHashOrder(const std::vector<int>& keys) {
    size_t cap = 16;
    while (keys.size() > cap * 3 / 4) cap *= 2;
    std::vector<std::pair<size_t, int>> idx;
    for (int k : keys) { uint32_t h = (uint32_t)k; h ^= h >> 16; idx.emplace_back(h & (cap - 1), k); }
    std::stable_sort(idx.begin(), idx.end());
    std::vector<int> out; for (auto& p : idx) out.push_back(p.second);
    return out;
}

// Java HashMap<Integer,Sclip> iteration order: bucket order, then creation order within a bucket.
static std::vector<int> javaSclipOrder(const std::map<int, Sclip>& m) {
    size_t cap = 16;
    while (m.size() > cap * 3 / 4) cap *= 2;
    struct E { size_t b; int ord; int k; };
    std::vector<E> v;
    for (auto& kv : m) { uint32_t h = (uint32_t)kv.first; h ^= h >> 16; v.push_back({h & (cap - 1), kv.second.insOrder, kv.first}); }
    std::stable_sort(v.begin(), v.end(), [](const E& a, const E& b) { return a.b != b.b ? a.b < b.b : a.ord < b.ord; });
    std::vector<int> out; for (auto& e : v) out.push_back(e.k);
    return out;
}
static const std::string& findconseq(Sclip& sc, int dir = 0);
// refCoverage.get(p) as Java prints an Integer: the number or "null".
static std::string refCovStr(const VariationData& vd, int p) {
    auto it = vd.refCoverage.find(p);
    return it == vd.refCoverage.end() ? std::string("null") : std::to_string(it->second);
}
// -y: ReferenceResource.getReference bookkeeping (Getting/Got REF lines) for a call that Java makes with
// Region.newModifiedRegion(region, s, e) and `ext`. With `ifNotLoaded` the call is guarded by
// isLoaded(chr, s, e, reference) as at most SV/realign sites; chrFlip is true under -C, where the stripped
// name never equals the loaded region's chr so the guard is always false (VariationRealigner passes `chr`).
static void jvGetRef(Reference& ref, const Config& cfg, int s, int e, int ext, bool ifNotLoaded, bool chrFlip = false) {
    if (!VERBOSE) return;
    if (ifNotLoaded && !chrFlip && ref.jvIsLoaded(s, e)) return;
    const int n = cfg.numberNucleotideToExtend;
    int ss = s - n - ext < 1 ? 1 : s - n - ext;
    int len = ref.contigLength();
    int se = e + n + ext > len ? len : e + n + ext;
    vlog("TIME: Getting REF: ", jnow(), "\n");
    if (!ref.jvIsLoaded(ss, se)) { ref.jvAdd(ss, se); vlog("TIME: Got REF: ", jnow(), "\n"); }
}
static const std::string& findconseq(Sclip& sc, int dir) {
    if (sc.sequenceSet) return sc.sequence; // Java: sequence != null -> cached (may be "")
    int total = 0, match = 0;
    std::string seq;
    bool flag = false;
    for (auto& [posInSclip, nv] : sc.nt) {
        int maxCount = 0; double maxQuality = 0; char chosen = 0; int totalCount = 0;
        for (auto& [base, cnt] : nv) {
            totalCount += cnt;
            double mq = 0;
            auto sit = sc.seq.find(posInSclip);
            bool hasQ = sit != sc.seq.end() && sit->second.count(base);
            if (hasQ) mq = sit->second[base]->meanQuality;
            if (cnt > maxCount || (hasQ && mq > maxQuality)) {
                maxCount = cnt; chosen = base; maxQuality = mq;
            }
        }
        if (posInSclip == 3 && (int)sc.nt.size() >= 6 &&
            totalCount / (double)sc.varsCount < 0.2 && totalCount <= 2) break;
        if ((totalCount - maxCount > 2 || maxCount <= totalCount - maxCount) &&
            maxCount / (double)totalCount < 0.8) {
            if (flag) break;
            flag = true;
        }
        total += totalCount; match += maxCount;
        if (chosen) seq += chosen;
    }
    int ntSize = (int)sc.nt.size();
    std::string SEQ;
    if (total != 0 && match / (double)total > 0.9 &&
        seq.size() / 1.5 > ntSize - (int)seq.size() &&
        (seq.size() / (double)ntSize > 0.8 || ntSize - (int)seq.size() < 10 || seq.size() > 25)) {
        SEQ = seq;
    }
    if (!SEQ.empty() && (int)SEQ.size() > Reference::SEED_2) {
        // B_A7 = ^.AAAAAAA, B_T7 = ^.TTTTTTT: poly-A/T runs near the clip start -> unusable consensus.
        if (SEQ.size() >= 8 && (SEQ.substr(1, 7) == "AAAAAAA" || SEQ.substr(1, 7) == "TTTTTTT")) sc.used = true;
        if (islowcomplexseq(SEQ)) sc.used = true;
    }
    // VariationUtils.java:136-146: drop a consensus that starts with an adaptor seed.
    if (!SEQ.empty() && (int)SEQ.size() >= Reference::ADSEED) {
        if (dir == 3) { if (g_adaptorForward.count(SEQ.substr(0, Reference::ADSEED))) SEQ.clear(); }
        else if (dir == 5) { if (g_adaptorReverse.count(reverseStr(SEQ.substr(0, Reference::ADSEED)))) SEQ.clear(); }
    }
    sc.sequence = SEQ;
    sc.sequenceSet = true;
    if (VERBOSE) vlog("  Candidate consensus: ", seq, " Reads: ", sc.varsCount, " M: ", match, " T: ", total, " Final: ", SEQ, "\n");   // VariationUtils.java:150
    return sc.sequence;
}

// ---- mismatch scanning (findMM5 / findMM3) -------------------------------------------------------

struct Mismatch { std::string seq; int pos; int end; };
struct MismatchResult { std::vector<Mismatch> mm; std::vector<int> scp; int nm; int misp; std::string misnt; };

static MismatchResult findMM5(VariationData& vd, Reference& ref, int position, std::string wupseq) {
    std::string seq;
    for (char c : wupseq) if (c != '#' && c != '^') seq += c;
    const int longmm = 3;
    MismatchResult r; r.nm = 0; r.misp = 0;
    int n = 0, mn = 0, mcnt = 0;
    std::string str;
    while (ref.has(position - n) && charAt(seq, -1 - n) != (char)-1 &&
           ref.at(position - n) != charAt(seq, -1 - n) && mcnt < longmm) {
        str.insert(str.begin(), charAt(seq, -1 - n));
        r.mm.push_back({str, position - n, 5});
        n++; mcnt++;
    }
    r.scp.push_back(position + 1);
    char misnt = 0;
    if (str.size() == 1) {
        while (ref.has(position - n) && ref.at(position - n) == charAt(seq, -1 - n)) {
            n++; if (n != 0) mn++;
        }
        if (mn > 1) {
            int n2 = 0;
            while (-1 - n - 1 - n2 >= 0 && ref.has(position - n - 1 - n2) &&
                   ref.at(position - n - 1 - n2) == charAt(seq, -1 - n - 1 - n2)) n2++;
            if (n2 > 2) {
                r.scp.push_back(position - n - n2);
                r.misp = position - n; misnt = charAt(seq, -1 - n);
                auto it = vd.softClips5End.find(position - n - n2);
                if (it != vd.softClips5End.end()) it->second.used = true;
                mn += n2;
            } else {
                r.scp.push_back(position - n);
                auto it = vd.softClips5End.find(position - n);
                if (it != vd.softClips5End.end()) it->second.used = true;
            }
        }
    }
    r.nm = mn; if (misnt) r.misnt = std::string(1, misnt);
    return r;
}

static MismatchResult findMM3(VariationData& vd, Reference& ref, int p, std::string sanpseq) {
    std::string seq;
    for (char c : sanpseq) if (c != '#' && c != '^') seq += c;
    const int longmm = 3;
    MismatchResult r; r.nm = 0; r.misp = 0;
    int n = 0, mn = 0, mcnt = 0;
    std::string str;
    while (n < (int)seq.size() && ref.has(p + n) && ref.at(p + n) == seq[n]) n++;
    r.scp.push_back(p + n);
    int Tbp = p + n;
    while (mcnt <= longmm && n < (int)seq.size() && ref.has(p + n) && ref.at(p + n) != seq[n]) {
        str += seq[n];
        r.mm.push_back({str, Tbp, 3});
        n++; mcnt++;
    }
    char misnt = 0;
    if (str.size() == 1) {
        while (n < (int)seq.size() && ref.has(p + n) && ref.at(p + n) == seq[n]) { n++; if (n != 0) mn++; }
        if (mn > 1) {
            int n2 = 0;
            while (n + n2 + 1 < (int)seq.size() && ref.has(p + n + 1 + n2) && ref.at(p + n + 1 + n2) == seq[n + n2 + 1]) n2++;
            if (n2 > 2 && n + n2 + 1 < (int)seq.size()) {
                r.scp.push_back(p + n + n2);
                r.misp = p + n; misnt = seq[n];
                auto it = vd.softClips3End.find(p + n + n2);
                if (it != vd.softClips3End.end()) it->second.used = true;
                mn += n2;
            } else {
                r.scp.push_back(p + n);
                auto it = vd.softClips3End.find(p + n);
                if (it != vd.softClips3End.end()) it->second.used = true;
            }
        }
    }
    r.nm = mn; if (misnt) r.misnt = std::string(1, misnt);
    return r;
}

// ---- adjustMNP (unchanged) ----------------------------------------------------------------------

static std::string decorate(std::string s) { if (s.size() > 1) s.insert(1, "&"); return s; }

void adjustMNP(VariationData& vd, Reference& ref, const Config&, const Region&) {
    struct Item { int position; std::string desc; int count; };
    std::vector<Item> tmp;
    for (auto& [pos, m] : vd.mnp) for (auto& [desc, cnt] : m) tmp.push_back({pos, desc, cnt});
    std::sort(tmp.begin(), tmp.end(), [](const Item& a, const Item& b) {
        if (a.count != b.count) return a.count > b.count;
        if (a.position != b.position) return a.position < b.position;
        return a.desc > b.desc;
    });
    for (const auto& it : tmp) {
        int position = it.position; const std::string& vn = it.desc;
        auto pit = vd.nonInsertionVariants.find(position);
        if (pit == vd.nonInsertionVariants.end()) continue;
        VarMap& vp = pit->second;
        auto vrefIt = vp.find(vn);
        if (vrefIt == vp.end()) continue;
        Variation& vref = vrefIt->second;
        if (VERBOSE) vlog("  AdjMnt: ", position, " ", vn, " ", vref.varsCount, "\n");   // VariationRealigner.java:296
        std::string mnt = vn; auto amp = mnt.find('&'); if (amp != std::string::npos) mnt.erase(amp, 1);
        for (int i = 0; i < (int)mnt.size() - 1; ++i) {
            std::string left = decorate(substr(mnt, 0, i + 1));
            std::string right = decorate(substr(mnt, -((int)mnt.size() - i - 1)));
            auto lit = vp.find(left);
            if (lit != vp.end()) {
                Variation& tref = lit->second;
                if (tref.varsCount <= 0) continue;   // VariationRealigner.java:318-320: skips the right-side check too
                if (tref.varsCount < vref.varsCount &&
                    tref.meanPosition / tref.varsCount <= i + 1) {
                    if (VERBOSE) vlog("    AdjMnt Left: ", position, " ", vn, " Left: ", left, " Cnt: ", tref.varsCount, "\n");   // java:322
                    adjCnt(vref, tref); vp.erase(left); }
            }
            auto rposIt = vd.nonInsertionVariants.find(position + i + 1);
            if (rposIt != vd.nonInsertionVariants.end()) {
                auto rit = rposIt->second.find(right);
                if (rit != rposIt->second.end()) {
                    Variation& tref = rit->second;
                    if (tref.varsCount >= 0 && tref.varsCount < vref.varsCount) {
                        if (VERBOSE) vlog("    AdjMnt Right: ", position, " ", vn, " Right: ", right, " Cnt: ", tref.varsCount, "\n");   // java:338
                        adjCnt(vref, tref); vd.refCoverage[position] += tref.varsCount; rposIt->second.erase(right);
                    }
                }
            }
        }
        // Absorb a 3' soft-clip consensus that starts with the MNP (the aligner clipped reads at the
        // MNP mismatches instead of aligning them). VariationRealigner.adjustMNP lines 346-358.
        {
            auto scIt = vd.softClips3End.find(position);
            if (scIt != vd.softClips3End.end() && !scIt->second.used) {
                Sclip& sc3v = scIt->second;
                std::string seq = findconseq(sc3v);
                if (seq.size() >= mnt.size() && seq.compare(0, mnt.size(), mnt) == 0) {
                    if (seq.size() == mnt.size() ||
                        ismatchref(seq.substr(mnt.size()), ref, position + (int)mnt.size(), 1)) {
                        adjCnt(vref, sc3v);
                        vd.refCoverage[position] += sc3v.varsCount;
                        sc3v.used = true;
                    }
                }
            }
        }
        // Absorb a 5' soft-clip consensus ending with the MNP (reverse orientation). Lines 360-377.
        {
            auto scIt = vd.softClips5End.find(position + (int)mnt.size());
            if (scIt != vd.softClips5End.end() && !scIt->second.used) {
                Sclip& sc5v = scIt->second;
                std::string seq = findconseq(sc5v);
                if (!seq.empty() && seq.size() >= mnt.size()) {
                    std::reverse(seq.begin(), seq.end());
                    if (seq.compare(seq.size() - mnt.size(), mnt.size(), mnt) == 0) {
                        if (seq.size() == mnt.size() ||
                            ismatchref(seq.substr(0, seq.size() - mnt.size()), ref, position - 1, -1)) {
                            adjCnt(vref, sc5v);
                            vd.refCoverage[position] += sc5v.varsCount;
                            sc5v.used = true;
                        }
                    }
                }
            }
        }
    }
}

// ---- realignins ---------------------------------------------------------------------------------

// One insertion allele of VariationRealigner.realignins: attracts nearby mismatched SNVs and matching
// soft clips into the "+SEQ" insertion. Extracted so realignlgins30 can re-run it on the single allele
// it just created (Java calls realignins({bi:{ins:cnt}}) inline), which the whole-map realignins pass
// -- run earlier in the pipeline -- never sees.
static std::string realignOneIns(VariationData& vd, Reference& ref, const Config& cfg, int maxReadLength,
                          int position, const std::string& vn, int insertionCount) {
        std::string NEWINS; // Java realignins return value (VariationRealigner.java:666,913,963)
        if (VERBOSE) vlog("  Realign Ins: ", position, " ", vn, " ", insertionCount, "\n");   // VariationRealigner.java:675
        auto& NIV = vd.nonInsertionVariants;
        auto isATGC = [](char c){ return c=='A'||c=='C'||c=='G'||c=='T'; };
        // Parse the insertion-description grammar (VariationRealigner.realignins): a complex insertion
        // "+SEQ", optionally with "&extra", "#compm", "<dupN>ins3" or a "^N"/"^ATGC" tail. The old port
        // only handled plain "+SEQ" and dropped any '&'/'#' insertion, so complex insertions never
        // consumed their soft clips (and later plain insertions wrongly did).
        if (vn.empty() || vn[0] != '+') return NEWINS;
        std::string insert;   // BEGIN_PLUS_ATGC: leading ATGC run after '+'
        for (size_t k = 1; k < vn.size() && isATGC(vn[k]); ++k) insert += vn[k];
        if (insert.empty()) return NEWINS;
        int inslen = (int)insert.size();
        std::string ins3;     // DUP_NUM_ATGC: <dup(\d+)>([ATGC]+)$
        { size_t d = vn.find("<dup");
          if (d != std::string::npos) { size_t gt = vn.find('>', d);
            if (gt != std::string::npos) { int num = atoi(vn.c_str() + d + 4);
              std::string tail = vn.substr(gt + 1);
              bool allatgc = !tail.empty(); for (char c : tail) if (!isATGC(c)) allatgc = false;
              if (allatgc) { ins3 = tail; inslen += num + (int)ins3.size(); } } } }
        std::string extra;    // AMP_ATGC: &([ATGC]+)
        { size_t a = vn.find('&');
          if (a != std::string::npos) for (size_t k = a + 1; k < vn.size() && isATGC(vn[k]); ++k) extra += vn[k]; }
        std::string compm;    // HASH_ATGC: #([ATGC]+)
        { size_t h = vn.find('#');
          if (h != std::string::npos) for (size_t k = h + 1; k < vn.size() && isATGC(vn[k]); ++k) compm += vn[k]; }
        int newdel = 0;       // UP_NUMBER_END: \^(\d+)$
        { size_t c = vn.rfind('^');
          if (c != std::string::npos) { std::string tl = vn.substr(c + 1);
            bool alldig = !tl.empty(); for (char ch : tl) if (!isdigit((unsigned char)ch)) alldig = false;
            if (alldig) newdel = atoi(tl.c_str()); } }
        // tn = vn stripped of: leading '+', first '&', first '#', trailing "^\d+", first '^'.
        std::string tn = vn.substr(1);
        { size_t a = tn.find('&'); if (a != std::string::npos) tn.erase(a, 1); }
        { size_t h = tn.find('#'); if (h != std::string::npos) tn.erase(h, 1); }
        { size_t c = tn.rfind('^');
          if (c != std::string::npos) { bool alldig = c + 1 < tn.size();
            for (size_t k = c + 1; k < tn.size(); ++k) if (!isdigit((unsigned char)tn[k])) alldig = false;
            if (alldig) tn.erase(c); } }
        { size_t c = tn.find('^'); if (c != std::string::npos) tn.erase(c, 1); }

        int wustart = position - 150 > 1 ? position - 150 : 1;
        std::string wupseq = joinRef(ref, wustart, position) + tn;
        int sanend = position + (int)vn.size() + 100;
        if (vd.chrLen >= 0 && vd.chrLen < sanend) sanend = vd.chrLen;   // VariationRealigner.java:728
        std::string sanpseq;
        int mm3anchor;
        if (!ins3.empty()) {
            int p3 = position + inslen - (int)ins3.size() + Config::SVFLANK;
            if ((int)ins3.size() > Config::SVFLANK) sanpseq = substr(ins3, Config::SVFLANK - (int)ins3.size());
            sanpseq += joinRef(ref, position + 1, position + 101);
            mm3anchor = p3 + 1;
        } else {
            sanpseq = tn + joinRef(ref, position + (int)extra.size() + 1 + (int)compm.size() + newdel, sanend);
            mm3anchor = position + 1;
        }
        MismatchResult f3 = findMM3(vd, ref, mm3anchor, sanpseq);
        MismatchResult f5 = findMM5(vd, ref, position + (int)extra.size() + (int)compm.size() + newdel, wupseq);

        std::vector<Mismatch> mmm = f3.mm; mmm.insert(mmm.end(), f5.mm.begin(), f5.mm.end());
        Variation& vref = vd.insertionVariants[position][vn];
        for (auto& mismatch : mmm) {
            std::string mb = mismatch.seq; int mp = mismatch.pos; int me = mismatch.end;
            if (mb.size() > 1) mb = std::string(1, mb[0]) + "&" + mb.substr(1);
            auto pit = NIV.find(mp); if (pit == NIV.end()) continue;
            auto vit = pit->second.find(mb); if (vit == pit->second.end()) continue;
            Variation& variation = vit->second;
            if (variation.varsCount == 0) continue;
            if (variation.meanQuality / variation.varsCount < cfg.goodq) continue;
            if (variation.meanPosition / variation.varsCount > (me == 3 ? f3.nm + 4 : f5.nm + 4)) continue;
            if (variation.varsCount >= insertionCount + (int)insert.size() || variation.varsCount / insertionCount >= 8) continue;
            if (VERBOSE)   // VariationRealigner.java:805
                vlog("    insMM: ", mb, "\t", mp, "\t", me, "\t", f3.nm, "\t", f5.nm, "\t", vn, "\t", insertionCount, "\t", variation.varsCount,
                     "\t", variation.meanQuality, "\t", variation.meanPosition, "\t", refCovStr(vd, position), "\n");
            if (mp > position && me == 5) vd.refCoverage[position] += variation.varsCount;
            Variation* lref = nullptr;
            if (mp > position && me == 3 && ref.has(position))
                lref = getVariationMaybe(NIV, position, ref.at(position));
            adjCnt(vref, variation, lref);
            pit->second.erase(mb);
            if (pit->second.empty()) NIV.erase(pit);
        }
        if (f3.misp != 0 && f3.mm.size() == 1) {
            auto pit = NIV.find(f3.misp);
            if (pit != NIV.end()) { auto vit = pit->second.find(f3.misnt);
                if (vit != pit->second.end() && vit->second.varsCount < insertionCount) pit->second.erase(vit); }
        }
        if (f5.misp != 0 && f5.mm.size() == 1) {
            auto pit = NIV.find(f5.misp);
            if (pit != NIV.end()) { auto vit = pit->second.find(f5.misnt);
                if (vit != pit->second.end() && vit->second.varsCount < insertionCount) pit->second.erase(vit); }
        }
        for (int sc5pp : f5.scp) {
            auto it = vd.softClips5End.find(sc5pp);
            if (VERBOSE) vlog("    55: ", position, " ", sc5pp, " VN: '", vn, "'  5' seq: ^", wupseq, "^\n");   // java:840
            if (it == vd.softClips5End.end() || it->second.used) continue;
            Sclip& tv = it->second;
            std::string seq = findconseq(tv);
            if (VERBOSE) vlog("    ins5: ", position, " ", sc5pp, " ", seq, " ", wupseq, " VN: ", vn, " iCnt: ", insertionCount, " vCnt: ", tv.varsCount, "\n");   // java:845
            if (!seq.empty() && ismatch(seq, wupseq, -1)) {
                if (VERBOSE) vlog("      ins5: ", position, " ", sc5pp, " ", seq, " ", wupseq, " VN: ", vn, " iCnt: ", insertionCount, " cCnt: ", tv.varsCount, " used\n");   // java:849
                if (sc5pp > position) vd.refCoverage[position] += tv.varsCount;
                adjCnt(vref, tv); tv.used = true;
            }
        }
        for (int sc3pp : f3.scp) {
            auto it = vd.softClips3End.find(sc3pp);
            if (VERBOSE) vlog("    33: ", position, " ", sc3pp, " VN: '", vn, "'  3' seq: ^", sanpseq, "^\n");   // java:868
            if (it == vd.softClips3End.end() || it->second.used) continue;
            Sclip& tv = it->second;
            std::string seq = findconseq(tv);
            if (VERBOSE) vlog("    ins3: ", position, " ", sc3pp, " ", seq, " ", sanpseq, " VN: ", vn, " iCnt: ", insertionCount, " vCnt: ", tv.varsCount, "\n");   // java:873
            std::string mseq = !ins3.empty() ? sanpseq : substr(sanpseq, sc3pp - position - 1);
            if (!seq.empty() && ismatch(seq, mseq, 1)) {
                if (VERBOSE) vlog("      ins3: ", position, " ", sc3pp, " ", seq, " VN: ", vn, " iCnt: ", insertionCount, " vCnt: ", tv.varsCount, " used\n");   // java:878
                double tvmp = tv.varsCount ? tv.meanPosition / tv.varsCount : 0;
                if (sc3pp <= position || (int)insert.size() > tvmp) vd.refCoverage[position] += tv.varsCount;
                Variation* lref = nullptr;
                if (sc3pp > position && ref.has(position)) lref = getVariationMaybe(NIV, position, ref.at(position));
                if ((int)insert.size() > tvmp) lref = nullptr;
                adjCnt(vref, tv, lref); tv.used = true;
                // VariationRealigner.java:897-914: a long insertion whose 3' clip lies inside its
                // repeat unit has the clip consensus bases written over the insertion sequence.
                if ((int)insert.size() + 1 == (int)vn.size() && (int)insert.size() > maxReadLength &&
                    sc3pp >= position + 1 + (int)insert.size()) {
                    int flag = 0;
                    int offset = (sc3pp - position - 1) % (int)insert.size();
                    std::string tvn = vn;
                    for (int seqi = 0; seqi < (int)seq.size() && seqi + offset < (int)insert.size(); seqi++) {
                        if (seq[seqi] != insert[seqi + offset]) {
                            flag++;
                            tvn[seqi + offset + 1] = seq[seqi];
                        }
                    }
                    if (flag > 0) {
                        auto& vm = vd.insertionVariants[position];
                        auto vit = vm.find(vn);
                        if (vit != vm.end()) {
                            Variation moved = vit->second;      // re-key the allele: vn -> tvn (replacing any tvn)
                            vm.erase(vit);
                            vm.erase(tvn);
                            vm[tvn] = moved;
                            NEWINS = tvn;
                        }
                    }
                }
            }
        }
        if (!f3.scp.empty() && !f5.scp.empty()) {
            int first3 = f3.scp[0], first5 = f5.scp[0];
            if (first3 > first5 + 3 && first3 - first5 < maxReadLength * 0.75) {
                if (ref.has(position)) {
                    Variation* rv = getVariationMaybe(NIV, position, ref.at(position));
                    if (rv) adjRefFactor(rv, (first3 - first5 - 1) / (double)maxReadLength);
                }
                adjRefFactor(&vref, -(first3 - first5 - 1) / (double)maxReadLength);
            }
        }
        return NEWINS;
}

void realignins(VariationData& vd, Reference& ref, const Config& cfg, const Region& region, int maxReadLength) {
    (void)region;
    struct Item { int position; std::string desc; int count; };
    std::vector<Item> tmp;
    for (auto& [pos, m] : vd.positionToInsertionCount) for (auto& [d, c] : m) tmp.push_back({pos, d, c});
    std::sort(tmp.begin(), tmp.end(), [](const Item& a, const Item& b) {
        if (a.count != b.count) return a.count > b.count;
        if (a.position != b.position) return a.position < b.position;
        return a.desc > b.desc;
    });
    for (const auto& t : tmp) realignOneIns(vd, ref, cfg, maxReadLength, t.position, t.desc, t.count);
    // Merge "+SEQ&extra" duplicates into "+SEQ" (ATGSs_AMP_ATGSs_END). Plain inserts skip this.
    for (int i = (int)tmp.size() - 1; i > 0; --i) {
        int p = tmp[i].position; const std::string& vn = tmp[i].desc;
        auto pit = vd.insertionVariants.find(p); if (pit == vd.insertionVariants.end()) continue;
        auto vit = pit->second.find(vn); if (vit == pit->second.end()) continue;
        auto amp = vn.find('&');
        if (amp != std::string::npos && vn[0] == '+') {
            std::string tnkey = vn.substr(0, amp);
            auto tit = pit->second.find(tnkey);
            if (tit != pit->second.end() && vit->second.varsCount < tit->second.varsCount) {
                Variation* lref = ref.has(p) ? getVariationMaybe(vd.nonInsertionVariants, p, ref.at(p)) : nullptr;
                adjCnt(tit->second, vit->second, lref); pit->second.erase(vit);
            }
        }
    }
}

// ---- realigndel ---------------------------------------------------------------------------------

// VariationRealigner.noPassingReads / vardict.pl sub noPassingReads. Scans the raw BAM over [s,e]
// (1-based inclusive, NO mapq/flag filtering, exactly like `samtools view $bam $chr:$s-$e`) and
// returns true when no read cleanly spans the gap as reference (cnt<=0). Reads whose CIGAR string
// already contains the exact "<e-s>D" deletion are skipped (they support the deletion). rlen is the
// aligned length (M+D only, CigarParser.getAlignedLength); re = alignmentStart + rlen. A "passing"
// read has re > e+2 && rs < s-2. Java's `midcnt` term (midcnt+1>0) is always true, so it is omitted.
static bool noPassingReads(const std::vector<BamReader*>& bams, const std::string& chr, bool exactName, int s, int e) {
    int cnt = 0, midcnt = 0;
    std::string dlenqr = std::to_string(e - s) + "D";
    for (BamReader* br : bams) {
        if (!br) continue;
        bam_hdr_t* hdr = br->hdr();
        int tid = bam_name2id(hdr, chr.c_str());
        // -C: SamView queries the stripped name verbatim; an unknown contig yields no reads (htsjdk
        // empty iterator), so no prefix toggling there.
        if (tid < 0 && !exactName) {
            std::string alt = (chr.rfind("chr", 0) == 0) ? chr.substr(3) : "chr" + chr;
            tid = bam_name2id(hdr, alt.c_str());
        }
        if (tid < 0) continue;
        hts_itr_t* it = sam_itr_queryi(br->idx(), tid, s - 1, e);
        if (!it) continue;
        bam1_t* b = bam_init1();
        while (sam_itr_next(br->fp(), it, b) >= 0) {
            const bam1_core_t& c = b->core;
            if (c.n_cigar == 0) continue;
            const uint32_t* cig = bam_get_cigar(b);
            std::string cigstr;
            int rlen = 0;
            for (uint32_t k = 0; k < c.n_cigar; ++k) {
                int op = bam_cigar_op(cig[k]);
                int ol = bam_cigar_oplen(cig[k]);
                cigstr += std::to_string(ol);
                cigstr += bam_cigar_opchr(cig[k]);
                if (op == BAM_CMATCH || op == BAM_CDEL) rlen += ol;
            }
            if (cigstr.find(dlenqr) != std::string::npos) continue;
            int rs = (int)c.pos + 1; // 1-based alignment start
            int re = rs + rlen;
            if (re > e + 2 && rs < s - 2) cnt++;
            if (rs < s - 2 && re > s && re < e) midcnt++;
        }
        bam_destroy1(b);
        hts_itr_destroy(it);
    }
    if (VERBOSE) vlog("    Passing Read CNT: ", cnt, " ", chr, " ", s, " ", e, " ", midcnt, "\n");   // VariationRealigner.java:2082
    return cnt <= 0;
}

// One deletion's realignment: attribute nearby mismatch SNVs + soft-clip consensus to the deletion
// (VariationRealigner.realigndel per-position body). Extracted so realignlgdel can re-run it on the
// single large deletion it just built (Java realigndel(bams, dels5), l.1174/1345).
static void realignOneDel(VariationData& vd, Reference& ref, const Config& cfg, const Region& region,
                          int maxReadLength, const std::vector<BamReader*>& bams,
                          int p, const std::string& vn, int dcnt) {
    auto& NIV = vd.nonInsertionVariants;
    {
        // BEGIN_MINUS_NUMBER: dellen. Complex deletions "-N&ss"/"-N^ins"/"-N#seg^M" carry a tail that
        // shifts the 5'/3' flanking sequences used for soft-clip re-matching, so a complex deletion
        // does NOT scoop the soft-clip that belongs to the plain "-N" (VariationRealigner realigndel).
        //   MINUS_NUMBER_ATGNC_SV_ATGNC_END  inversion "-N^<inv5><SVtag><inv3>" -> wupseq/sanpseq are
        //                                    the inversion flanks (inv3/inv5), extra/extrains stay empty
        //   BEGIN_MINUS_NUMBER_ANY  extra    = tail after "-<dellen>", with ^,&,# stripped
        //   CARET_ATGNC             extrains = ATGNC run following the first '^'
        //   UP_NUMBER_END           dellen  += trailing "^<digits>"
        if (VERBOSE) vlog("  Realigndel for: ", p, " ", vn, " ", dcnt, " cov: ", refCovStr(vd, p), "\n");   // VariationRealigner.java:428
        if (vn.empty() || vn[0] != '-') return;
        int dellen = std::atoi(vn.c_str() + 1);
        std::string extra, extrains, inv5, inv3;
        {
            size_t di = 1; while (di < vn.size() && isdigit((unsigned char)vn[di])) di++;
            std::string rest = vn.substr(di);
            auto isATGNC = [](char c){ return c=='A'||c=='T'||c=='G'||c=='N'||c=='C'; };
            // UP_NUMBER_END (Java runs unconditionally): dellen += trailing "^<digits>".
            {
                auto up = rest.rfind('^');
                if (up != std::string::npos && up + 1 < rest.size()) {
                    bool allDig = true;
                    for (size_t z = up + 1; z < rest.size(); ++z) if (!isdigit((unsigned char)rest[z])) { allDig = false; break; }
                    if (allDig) dellen += std::atoi(rest.c_str() + up + 1);
                }
            }
            // MINUS_NUMBER_ATGNC_SV_ATGNC_END: "^-\d+\^([ATGNC]+)<...\d+>([ATGNC]+)$" (inversion).
            // rest = "^<inv5><SVtag><inv3>": '^', ATGNC run, "<"+3 chars+digits+">", ATGNC run to end.
            bool isInv = false;
            if (!rest.empty() && rest[0] == '^') {
                size_t z = 1; std::string a;
                while (z < rest.size() && isATGNC(rest[z])) a += rest[z++];
                if (!a.empty() && z < rest.size() && rest[z] == '<' && z + 4 <= rest.size()) {
                    size_t d = z + 4;                         // skip '<' + 3 (any) chars
                    std::string digs;
                    while (d < rest.size() && isdigit((unsigned char)rest[d])) digs += rest[d++];
                    if (!digs.empty() && d < rest.size() && rest[d] == '>') {
                        size_t e = d + 1; std::string b;
                        while (e < rest.size() && isATGNC(rest[e])) b += rest[e++];
                        if (!b.empty() && e == rest.size()) { inv5 = a; inv3 = b; isInv = true; }
                    }
                }
            }
            if (!isInv) {   // BEGIN_MINUS_NUMBER_ANY extra + CARET_ATGNC extrains
                for (char ch : rest) if (ch != '^' && ch != '&' && ch != '#') extra += ch;
                auto cp = rest.find('^');
                if (cp != std::string::npos)
                    for (size_t z = cp + 1; z < rest.size(); ++z) {
                        if (isATGNC(rest[z])) extrains += rest[z]; else break;
                    }
            }
        }
        Variation& vref = getVariation(NIV, p, vn);
        int wustart = p - 200 > 1 ? p - 200 : 1;
        std::string wupseq = joinRef(ref, wustart, p - 1) + extra;
        if (!inv3.empty()) wupseq = inv3;                     // inversion 3' flank
        int sanend = (vd.chrLen >= 0 && p + 200 > vd.chrLen) ? vd.chrLen : p + 200;   // java:460
        std::string sanpseq = extra + joinRef(ref, p + dellen + (int)extra.size() - (int)extrains.size(), sanend);
        if (!inv5.empty()) sanpseq = inv5;                    // inversion 5' flank
        MismatchResult r3 = findMM3(vd, ref, p, sanpseq);
        MismatchResult r5 = findMM5(vd, ref, p + dellen + (int)extra.size() - (int)extrains.size() - 1, wupseq);

        if (VERBOSE) {   // VariationRealigner.java:485
            auto lst = [](const std::vector<int>& v) { std::string s; for (size_t i = 0; i < v.size(); ++i) { if (i) s += ' '; s += std::to_string(v[i]); } return s; };
            vlog("  Mismatches: misp3: ", r3.misp, "-", r3.misnt, " misp5: ", r5.misp, "-", r5.misnt, " sclip3: ", lst(r3.scp), " sclip5: ", lst(r5.scp), "\n");
        }
        std::vector<Mismatch> mmm = r3.mm; mmm.insert(mmm.end(), r5.mm.begin(), r5.mm.end());
        for (auto& mismatch : mmm) {
            std::string mm = mismatch.seq; int mp = mismatch.pos; int me = mismatch.end;
            if (mm.size() > 1) mm = std::string(1, mm[0]) + "&" + mm.substr(1);
            auto pit = NIV.find(mp); if (pit == NIV.end()) continue;
            auto vit = pit->second.find(mm); if (vit == pit->second.end()) continue;
            Variation& tv = vit->second;
            if (tv.varsCount == 0) continue;
            if (tv.meanQuality / tv.varsCount < cfg.goodq) continue;
            if (tv.meanPosition / tv.varsCount > (me == 3 ? r3.nm + 4 : r5.nm + 4)) continue;
            if (tv.varsCount >= dcnt + dellen || tv.varsCount / dcnt >= 8) continue;
            if (VERBOSE) vlog("  Realigndel Adj: ", mm, " ", mp, " ", me, " ", r3.nm, " ", r5.nm, " ", p, " ", tv.varsCount, " ", tv.meanQuality, " cov: ", refCovStr(vd, p), "\n");   // java:519
            if (mp > p && me == 5) {
                double f = tv.meanPosition != 0 ? (mp - p) / (tv.meanPosition / (double)tv.varsCount) : 1;
                if (f > 1) f = 1;
                vd.refCoverage[p] += (int)(tv.varsCount * f);
                adjRefCnt(tv, ref.has(p) ? getVariationMaybe(NIV, p, ref.at(p)) : nullptr, dellen);
            }
            Variation* lref = (mp > p && me == 3 && ref.has(p)) ? getVariationMaybe(NIV, p, ref.at(p)) : nullptr;
            adjCnt(vref, tv, lref);
            if (VERBOSE) vlog("  Realigndel AdjA: ", mm, " ", mp, " ", me, " ", r3.nm, " ", r5.nm, " ", p, " ", tv.varsCount, " ", tv.meanQuality, " cov: ", refCovStr(vd, p), "\n");   // java:543 (Java prints after remove using its own reference)
            pit->second.erase(mm);
            if (pit->second.empty()) NIV.erase(pit);
        }
        if (r3.misp != 0 && r3.mm.size() == 1) { auto pit = NIV.find(r3.misp);
            if (pit != NIV.end()) { auto vit = pit->second.find(r3.misnt);
                if (vit != pit->second.end() && vit->second.varsCount < dcnt) pit->second.erase(vit); } }
        if (r5.misp != 0 && r5.mm.size() == 1) { auto pit = NIV.find(r5.misp);
            if (pit != NIV.end()) { auto vit = pit->second.find(r5.misnt);
                if (vit != pit->second.end() && vit->second.varsCount < dcnt) pit->second.erase(vit); } }
        for (int sc5pp : r5.scp) {
            auto it = vd.softClips5End.find(sc5pp);
            if (it == vd.softClips5End.end() || it->second.used) continue;
            Sclip& tv = it->second;
            std::string seq = findconseq(tv);   // Java calls findconseq before the bogus-mapping guard
            if (dcnt <= 2 && tv.varsCount / dcnt > 5) continue;
            if (VERBOSE) vlog("  Realigndel 5: ", p, " ", sc5pp, " seq: '", seq, "' Wuseq: ", reverseStr(wupseq), " cnt: ", tv.varsCount, " ", dcnt, " ", vn, " ", p, " cov: ", refCovStr(vd, p), "\n");   // java:567
            if (!seq.empty() && ismatch(seq, wupseq, -1)) {
                if (sc5pp > p) vd.refCoverage[p] += tv.varsCount;
                adjCnt(vref, tv); tv.used = true;
                if (VERBOSE) vlog("  Realigndel 5: ", p, " ", sc5pp, " ", seq, " ", reverseStr(wupseq), " ", tv.varsCount, " ", dcnt, " ", vn, " ", p, " used cov: ", refCovStr(vd, p), "\n");   // java:577
            }
        }
        for (int sc3pp : r3.scp) {
            auto it = vd.softClips3End.find(sc3pp);
            if (it == vd.softClips3End.end() || it->second.used) continue;
            Sclip& tv = it->second;
            std::string seq = findconseq(tv);   // before the guard, as Java
            if (dcnt <= 2 && tv.varsCount / dcnt > 5) continue;
            if (VERBOSE) vlog("  Realigndel 3: ", p, " ", sc3pp, " seq '", seq, "' Sanseq: ", sanpseq, " cnt: ", tv.varsCount, " ", dcnt, " ", vn, " ", p, " ", dellen, " ", substr(sanpseq, sc3pp - p), "\n");   // java:592
            if (!seq.empty() && ismatch(seq, substr(sanpseq, sc3pp - p), 1)) {
                if (VERBOSE) vlog("  Realigndel 3: ", p, " ", sc3pp, " ", seq, " ", sanpseq, " ", tv.varsCount, " ", dcnt, " ", vn, " ", p, " used\n");   // java:597
                if (sc3pp <= p) vd.refCoverage[p] += tv.varsCount;
                Variation* lref = (sc3pp <= p) ? nullptr : (ref.has(p) ? getVariationMaybe(NIV, p, ref.at(p)) : nullptr);
                adjCnt(vref, tv, lref); tv.used = true;
            }
        }
        // VariationRealigner.realigndel l.608-620 / vardict.pl l.4559: for a deletion with
        // microhomology where no read cleanly spans the gap as reference (noPassingReads), the
        // ambiguous reference reads at p (which only match the first bases of the repeat before
        // ending mid-gap) actually belong to the deletion, so fold h into vref.
        int pe = p + dellen + (int)extra.size() - (int)extrains.size();
        if (!bams.empty() && pe - p >= 5 && pe - p < maxReadLength - 10 && ref.has(p)) {
            Variation* h = getVariationMaybe(NIV, p, ref.at(p));
            if (h && h->varsCount != 0
                && noPassingReads(bams, chrNameFor(cfg.chromosomeNameIsNumber, region.chr), cfg.chromosomeNameIsNumber, p, pe)
                && vref.varsCount > 2.0 * h->varsCount * (1 - (pe - p) / (double)maxReadLength)) {
                adjCnt(vref, *h, h);
            }
        }
    }
}

void realigndel(VariationData& vd, Reference& ref, const Config& cfg, const Region& region, int maxReadLength,
                const std::vector<BamReader*>& bams) {
    struct Item { int position; std::string desc; int count; };
    std::vector<Item> tmp;
    for (auto& [pos, m] : vd.positionToDeletionCount) for (auto& [d, c] : m) tmp.push_back({pos, d, c});
    std::sort(tmp.begin(), tmp.end(), [](const Item& a, const Item& b) {
        if (a.count != b.count) return a.count > b.count;
        if (a.position != b.position) return a.position < b.position;
        return a.desc > b.desc;
    });
    auto& NIV = vd.nonInsertionVariants;
    for (const auto& t : tmp) realignOneDel(vd, ref, cfg, region, maxReadLength, bams, t.position, t.desc, t.count);
    // Merge "-N&extra" into "-N".
    for (int i = (int)tmp.size() - 1; i > 0; --i) {
        int p = tmp[i].position; const std::string& vn = tmp[i].desc;
        auto pit = NIV.find(p); if (pit == NIV.end()) continue;
        auto vit = pit->second.find(vn); if (vit == pit->second.end()) continue;
        // VariationRealigner.java:641 MINUS_NUMBER_AMP_ATGCs_END = (-\d+)&[ATGC]+$ , unanchored find():
        // "-2^GTCCC&AAA" does not match (the digits must be followed directly by '&').
        std::string tnkey;
        for (size_t s0 = 0; s0 < vn.size() && tnkey.empty(); ++s0) {
            if (vn[s0] != '-') continue;
            size_t e = s0 + 1;
            while (e < vn.size() && vn[e] >= '0' && vn[e] <= '9') ++e;
            if (e == s0 + 1 || e >= vn.size() || vn[e] != '&' || e + 1 >= vn.size()) continue;
            bool ok = true;
            for (size_t k = e + 1; k < vn.size(); ++k) if (!std::strchr("ATGC", vn[k]) || vn[k] == 0) { ok = false; break; }
            if (ok) tnkey = vn.substr(s0, e - s0);
        }
        if (!tnkey.empty()) {
            auto tit = pit->second.find(tnkey);
            if (tit != pit->second.end() && vit->second.varsCount < tit->second.varsCount) {
                adjCnt(tit->second, vit->second); pit->second.erase(vit);
            }
        }
    }
}

// StructuralVariantsProcessor.adjSNV: merge a SHORT (<=5 bp) leftover soft-clip consensus into the
// adjacent SNV whose first base matches the clip (adjCnt sets extracnt + qstd, and coverage grows).
// This is the merge-back partner of CigarModifier's read-end soft-clipping; together they drive the
// ExtraAF / QStd columns.
void adjSNV(VariationData& vd, Reference& ref) {
    auto& NIV = vd.nonInsertionVariants;
    auto do5 = [&](int position, Sclip& sclip) {
        if (sclip.used) return;
        std::string seq = findconseq(sclip);
        if ((int)seq.size() > 5 || seq.empty()) return;
        std::string bp = seq.substr(0, 1);
        int prev = position - 1;
        auto pit = NIV.find(prev);
        if (pit == NIV.end()) return;
        auto vit = pit->second.find(bp);
        if (vit == pit->second.end()) return;
        if (seq.size() > 1 && !(ref.has(position - 2) && ref.at(position - 2) == seq[1])) return;
        adjCnt(vit->second, sclip);
        vd.refCoverage[prev] += sclip.varsCount;
    };
    auto do3 = [&](int position, Sclip& sclip) {
        if (sclip.used) return;
        std::string seq = findconseq(sclip);
        if ((int)seq.size() > 5 || seq.empty()) return;
        std::string bp = seq.substr(0, 1);
        auto pit = NIV.find(position);
        if (pit == NIV.end()) return;
        auto vit = pit->second.find(bp);
        if (vit == pit->second.end()) return;
        if (seq.size() > 1 && !(ref.has(position + 1) && ref.at(position + 1) == seq[1])) return;
        adjCnt(vit->second, sclip);
        vd.refCoverage[position] += sclip.varsCount;
    };
    if (VERBOSE) {   // Java iterates the HashMap<Integer,Sclip>: reproduce its order so the -y log matches
        std::vector<int> k5, k3;
        for (auto& kv : vd.softClips5End) k5.push_back(kv.first);
        for (auto& kv : vd.softClips3End) k3.push_back(kv.first);
        for (int p : javaSclipOrder(vd.softClips5End)) do5(p, vd.softClips5End[p]);
        for (int p : javaSclipOrder(vd.softClips3End)) do3(p, vd.softClips3End[p]);
        return;
    }
    for (auto& [position, sclip] : vd.softClips5End) do5(position, sclip);
    for (auto& [position, sclip] : vd.softClips3End) do3(position, sclip);
}

// StructuralVariantsProcessor.outputClipping (-y only): remaining unused soft clips with a consensus.
void outputClipping(VariationData& vd, const Config& cfg) {
    vlog("5' Remaining clipping reads\n");
    std::vector<int> k5; for (auto& kv : vd.softClips5End) k5.push_back(kv.first);
    for (int pos : javaSclipOrder(vd.softClips5End)) {
        Sclip& sc = vd.softClips5End[pos];
        if (sc.used || sc.varsCount < cfg.minReads) continue;
        std::string seq = findconseq(sc, 0);
        if (!seq.empty() && (int)seq.size() > Reference::SEED_2)
            vlog("  P: ", pos, " Cnt: ", sc.varsCount, " Seq: ", reverseStr(seq), "\n");
    }
    vlog("3' Remaining clipping reads\n");
    std::vector<int> k3; for (auto& kv : vd.softClips3End) k3.push_back(kv.first);
    for (int pos : javaSclipOrder(vd.softClips3End)) {
        Sclip& sc = vd.softClips3End[pos];
        if (sc.used || sc.varsCount < cfg.minReads) continue;
        std::string seq = findconseq(sc, 0);
        if (!seq.empty() && (int)seq.size() > Reference::SEED_2)
            vlog("  P: ", pos, " Cnt: ", sc.varsCount, " Seq: ", seq, "\n");
    }
}

// ---- realignlgdel (large deletions from soft-clip breakpoints) -----------------------------------
// Faithful port of VariationRealigner.realignlgdel, including the bp==0 seed-based findMatch fallback
// and its partialPipeline coverage reload (via `reload`) when the breakpoint lands outside the region.
// The bp==0 seed path also ports markSV: it marks the reciprocal discordant DEL clusters used (so
// findDELdisc will not re-emit them as a separate variation), folds their pairs/clusters into SV_info,
// and lifts the split-read counts to the discordant-pair coverage (svcov) via addVarFactor.

void realignlgdel(VariationData& vd, Reference& ref, const Config& cfg, const Region& region, int maxReadLength,
                  const SVReloadFn& reload, const std::vector<BamReader*>& bams) {
    auto& NIV = vd.nonInsertionVariants;
    const int EXT = Config::EXTENSION;

    auto collectSorted = [&](std::map<int, Sclip>& clips) {
        std::vector<std::pair<int, Sclip*>> v;
        for (auto& [p, sc] : clips)
            if (p >= region.start - EXT && p <= region.end + EXT) v.push_back({p, &sc});
        std::sort(v.begin(), v.end(), [](auto& a, auto& b) {
            if (a.second->varsCount != b.second->varsCount) return a.second->varsCount > b.second->varsCount;
            return a.first < b.first;
        });
        return v;
    };

    // Java declares svcov once before the 5' loop and only overwrites it when findbp fails (bp==0), so a
    // later iteration that finds its breakpoint directly still sees the previous clip's discordant-pair
    // coverage (VariationRealigner.realignlgdel l.984-987, used at l.1181). It is reset before the 3' loop.
    int svcov = 0;
    // 5' soft-clipped reads
    for (auto& [p, sc5vp] : collectSorted(vd.softClips5End)) {
        Sclip& sc5v = *sc5vp;
        int cnt = sc5v.varsCount;
        if (cnt < cfg.minReads) break;
        if (sc5v.used) continue;
        std::string seq = findconseq(sc5v, 5);
        if (seq.empty() || (int)seq.size() < 7) continue;
        if (VERBOSE) vlog("  Working Realignlgdel: 5' ", p, " '", seq, "' ", cnt, "\n");   // VariationRealigner.java:1013
        int bp = findbp(seq, p - 5, ref, -1, vd.chrLen, cfg.indelsize);
        std::string EXTRA;
        if (bp == 0) {   // findbp failed: try seed-based findMatch (SV-cluster / partialPipeline gated)
            if (islowcomplexseq(seq)) continue;
            Match match = findMatch(seq, ref, p, -1, Reference::SEED_1, 1);
            bp = match.bp; EXTRA = match.extra;
                if (!(bp != 0 && p - bp > 15 && p - bp < Config::SVMAXLEN)) continue;
            bp++;
            // markSV (VariationRealigner 1032-1046): mark the reciprocal discordant DEL clusters used
            // (so findDELdisc doesn't re-emit them as a second variation) and fold their pairs/clusters/
            // svcov into this deletion.
            SVMark svm = markSV(bp, p, {&vd.svfdel, &vd.svrdel}, maxReadLength);
            svcov = svm.cov;
            if (svcov == 0 && cnt <= cfg.minReads) continue; // svcov==0 path (no discordant support)
            { SVInfo& sv = vd.svInfoAt[bp]; sv.type = "DEL"; sv.pairs += svm.pairs; sv.splits += cnt; sv.clusters += svm.clusters; }
            // partialPipeline reload (VariationRealigner 1048-1061): if the breakpoint lands before
            // the region, re-read coverage at [bp-maxReadLength, min(bp+maxReadLength, region.start-1)]
            // so refCoverage[bp] reflects the true depth and a low-VAF deletion is AF-filtered.
            if (bp < region.start) {
                int tts = bp - maxReadLength;
                int tte = (bp + maxReadLength >= region.start) ? region.start - 1 : bp + maxReadLength;
                jvGetRef(ref, cfg, tts, tte, maxReadLength, true, cfg.chromosomeNameIsNumber && chrNameFor(true, region.chr) != region.chr);
                reload(tts + 200, tte - 200);
            }
        }
        int dellen = p - bp;
        std::string extra;
        std::string gt = "-" + std::to_string(dellen);
        if (EXTRA.empty()) {
            int en = 0;
            while (en < (int)seq.size() && !(ref.has(bp - en - 1) && seq[en] == ref.at(bp - en - 1))) {
                extra += seq[en]; en++;
            }
            if (!extra.empty()) { extra = reverseStr(extra); gt = "-" + std::to_string(dellen) + "&" + extra; bp -= (int)extra.size(); }
        } else {
            dellen -= (int)EXTRA.size();
            gt = dellen == 0 ? "-" + std::to_string((int)EXTRA.size()) + "^" + EXTRA
                             : "-" + std::to_string(dellen) + "&" + EXTRA;
        }
        if (VERBOSE) vlog("  Found Realignlgdel: ", bp, " ", gt, " 5' ", p, " ", seq, " ", cnt, "\n");   // java:1083
        // 3' breakpoint (sc3p)
        int n = 0;
        if (extra.empty() && EXTRA.empty()) {
            while (ref.has(bp + n) && ref.has(bp + dellen + n) && ref.at(bp + n) == ref.at(bp + dellen + n)) n++;
        }
        int sc3p = bp + n;
        std::string str; int mcnt = 0;
        while (mcnt <= 3 && ref.has(bp + n) && ref.has(bp + dellen + n) && ref.at(bp + n) != ref.at(bp + dellen + n)) {
            str += ref.at(bp + dellen + n); n++; mcnt++;
        }
        if (str.size() == 1) {
            int nm = 0;
            while (ref.has(bp + n) && ref.has(bp + dellen + n) && ref.at(bp + n) == ref.at(bp + dellen + n)) { n++; if (n != 0) nm++; }
            if (nm >= 3 && !vd.softClips3End.count(sc3p)) sc3p = bp + n;
        }
        // VariationRealigner.realignlgdel l.1118-1124: likely a false positive.
        if (NIV.count(bp) && vd.svInfoAt.count(bp) && !vd.softClips3End.count(sc3p)) {
            if (svcov == 0 && cnt <= cfg.minReads) { vd.svInfoAt.erase(bp); continue; }
        }
        Variation& tv = getVariation(NIV, bp, gt);
        tv.qstd = true; tv.pstd = true;
        adjCnt(tv, sc5v); sc5v.used = (bp != 0);
        if (!vd.refCoverage.count(bp) && vd.refCoverage.count(p)) vd.refCoverage[bp] = vd.refCoverage[p];
        if (dellen < cfg.indelsize) for (int tp = bp; tp < bp + dellen; ++tp) vd.refCoverage[tp] += sc5v.varsCount;
        auto s3it = vd.softClips3End.find(sc3p);
        if (s3it != vd.softClips3End.end() && !s3it->second.used) {
            Sclip& sclip = s3it->second;
            if (sc3p > bp) adjCnt(tv, sclip, ref.has(bp) ? getVariationMaybe(NIV, bp, ref.at(bp)) : nullptr);
            else adjCnt(tv, sclip);
            if (sc3p == bp && dellen < cfg.indelsize)
                for (int tp = bp; tp < bp + dellen; ++tp) vd.refCoverage[tp] += sclip.varsCount;
            for (int ip = bp + 1; ip < sc3p; ++ip) {
                if (!ref.has(dellen + ip)) continue;
                std::string rk(1, ref.at(dellen + ip));
                auto pit = NIV.find(ip);
                if (pit == NIV.end()) continue;
                auto vit = pit->second.find(rk);
                if (vit == pit->second.end()) continue;
                rmCnt(vit->second, sclip);
                if (vit->second.varsCount == 0) pit->second.erase(vit);
                if (pit->second.empty()) NIV.erase(pit);
            }
            sclip.used = (bp != 0);
        }
        // Java realignlgdel l.1173-1179: re-run realigndel on this single large deletion (mismatch-SNV
        // attribution + noPassingReads fold-in) and bump the SV anchor's split count by reads it drew in.
        {
            int origCnt = tv.varsCount;
            realignOneDel(vd, ref, cfg, region, maxReadLength, bams, bp, gt, origCnt);
            auto pit2 = NIV.find(bp);
            int newCnt = (pit2 != NIV.end() && pit2->second.count(gt)) ? pit2->second[gt].varsCount : origCnt;
            auto svit = vd.svInfoAt.find(bp);
            if (svit != vd.svInfoAt.end()) svit->second.splits += newCnt - origCnt;
        }
        // VariationRealigner l.1181-1183: lift the split-read counts to the discordant-pair coverage.
        { auto pit3 = NIV.find(bp);
          if (svcov > 0 && pit3 != NIV.end() && pit3->second.count(gt)) {
              Variation& tvr = pit3->second[gt];
              if (svcov > tvr.varsCount && tvr.varsCount > 0)
                  addVarFactor(tvr, (svcov - tvr.varsCount) / (double)tvr.varsCount);
          } }
        if (VERBOSE) { auto pq = NIV.find(bp); int vc = (pq != NIV.end() && pq->second.count(gt)) ? pq->second[gt].varsCount : tv.varsCount;
            vlog("  Found lgdel done: ", bp, " ", gt, " ", p, " 5' ", seq, " ", vc, "\n\n"); }   // java:1184
    }

    // 3' soft-clipped reads
    svcov = 0;   // Java l.1203: reset before the 3' loop
    for (auto& [p, sc3vp] : collectSorted(vd.softClips3End)) {
        Sclip& sc3v = *sc3vp;
        int cnt = sc3v.varsCount;
        if (cnt < cfg.minReads) break;
        if (sc3v.used) continue;
        std::string seq = findconseq(sc3v, 3);
        if (seq.empty() || (int)seq.size() < 7) continue;
        if (VERBOSE) vlog("  Working Realignlgdel: 3' ", p, " '", seq, "' ", cnt, "\n");   // java:1226
        int bp = findbp(seq, p + 5, ref, 1, vd.chrLen, cfg.indelsize);
        std::string EXTRA;
        if (bp == 0) {
            if (islowcomplexseq(seq)) continue;
            Match match = findMatch(seq, ref, p, 1, Reference::SEED_1, 1);
            bp = match.bp; EXTRA = match.extra;
            if (!(bp != 0 && bp - p > 15)) continue;
            // markSV (VariationRealigner 1244-1258): mark reciprocal discordant DEL clusters used and
            // fold their pairs/clusters/svcov in, so findDELdisc doesn't emit a second variation.
            SVMark svm = markSV(p, bp, {&vd.svfdel, &vd.svrdel}, maxReadLength);
            svcov = svm.cov;
            if (svcov == 0 && cnt <= cfg.minReads) continue;
            { SVInfo& sv = vd.svInfoAt[p]; sv.type = "DEL"; sv.pairs += svm.pairs; sv.splits += cnt; sv.clusters += svm.clusters; }
            // partialPipeline reload (VariationRealigner 1260-1273): breakpoint past the region end ->
            // re-read coverage at [max(bp-maxReadLength, region.end+1), bp+maxReadLength].
            if (bp > region.end) {
                int tts = (bp - maxReadLength <= region.end) ? region.end + 1 : bp - maxReadLength;
                int tte = bp + maxReadLength;
                jvGetRef(ref, cfg, tts, tte, maxReadLength, true, cfg.chromosomeNameIsNumber && chrNameFor(true, region.chr) != region.chr);
                reload(tts + 200, tte - 200);
            }
        }
        int dellen = bp - p;
        std::string extra;
        if (!EXTRA.empty()) dellen -= (int)EXTRA.size();
        else { int en = 0; while (en < (int)seq.size() && !(ref.has(bp + en) && seq[en] == ref.at(bp + en))) { extra += seq[en]; en++; } }
        std::string gt = "-" + std::to_string(dellen);
        int sc5p = bp;
        bp = p; // set to 5'
        if (!extra.empty()) { gt = "-" + std::to_string(dellen) + "&" + extra; sc5p += (int)extra.size(); }
        else if (!EXTRA.empty()) gt = "-" + std::to_string(dellen) + "&" + EXTRA;
        else {
            while (ref.has(bp - 1) && ref.has(bp + dellen - 1) && ref.at(bp - 1) == ref.at(bp + dellen - 1)) {
                bp--; if (bp != 0) sc5p--;
            }
            // The 5' walk moved the breakpoint off p; carry the SV split marker with it
            // (VariationRealigner ~1303-1310).
            if (bp != p) {
                auto svit = vd.svInfoAt.find(p);
                if (svit != vd.svInfoAt.end()) { vd.svInfoAt[bp] = svit->second; vd.svInfoAt.erase(svit); }
            }
        }
        // VariationRealigner.realignlgdel l.1305-1310: likely a false positive.
        if (NIV.count(bp) && vd.svInfoAt.count(bp) && !vd.softClips5End.count(sc5p)) {
            if (svcov == 0 && cnt <= cfg.minReads) { vd.svInfoAt.erase(bp); continue; }
        }
        if (VERBOSE) vlog("  Found Realignlgdel: bp: ", bp, " ", gt, " 3' ", p, " 5'clip: ", sc5p, " '", seq, "' ", cnt, "\n");   // java:1351
        Variation& tv = getVariation(NIV, bp, gt);
        tv.qstd = true; tv.pstd = true;
        if (dellen < cfg.indelsize)   // Java l.1317: bp + dellen + extra.length() + EXTRA.length()
            for (int tp = bp; tp < bp + dellen + (int)extra.size() + (int)EXTRA.size(); ++tp) vd.refCoverage[tp] += sc3v.varsCount;
        if (!vd.refCoverage.count(bp)) vd.refCoverage[bp] = vd.refCoverage.count(p - 1) ? vd.refCoverage[p - 1] : sc3v.varsCount;
        sc3v.meanPosition += (double)dellen * sc3v.varsCount;
        adjCnt(tv, sc3v); sc3v.used = true;
        // Java realignlgdel l.1341-1348: re-run realigndel on this single large deletion.
        {
            int origCnt = tv.varsCount;
            realignOneDel(vd, ref, cfg, region, maxReadLength, bams, bp, gt, origCnt);
            auto pit2 = NIV.find(bp);
            int newCnt = (pit2 != NIV.end() && pit2->second.count(gt)) ? pit2->second[gt].varsCount : origCnt;
            auto svit = vd.svInfoAt.find(bp);
            if (svit != vd.svInfoAt.end()) svit->second.splits += newCnt - origCnt;
        }
        if (VERBOSE) { auto pq = NIV.find(bp); int vc = (pq != NIV.end() && pq->second.count(gt)) ? pq->second[gt].varsCount : tv.varsCount;
            vlog("  Found lgdel: ", bp, " ", gt, " ", p, " 3' '", seq, "' ", vc, "\n\n"); }   // java:1352
        // VariationRealigner l.1353-1355: lift the split-read counts to the discordant-pair coverage.
        { auto pit3 = NIV.find(bp);
          if (svcov > 0 && pit3 != NIV.end() && pit3->second.count(gt)) {
              Variation& tvr = pit3->second[gt];
              if (svcov > tvr.varsCount && tvr.varsCount > 0)
                  addVarFactor(tvr, (svcov - tvr.varsCount) / (double)tvr.varsCount);
          } }
    }
    if (VERBOSE) vlog("  Done: Realignlgdel\n\n");   // java:1362
}

// ---- realignlgins30 (large insertions from paired 5'/3' soft-clips) ------------------------------

struct Match35 { int b5; int b3; int score; };
static Match35 find35match(const std::string& seq5, const std::string& seq3) {
    const int longMismatch = 2;
    int maxLen = 0, b3 = 0, b5 = 0;
    const int s5 = (int)seq5.size(), s3 = (int)seq3.size();
    // Same scan as before, on contiguous buffers: r3[k] = seq3[s3-1-k] (so substr(seq3,-j-n,1) is
    // r3[j-1+n]) and f5 = seq5 followed by a sentinel that always mismatches (the "" past the end).
    // The loop bound n <= min(s3-j, s5-i) is the original `n + j <= s3 && i + n <= s5`.
    std::string r3(seq3.rbegin(), seq3.rend());
    std::string f5(seq5);
    f5.push_back((char)0xFF);
    const char* R3 = r3.data();
    const char* F5 = f5.data();
    // A start (i,j) can only qualify (n - nm > 8) if its first 9 aligned bases hold at most
    // `longMismatch` mismatches: the third mismatch inside them stops the scan with n <= 8. Count those
    // mismatches for every j of this i with 9 vectorisable byte passes, and run the scan only where
    // the count is <= 2 (all other starts are rejected by the scan itself, so the result is identical).
    static thread_local std::vector<unsigned char> W;
    if ((int)W.size() < s3) W.resize((size_t)s3);
    unsigned char* Wp = W.data();
    for (int i = 0; i < s5 - 8; ++i) {
        if (s3 - 9 > 0) std::memset(Wp + 1, 0, (size_t)(s3 - 9));
        for (int t = 0; t < 9; ++t) {
            const char ft = F5[i + t];
            const char* rr = R3 + t - 1;       // rr[j] == R3[j-1+t]
            simd::add_neq(Wp, rr, ft, 1, s3 - 8);
        }
        for (int j = 1; j < s3 - 8; ++j) {
            if (Wp[j] > longMismatch) continue;
            int nm = 0, n = 0;
            const int nmax = std::min(s3 - j, s5 - i);
            const char* a = R3 + (j - 1);
            const char* b = F5 + i;
            while (n <= nmax) {
                if (a[n] != b[n]) { if (++nm > longMismatch) break; }
                n++;
            }
            if (n - nm > maxLen && n - nm > 8 && nm / (double)n < 0.1 &&
                (n + j >= s3 || i + n >= s5)) {
                if (VERBOSE) vlog("      Found 35 Match, ", seq5, " ", seq3, " ", n + j, "\t", s3, "\t", i + n, "\t", s5, "\t", n, "\t", nm, "\t", i, "\t", j, "\n");   // java:2035
                return { i, j, n - nm };
            }
        }
    }
    return { b5, b3, maxLen };
}

void realignlgins30(VariationData& vd, Reference& ref, const Config& cfg, const Region& region, int maxReadLength,
                    const std::vector<BamReader*>& bams) {
    auto& NIV = vd.nonInsertionVariants;
    const int EXT = Config::EXTENSION;
    auto collect = [&](std::map<int, Sclip>& clips) {
        std::vector<std::pair<int, Sclip*>> v;
        for (auto& [p, sc] : clips)
            if (p >= region.start - EXT && p <= region.end + EXT) v.push_back({p, &sc});
        std::sort(v.begin(), v.end(), [](auto& a, auto& b) {
            if (a.second->varsCount != b.second->varsCount) return a.second->varsCount > b.second->varsCount;
            return a.first < b.first;
        });
        return v;
    };
    auto tmp5 = collect(vd.softClips5End);
    auto tmp3 = collect(vd.softClips3End);
    for (auto& [p5, sc5vp] : tmp5) {
        Sclip& sc5v = *sc5vp;
        int cnt5 = sc5v.varsCount;
        if (sc5v.used) continue;
        for (auto& [p3, sc3vp] : tmp3) {
            Sclip& sc3v = *sc3vp;
            int cnt3 = sc3v.varsCount;
            if (sc5v.used) break;
            if (sc3v.used) continue;
            if (p5 - p3 > maxReadLength * 2.5) continue;
            if (p3 - p5 > maxReadLength - 10) continue;
            const std::string& seq5 = findconseq(sc5v, 5);
            const std::string& seq3 = findconseq(sc3v, 3);
            if ((int)seq5.size() <= 10 || (int)seq3.size() <= 10) continue;
            if (VERBOSE) vlog("  Working lgins30: ", p3, " ", p5, " 3: ", seq3, " ", cnt3, " 5: ", reverseStr(seq5), " ", cnt5, "\n");   // java:1430
            if (!(cnt5 / (double)cnt3 >= 0.08 && cnt5 / (double)cnt3 <= 12)) continue;
            Match35 m = find35match(seq5, seq3);
            int bp5 = m.b5, bp3 = m.b3, score = m.score;
            if (score == 0) continue;
            int smscore = score / 2;
            std::string ins = (bp3 + smscore > 1) ? substr(seq3, 0, -(bp3 + smscore) + 1) : seq3;
            if (bp5 + smscore > 0) ins += reverseStr(substr(seq5, 0, bp5 + smscore));
            if (islowcomplexseq(ins)) {
                if (VERBOSE) vlog("  Discard low complexity insertion found ", ins, ".\n");   // java:1457
                continue;
            }
            int bi = 0; bool isIns = false, isDel = false; std::string key;
            if (VERBOSE) vlog("  Found candidate lgins30: ", p3, " ", p5, " ", ins, "\n");   // java:1465
            if (p5 > p3) {
                if ((int)seq3.size() > (int)ins.size() &&
                    !ismatch(substr(seq3, (int)ins.size()), joinRef(ref, p5, p5 + (int)seq3.size() - (int)ins.size() + 2), 1)) continue;
                if ((int)seq5.size() > (int)ins.size() &&
                    !ismatch(substr(seq5, (int)ins.size()), joinRef(ref, p3 - ((int)seq5.size() - (int)ins.size()) - 2, p3 - 1), -1)) continue;
                if (VERBOSE) vlog("  Found lgins30 complex: ", p3, " ", p5, " ", ins.size(), " ", ins, "\n");   // java:1476
                std::string tmp = joinRef(ref, p3, p5 - 1);
                if ((int)tmp.size() > (int)ins.size()) { key = std::to_string(p3 - p5) + "^" + ins; bi = p3; isDel = true; }
                else if ((int)tmp.size() < (int)ins.size()) {
                    ins = substr(ins, 0, (int)ins.size() - (int)tmp.size()) + "&" + substr(ins, p3 - p5);
                    key = "+" + ins; bi = p3 - 1; isIns = true;
                } else { key = "-" + std::to_string((int)ins.size()) + "^" + ins; bi = p3; isDel = true; }
            } else {
                if ((int)seq3.size() > (int)ins.size() &&
                    !ismatch(substr(seq3, (int)ins.size()), joinRef(ref, p5, p5 + (int)seq3.size() - (int)ins.size() + 2), 1)) continue;
                if ((int)seq5.size() > (int)ins.size() &&
                    !ismatch(substr(seq5, (int)ins.size()), joinRef(ref, p3 - ((int)seq5.size() - (int)ins.size()) - 2, p3 - 1), -1)) continue;
                std::string tmp;
                if ((int)ins.size() <= p3 - p5) {
                    int rpt = 2, tnr = 3;
                    while (((p3 - p5 + (int)ins.size()) / (double)tnr) / (double)ins.size() > 1) {
                        if ((p3 - p5 + (int)ins.size()) % tnr == 0) rpt++;
                        tnr++;
                    }
                    tmp += joinRef(ref, p5, p5 + (p3 - p5 + (int)ins.size()) / (double)rpt - (int)ins.size());
                    ins = "+" + tmp + ins;
                } else {
                    tmp += joinRef(ref, p5, p3 - 1);
                    if (((int)ins.size() - (int)tmp.size()) % 2 == 0) {
                        int tex = ((int)ins.size() - (int)tmp.size()) / 2;
                        ins = (tmp + substr(ins, 0, tex)) == substr(ins, tex) ? ("+" + substr(ins, tex)) : "+" + tmp + ins;
                    } else ins = "+" + tmp + ins;
                }
                if (VERBOSE) vlog("Found lgins30: ", p3, " ", p5, " ", ins.size(), " ", tmp, " + ", ins, "\n");   // java:1532
                key = ins; bi = p5 - 1; isIns = true;
            }
            Variation& vref = isIns ? vd.insertionVariants[bi][key] : NIV[bi][key];
            sc3v.used = true; sc5v.used = true;
            vref.pstd = true; vref.qstd = true;
            vd.refCoverage[bi] += sc5v.varsCount;
            if (VERBOSE) vlog(" lgins30 Found: '", isIns || isDel ? key : ins, "' ", bi, " ", bp3, " ", bp5, "\n");   // java:1543
            if (isIns) {
                Variation* mvref = ref.has(bi) ? getVariationMaybe(NIV, bi, ref.at(bi)) : nullptr;
                adjCnt(vref, sc3v, mvref); adjCnt(vref, sc5v);
                // VariationRealigner.realignlgins30 (l.1549-1555): tandem-repeat reference drain,
                // gated on the 5'/3' breakpoint span (p3-p5), not the ref-extended insertion length.
                if (!bams.empty() && p3 - p5 >= 5 && p3 - p5 < maxReadLength - 10
                        && mvref != nullptr && mvref->varsCount != 0
                        && noPassingReads(bams, chrNameFor(cfg.chromosomeNameIsNumber, region.chr), cfg.chromosomeNameIsNumber, p5, p3)
                        && vref.varsCount > 2 * mvref->varsCount) {
                    adjCnt(vref, *mvref, mvref);
                }
                // VariationRealigner.realignlgins30 re-runs realignins on the allele it just created
                // (Java: realignins({bi:{ins:vref.varsCount}})); the whole-map realignins pass ran
                // earlier in the pipeline and never sees this insertion. This attracts the neighbouring
                // mismatched reads that make up the insertion's per-variant mean-mismatch (NM) count.
                realignOneIns(vd, ref, cfg, maxReadLength, bi, key, vref.varsCount);
            } else if (isDel) {
                adjCnt(vref, sc3v, ref.has(bi) ? getVariationMaybe(NIV, bi, ref.at(bi)) : nullptr);
                adjCnt(vref, sc5v);
                // VariationRealigner.realignlgins30 l.1568 re-runs realigndel on the single complex
                // deletion it just built (Java: realigndel(null, {bi:{ins:vref.varsCount}})). Without
                // this, the deletion never scoops the neighbouring mismatched-SNV reads, undercounting
                // its AltDepth (e.g. SRR15006376 chr14:19488409 reported 4 instead of 22). bams=null
                // in Java, so pass an empty list (skips the noPassingReads micro-homology branch).
                realignOneDel(vd, ref, cfg, region, maxReadLength, std::vector<BamReader*>{}, bi, key, vref.varsCount);
            } else { adjCnt(vref, sc3v); adjCnt(vref, sc5v); }
            break;
        }
    }
    if (VERBOSE) vlog("Done: lgins30\n\n");   // java:1584
}

// ---- realignlgins (tandem insertions / duplications from soft-clips) -----------------------------

struct BaseInsertion { int bi; std::string ins; int bi2; };
static BaseInsertion adjInsPosR(int bi, std::string ins, Reference& ref) {
    int n = 1, len = (int)ins.size();
    while (ref.has(bi) && ref.at(bi) == ins[ins.size() - n]) { n++; if (n > len) n = 1; bi--; }
    if (n > 1) ins = substr(ins, 1 - n) + substr(ins, 0, 1 - n);
    return { bi, ins, bi };
}

// VariationRealigner.findbi: slide the soft-clip consensus against the reference to detect a tandem
// insertion (a shift where the overhang re-matches). Returns {breakpoint, inserted seq, bi2}.
static BaseInsertion findbi(const std::string& seq, int position, Reference& ref, int dir, int chrLen) {
    const int maxmm = 3;
    int dirExt = dir == -1 ? 1 : 0;
    int score = 0, bi = 0, bi2 = 0;
    std::string ins;
    for (int n = 6; n < (int)seq.size(); ++n) {
        // VariationRealigner.java:2227: chrLengths.get(chr) unboxed; null (-C, name absent) is an NPE
        if (chrLen < 0) fatalError("option -C: contig name absent from the BAM header; VarDictJava throws a "
                                   "NullPointerException in findbi (VariationRealigner.java:2227)");
        if (position + 6 >= chrLen) break;
        int mm = 0, i = 0;
        std::set<char> m;
        for (i = 0; i + n < (int)seq.size(); ++i) {
            int rp = position + dir * i - dirExt;
            if (rp < 1 || rp > chrLen) break;
            if (!(ref.has(rp) && seq[i + n] == ref.at(rp))) mm++;
            else m.insert(seq[i + n]);
            if (mm > maxmm) break;
        }
        int mnt = (int)m.size();
        if (mnt < 2) continue;
        if ((mnt >= 3 && i + n >= (int)seq.size() - 1 && i >= 8 && mm / (double)i < 0.15) ||
            (mnt >= 2 && mm == 0 && i + n == (int)seq.size() && n >= 20 && i >= 8)) {
            std::string insert = substr(seq, 0, n), extra;
            int ept = 0;
            while (n + ept + 1 < (int)seq.size() &&
                   (!(ref.has(position + ept * dir - dirExt) && seq[n + ept] == ref.at(position + ept * dir - dirExt)) ||
                    !(ref.has(position + (ept + 1) * dir - dirExt) && seq[n + ept + 1] == ref.at(position + (ept + 1) * dir - dirExt)))) {
                extra += seq[n + ept]; ept++;
            }
            if (dir == -1) {
                insert += extra;
                std::reverse(insert.begin(), insert.end());
                if (!extra.empty()) insert.insert(insert.size() - extra.size(), "&");
                if (mm == 0 && i + n == (int)seq.size()) {
                    bi = position - 1 - (int)extra.size(); ins = insert; bi2 = position - 1;
                    if (extra.empty()) return adjInsPosR(bi, ins, ref);
                    return { bi, ins, bi2 };
                } else if (i - mm > score) { bi = position - 1 - (int)extra.size(); ins = insert; bi2 = position - 1; score = i - mm; }
            } else {
                int s = -1;
                if (!extra.empty()) insert += "&" + extra;
                else {
                    while (s >= -n && charAt(insert, s) != (char)-1 && ref.has(position + s) && charAt(insert, s) == ref.at(position + s)) s--;
                    if (s < -1) {
                        std::string tins = substr(insert, s + 1, 1 - s);
                        insert.erase(insert.size() + s + 1);
                        insert = tins + insert;
                    }
                }
                if (mm == 0 && i + n == (int)seq.size()) {
                    bi = position + s; ins = insert; bi2 = position + s + (int)extra.size();
                    if (extra.empty()) return adjInsPosR(bi, ins, ref);
                    return { bi, ins, bi2 };
                } else if (i - mm > score) { bi = position + s; ins = insert; bi2 = position + s + (int)extra.size(); score = i - mm; }
            }
        }
    }
    if (bi2 == bi && !ins.empty() && bi != 0) return adjInsPosR(bi, ins, ref);
    return { bi, ins, bi2 };
}

// StructuralVariantsProcessor.isOverlap: shared by markSVDel/markDUPSV. (Definition relocated here so
// the split-read DUP path in realignlgins can reuse it; markSVDel below still calls it.)
static bool isOverlapSV(int s1, int e1, int s2, int e2, int rlen) {
    if (s1 >= e2 || s2 >= e1) return false;
    int p[4] = {s1, e1, s2, e2}; std::sort(p, p + 4);
    int ins = p[2] - p[1];
    if (e1 != s1 && e2 != s2 && ins / (double)(e1 - s1) > 0.75 && ins / (double)(e2 - s2) > 0.75) return true;
    if ((p[1] - p[0]) + (p[3] - p[2]) < 3 * rlen) return true;
    return false;
}

// StructuralVariantsProcessor.markDUPSV: mark same-orientation dup clusters overlapping [start,end]
// used; returns {count of clusters marked (clusters), sum of their varsCount (pairs)}. Note the
// start2/end2 convention differs from markSV (start/mend vs mstart/end swapped).
static std::pair<int,int> markDUPSV(int start, int end,
                                    std::initializer_list<std::vector<Sclip>*> lists, int rlen) {
    int pairs = 0, cnt = 0;
    for (auto* lst : lists) {
        for (auto& sv_r : *lst) {
            int s2, e2;
            if (sv_r.start < sv_r.mstart) { s2 = sv_r.start; e2 = sv_r.mend; }
            else                          { s2 = sv_r.mstart; e2 = sv_r.end; }
            if (VERBOSE) vlog("   Marking DUP SV ", start, " ", end, " ", s2, " ", e2, " cnt: ", sv_r.varsCount, "\n");   // java:1690
            if (isOverlapSV(start, end, s2, e2, rlen)) {
                if (VERBOSE) vlog("       DUP SV ", start, " ", end, " ", s2, " ", e2, " cnt: ", sv_r.varsCount, " marked\n");   // java:1694
                sv_r.used = true;
                cnt++;
                pairs += sv_r.varsCount;
            }
        }
    }
    return {cnt, pairs};
}

// StructuralVariantsProcessor.markSV: mark reciprocal DEL clusters overlapping [start,end] used;
// returns {svcov, clusters, pairs}. start2/end2 use the (end/mstart | mend/start) convention.
static SVMark markSV(int start, int end, std::initializer_list<std::vector<Sclip>*> lists, int rlen) {
    SVMark r{0, 0, 0};
    for (auto* lst : lists) {
        for (auto& sv_r : *lst) {
            int s2, e2;
            if (sv_r.start < sv_r.mstart) { s2 = sv_r.end; e2 = sv_r.mstart; }
            else                          { s2 = sv_r.mend; e2 = sv_r.start; }
            if (VERBOSE) vlog("   Marking SV ", start, " ", end, " ", s2, " ", e2, " cnt: ", sv_r.varsCount, "\n");   // java:1644
            if (isOverlapSV(start, end, s2, e2, rlen)) {
                if (VERBOSE) vlog("       SV ", start, " ", end, " ", s2, " ", e2, " cnt: ", sv_r.varsCount, " marked\n");   // java:1648
                sv_r.used = true;
                r.clusters++;
                r.pairs += sv_r.varsCount;
                if (sv_r.end != sv_r.start)
                    r.cov += (int)((sv_r.varsCount * (long)rlen) / (sv_r.end - sv_r.start)) + 1;
            }
        }
    }
    return r;
}

void realignlgins(VariationData& vd, Reference& ref, const Config& cfg, const Region& region,
                  int maxReadLength, const SVReloadFn& reload, const std::vector<BamReader*>& bams) {
    auto& NIV = vd.nonInsertionVariants;
    const int EXT = Config::EXTENSION;
    auto collect = [&](std::map<int, Sclip>& clips) {
        std::vector<std::pair<int, Sclip*>> v;
        for (auto& [p, sc] : clips) if (p >= region.start - EXT && p <= region.end + EXT) v.push_back({p, &sc});
        std::sort(v.begin(), v.end(), [](auto& a, auto& b) {
            if (a.second->varsCount != b.second->varsCount) return a.second->varsCount > b.second->varsCount;
            return a.first < b.first;
        });
        return v;
    };
    // 5' soft-clips
    for (auto& [p, sc5vp] : collect(vd.softClips5End)) {
        Sclip& sc5v = *sc5vp;
        if (sc5v.varsCount < cfg.minReads) break;
        if (sc5v.used) continue;
        std::string seq = findconseq(sc5v);
        if (seq.empty()) continue;
        if (VERBOSE) vlog("  Working lgins: 5: ", p, " ", seq, " cnt: ", sc5v.varsCount, "\n");   // java:1627
        if ((int)seq.size() < 12) continue;
        BaseInsertion tpl = findbi(seq, p, ref, -1, vd.chrLen);
        int bi = tpl.bi; std::string ins = tpl.ins;
        bool madeSV = false;
        if (bi == 0) {   // findbi failed: seed findMatch DUP path (markDUPSV / partialPipeline gated)
            if (islowcomplexseq(seq)) continue;
            Match match = findMatch(seq, ref, p, -1, Reference::SEED_1, 1);
            bi = match.bp; std::string EXTRA = match.extra;
            if (!(bi != 0 && bi - p > 15 && bi - p < Config::SVMAXLEN)) continue;
            // Large insertion whose partner lands past the region end: re-read coverage over
            // [tts, tte] so refCoverage reflects the true depth (VariationRealigner 1648-1662).
            if (bi > region.end) {
                int tts = bi - maxReadLength;
                int tte = bi + maxReadLength;
                if (bi - maxReadLength <= region.end) tts = region.end + 1;
                jvGetRef(ref, cfg, tts, tte, maxReadLength, true, cfg.chromosomeNameIsNumber && chrNameFor(true, region.chr) != region.chr);
                reload(tts + 200, tte - 200);
            }
            if (bi - p > cfg.SVMINLEN + 2 * Config::SVFLANK) {
                ins = joinRef(ref, p, p + Config::SVFLANK - 1);
                ins += "<dup" + std::to_string(bi - p - 2 * Config::SVFLANK + 1) + ">";
                ins += joinRefFor5Lgins(ref, bi - Config::SVFLANK + 1, bi, seq, EXTRA);
            } else {
                ins = joinRefFor5Lgins(ref, p, bi, seq, EXTRA);
            }
            ins += EXTRA;
            // markDUPSV(p, bi): mark same-orientation dup clusters overlapping [p, bi] and collect
            // their pair support (VariationRealigner 1673). bi here is still the match position.
            auto dupmark = markDUPSV(p, bi, {&vd.svfdup, &vd.svrdup}, maxReadLength);
            if (!vd.refCoverage.count(p - 1) || (vd.refCoverage.count(bi) && vd.refCoverage[p - 1] < vd.refCoverage[bi])) {
                vd.refCoverage[p - 1] = vd.refCoverage.count(bi) ? vd.refCoverage[bi] : sc5v.varsCount;
            } else if (sc5v.varsCount > vd.refCoverage[p - 1]) vd.refCoverage[p - 1] += sc5v.varsCount;
            bi = p - 1;
            // VariationRealigner.getSV(nonInsertionVariants, bi): anchor a DUP SV marker at bi so
            // ToVarsBuilder (which iterates nonInsertionVariants) visits this position and emits the
            // insertion. splits accumulates the split count; pairs/clusters come from markDUPSV.
            NIV[bi];  // create the non-insertion anchor (empty allele map)
            SVInfo& sv = vd.svInfoAt[bi];
            sv.type = "DUP"; sv.splits += sc5v.varsCount;
            sv.pairs += dupmark.second; sv.clusters += dupmark.first;
            madeSV = true;
        }
        if (VERBOSE) vlog("  Found candidate lgins from 5: ", bi, " +", ins, " ", p, " ", seq, "\n");   // java:1700
        Variation& iref = vd.insertionVariants[bi]["+" + ins];
        iref.pstd = true; iref.qstd = true;
        adjCnt(iref, sc5v);
        // Java increments refCoverage only when the anchor carries no SV marker (sv == null).
        if (NIV.count(bi) && !madeSV && !vd.svInfoAt.count(bi)) vd.refCoverage[bi] += sc5v.varsCount;
        int len = (int)ins.size(); if (ins.find('&') != std::string::npos) len--;
        if (!sc5v.seq.empty()) {
            int seqLen = sc5v.seq.rbegin()->first + 1;
            for (int ii = len + 1; ii < seqLen; ++ii) {
                int pii = bi - ii + len;
                auto sit = sc5v.seq.find(ii); if (sit == sc5v.seq.end()) continue;
                for (auto& [tnt, tv] : sit->second) {
                    Variation& tvr = getVariation(NIV, pii, std::string(1, tnt));
                    adjCnt(tvr, *tv); tvr.pstd = true; tvr.qstd = true;
                    vd.refCoverage[pii] += tv->varsCount;
                }
            }
        }
        sc5v.used = (bi + len != 0);
        // VariationRealigner.realignlgins (1738-1748): re-run realignins on the freshly created
        // insertion (the whole-map pass ran before this insertion existed) so it attracts the reads
        // that span it, then bump the SV anchor's split count by the newly attracted reads.
        {
            int origCount = iref.varsCount;
            std::string newins = realignOneIns(vd, ref, cfg, maxReadLength, bi, "+" + ins, origCount);
            if (newins.empty()) newins = "+" + ins; // VariationRealigner.java:1741-1745
            Variation& kref = vd.insertionVariants[bi][newins];
            auto svit = vd.svInfoAt.find(bi);
            if (svit != vd.svInfoAt.end()) svit->second.splits += kref.varsCount - origCount;
            // VariationRealigner.realignlgins (1749-1755): a tandem-repeat insertion (rpflag) with no
            // read spanning the locus as reference (noPassingReads) drains the remaining reference
            // reads at bi onto the insertion (adjCnt with referenceVar == mref).
            bool rpflag = true;
            for (int i = 0; i < (int)ins.size(); i++)
                if (!(ref.has(bi + 1 + i) && ref.at(bi + 1 + i) == ins[i])) { rpflag = false; break; }
            Variation* mref = ref.has(bi) ? getVariationMaybe(NIV, bi, ref.at(bi)) : nullptr;
            if (rpflag && !bams.empty() && (int)ins.size() >= 5 && (int)ins.size() < maxReadLength - 10
                    && mref != nullptr && mref->varsCount != 0
                    && noPassingReads(bams, chrNameFor(cfg.chromosomeNameIsNumber, region.chr), cfg.chromosomeNameIsNumber, bi, bi + (int)ins.size())
                    && kref.varsCount > 2 * mref->varsCount) {
                adjCnt(kref, *mref, mref);
            }
        }
    }
    // 3' soft-clips
    for (auto& [p, sc3vp] : collect(vd.softClips3End)) {
        Sclip& sc3v = *sc3vp;
        if (sc3v.varsCount < cfg.minReads) break;
        if (sc3v.used) continue;
        std::string seq = findconseq(sc3v);
        if (seq.empty()) continue;
        if (VERBOSE) vlog("  Working lgins 3: ", p, " ", seq, " cnt: ", sc3v.varsCount, "\n");   // java:1790
        if ((int)seq.size() < 12) continue;
        BaseInsertion tpl = findbi(seq, p, ref, 1, vd.chrLen);
        int bi = tpl.bi; std::string ins = tpl.ins;
        if (bi == 0) {
            if (islowcomplexseq(seq)) continue;
            Match match = findMatch(seq, ref, p, 1, Reference::SEED_1, 1);
            bi = match.bp; std::string EXTRA = match.extra;
            if (!(bi != 0 && p - bi > 15 && p - bi < Config::SVMAXLEN)) continue;
            // Large insertion whose partner lands before the region start: re-read coverage over
            // [tts, tte] so refCoverage reflects the true depth (VariationRealigner 1812-1828).
            if (bi < region.start) {
                int tts = bi - maxReadLength;
                int tte = bi + maxReadLength;
                if (bi + maxReadLength >= region.start) tte = region.start - 1;
                jvGetRef(ref, cfg, tts, tte, maxReadLength, true, cfg.chromosomeNameIsNumber && chrNameFor(true, region.chr) != region.chr);
                reload(tts + 200, tte - 200);
            }
            int shift5 = 0;
            while (ref.has(p - 1) && ref.has(bi - 1) && ref.at(p - 1) == ref.at(bi - 1)) { p--; bi--; shift5++; }
            if (p - bi > cfg.SVMINLEN + 2 * Config::SVFLANK) {
                ins = joinRefFor3Lgins(ref, bi, bi + Config::SVFLANK - 1, shift5, seq, EXTRA);
                ins += "<dup" + std::to_string(p - bi - 2 * Config::SVFLANK) + ">";
                ins += joinRef(ref, p - Config::SVFLANK, p - 1);
            } else {
                ins = joinRefFor3Lgins(ref, bi, p - 1, shift5, seq, EXTRA);
            }
            ins += EXTRA;
            // markDUPSV(bi, p-1): same-orientation dup cluster pair support (VariationRealigner 1847).
            auto dupmark = markDUPSV(bi, p - 1, {&vd.svfdup, &vd.svrdup}, maxReadLength);
            bi = bi - 1;
            // getSV anchor (see 5' branch): make ToVarsBuilder visit bi and emit the insertion.
            NIV[bi];
            SVInfo& sv = vd.svInfoAt[bi];
            sv.type = "DUP"; sv.splits += sc3v.varsCount;
            sv.pairs += dupmark.second; sv.clusters += dupmark.first;
            if (!vd.refCoverage.count(bi) || (vd.refCoverage.count(p) && vd.refCoverage[bi] < vd.refCoverage[p])) {
                vd.refCoverage[bi] = vd.refCoverage.count(p) ? vd.refCoverage[p] : sc3v.varsCount;
            } else if (sc3v.varsCount > vd.refCoverage[bi]) vd.refCoverage[bi] += sc3v.varsCount;
        }
        if (VERBOSE) vlog("  Found candidate lgins from 3: ", bi, " +", ins, " ", p, " ", seq, "\n");   // java:1874
        Variation& iref = vd.insertionVariants[bi]["+" + ins];
        iref.pstd = true; iref.qstd = true;
        Variation* lref = ref.has(bi) ? getVariationMaybe(NIV, bi, ref.at(bi)) : nullptr;
        double m3 = sc3v.varsCount ? sc3v.meanPosition / sc3v.varsCount : 0;
        if (p - bi > m3) lref = nullptr;
        adjCnt(iref, sc3v, lref);
        int len = (int)ins.size(); if (ins.find('&') != std::string::npos) len--;
        if (!sc3v.seq.empty()) {
            int lenSeq = sc3v.seq.rbegin()->first + 1;
            for (int ii = len; ii < lenSeq; ++ii) {
                int pii = p + ii - len;
                auto sit = sc3v.seq.find(ii); if (sit == sc3v.seq.end()) continue;
                for (auto& [tnt, tv] : sit->second) {
                    Variation& vref = getVariation(NIV, pii, std::string(1, tnt));
                    adjCnt(vref, *tv); vref.pstd = true; vref.qstd = true;
                    vd.refCoverage[pii] += tv->varsCount;
                }
            }
        }
        sc3v.used = true;
        // VariationRealigner.realignlgins (1917-1920): re-run realignins on the created insertion and
        // bump the SV anchor's split count by the newly attracted reads (see the 5' branch).
        {
            int origCount = iref.varsCount;
            realignOneIns(vd, ref, cfg, maxReadLength, bi, "+" + ins, origCount); // result unused (Java:1918)
            Variation& kref = iref; // Java:1920 reads iref, which follows a NEWINS rename
            auto svit = vd.svInfoAt.find(bi);
            if (svit != vd.svInfoAt.end()) svit->second.splits += kref.varsCount - origCount;
            // VariationRealigner.realignlgins (1921-1926): tandem-repeat reference drain (see 5' branch).
            bool rpflag = true;
            for (int i = 0; i < (int)ins.size(); i++)
                if (!(ref.has(bi + 1 + i) && ref.at(bi + 1 + i) == ins[i])) { rpflag = false; break; }
            Variation* mref = ref.has(bi) ? getVariationMaybe(NIV, bi, ref.at(bi)) : nullptr;
            if (rpflag && !bams.empty() && (int)ins.size() >= 5 && (int)ins.size() < maxReadLength - 10
                    && mref != nullptr && mref->varsCount != 0
                    && noPassingReads(bams, chrNameFor(cfg.chromosomeNameIsNumber, region.chr), cfg.chromosomeNameIsNumber, bi, bi + (int)ins.size())
                    && kref.varsCount > 2 * mref->varsCount) {
                adjCnt(kref, *mref, mref);
            }
        }
    }
}

// ---- Structural variants: discordant-pair deletions ---------------------------------------------
// Ports VariationRealigner.filterSV/checkCluster + StructuralVariantsProcessor.findDELdisc/markSV/
// isOverlap for the DEL discordant-pair path. Turns svfdel/svrdel clusters into a <DEL> Variation at
// the breakpoint plus an SVInfo (splits/pairs/clusters) marker consumed by callVariants.

namespace {
struct Cluster {
    int mateStart_ms=0, mateEnd_me=0, cnt=0, mateLength_mlen=0, start_s=0, end_e=0;
    double pmean_rp=0, qmean_q=0, Qmean_Q=0, nm=0;
};

// VariationRealigner.checkCluster: collapse a cluster's mates into the dominant sub-cluster (mates
// grouped by mate start within MINSVCDIST*rlen). Returns an all-zero Cluster (mateStart_ms==0) when
// the top sub-cluster holds < 60% of the mates.
Cluster checkCluster(std::vector<Mate>& mates, int rlen) {
    std::stable_sort(mates.begin(), mates.end(),
                     [](const Mate& a, const Mate& b) { return a.mateStart_ms < b.mateStart_ms; });
    std::vector<Cluster> clusters;
    { const Mate& f = mates[0]; Cluster c; c.mateStart_ms=f.mateStart_ms; c.mateEnd_me=f.mateEnd_me;
      c.start_s=f.start_s; c.end_e=f.end_e; clusters.push_back(c); }
    int cur = 0;
    for (const Mate& m : mates) {
        if (m.mateStart_ms - clusters[cur].mateEnd_me > Config::MINSVCDIST * rlen) {
            Cluster c; c.mateStart_ms=m.mateStart_ms; c.mateEnd_me=m.mateEnd_me;
            c.start_s=m.start_s; c.end_e=m.end_e; clusters.push_back(c); cur++;
        }
        Cluster& g = clusters[cur];
        g.cnt++;
        g.mateLength_mlen += m.mateLength_mlen;
        if (m.mateEnd_me > g.mateEnd_me) g.mateEnd_me = m.mateEnd_me;
        if (m.start_s < g.start_s) g.start_s = m.start_s;
        if (m.end_e > g.end_e) g.end_e = m.end_e;
        g.pmean_rp += m.pmean_rp; g.qmean_q += m.qmean_q; g.Qmean_Q += m.Qmean_Q; g.nm += m.nm;
    }
    std::stable_sort(clusters.begin(), clusters.end(),
                     [](const Cluster& a, const Cluster& b) { return a.cnt > b.cnt; });
    if (VERBOSE) {   // VariationRealigner.java:261-265
        std::string m = "Clusters; ";
        for (auto& c : clusters) m += vcat(c.cnt, "; ", c.start_s, "; ", c.end_e, "; ", c.mateStart_ms, "; ", c.mateEnd_me, "; ");
        vlog(m, "; out of; ", mates.size(), "\n");
    }
    const Cluster& fc = clusters[0];
    Cluster res;
    if (fc.cnt / (double)mates.size() >= 0.60) {
        res = fc;
        res.mateLength_mlen = fc.mateLength_mlen / fc.cnt;
    }
    return res;
}

void filterSVList(std::vector<Sclip>& list, int maxReadLength,
                  std::map<int, std::vector<Sclip*>>* softp2sv) {
    for (auto& sv : list) {
        if (sv.mates.empty()) { sv.used = true; continue; }
        Cluster cl = checkCluster(sv.mates, maxReadLength);
        if (cl.mateStart_ms != 0) {
            sv.mstart = cl.mateStart_ms; sv.mend = cl.mateEnd_me; sv.varsCount = cl.cnt;
            sv.mlen = cl.mateLength_mlen; sv.start = cl.start_s; sv.end = cl.end_e;
            sv.meanPosition = cl.pmean_rp; sv.meanQuality = cl.qmean_q;
            sv.meanMappingQuality = cl.Qmean_Q; sv.numberOfMismatches = cl.nm;
        } else {
            sv.used = true;
        }
        if (sv.disc != 0 && sv.varsCount / (double)sv.disc < 0.5) {
            if (!(sv.varsCount / (double)sv.disc >= 0.35 && sv.varsCount >= 5)) sv.used = true;
        }
        // dominant soft-clip position (max count; lowest position on tie)
        sv.softp = sv.soft.empty() ? 0 : dominantSoft(sv);
        // VariationRealigner.filterSV (l.201-205): register this cluster under its dominant soft clip.
        if (softp2sv && sv.softp != 0) (*softp2sv)[sv.softp].push_back(&sv);
        if (VERBOSE)   // VariationRealigner.java:209
            vlog("SV cluster: ", cl.start_s, " ", cl.end_e, " ", cl.mateStart_ms, " ", cl.mateEnd_me, " Cnt: ", sv.varsCount,
                 " Discordant Cnt: ", sv.disc, " Softp: ", sv.softp, " Used: ", sv.used, "\n");
    }
}

// StructuralVariantsProcessor.markSV: mark reciprocal-orientation clusters overlapping [start,end] used.
void markSVDel(int start, int end, std::vector<Sclip>& list, int rlen) {
    for (auto& sv_r : list) {
        int s2, e2;
        if (sv_r.start < sv_r.mstart) { s2 = sv_r.end; e2 = sv_r.mstart; }
        else                          { s2 = sv_r.mend; e2 = sv_r.start; }
        if (VERBOSE) vlog("   Marking SV ", start, " ", end, " ", s2, " ", e2, " cnt: ", sv_r.varsCount, "\n");   // java:1644
        if (isOverlapSV(start, end, s2, e2, rlen)) {
            if (VERBOSE) vlog("       SV ", start, " ", end, " ", s2, " ", e2, " cnt: ", sv_r.varsCount, " marked\n");   // java:1648
            sv_r.used = true;
        }
    }
}
} // anonymous namespace

void filterSVStructures(VariationData& vd, int maxReadLength) {
    // Java filterAllSVStructures order: INV clusters, then DEL, then DUP. The insertion order into
    // SOFTP2SV must follow this (each list appends its softp clusters), so it is preserved here.
    auto& s2sv = vd.SOFTP2SV;
    filterSVList(vd.svfinv3, maxReadLength, &s2sv);
    filterSVList(vd.svrinv3, maxReadLength, &s2sv);
    filterSVList(vd.svfinv5, maxReadLength, &s2sv);
    filterSVList(vd.svrinv5, maxReadLength, &s2sv);
    filterSVList(vd.svfdel, maxReadLength, &s2sv);
    filterSVList(vd.svrdel, maxReadLength, &s2sv);
    filterSVList(vd.svfdup, maxReadLength, &s2sv);
    filterSVList(vd.svrdup, maxReadLength, &s2sv);
    // Inter-chromosomal fusion clusters (filterAllSVStructures l.153-158): filtered like the rest so
    // their dominant soft clips register in SOFTP2SV (the findsv INV-suppression guard reads them).
    // svffus/svrfus are HashMap<String,List<Sclip>> in Java: iterate in String-hash bucket order.
    auto fusOrder = [](std::map<std::string, std::vector<Sclip>>& m, const std::vector<std::string>& insertion) {
        std::vector<std::string> keys = insertion;   // insertion order = bucket tie order
        size_t cap = 16; while (keys.size() > cap * 3 / 4) cap *= 2;
        std::vector<std::pair<size_t, size_t>> idx;
        for (size_t i = 0; i < keys.size(); ++i) {
            uint32_t h = 0; for (unsigned char ch : keys[i]) h = 31 * h + ch;
            h ^= h >> 16; idx.emplace_back(h & (cap - 1), i);
        }
        std::stable_sort(idx.begin(), idx.end());
        std::vector<std::string> out; for (auto& p : idx) out.push_back(keys[p.second]);
        return out;
    };
    for (const auto& mchr : fusOrder(vd.svffus, vd.svffusOrder)) filterSVList(vd.svffus[mchr], maxReadLength, &s2sv);
    for (const auto& mchr : fusOrder(vd.svrfus, vd.svrfusOrder)) filterSVList(vd.svrfus[mchr], maxReadLength, &s2sv);
    // filterAllSVStructures (l.159-164): sort each soft-clip's SV clusters by varsCount descending, so
    // SOFTP2SV[p][0] is the dominant cluster the findsv guard tests. Stable to match Java's List.sort.
    for (auto& [p, v] : s2sv)
        std::stable_sort(v.begin(), v.end(),
                         [](const Sclip* a, const Sclip* b) { return a->varsCount > b->varsCount; });
}

// StructuralVariantsProcessor.findDEL (VarDictJava StructuralVariantsProcessor.java 138-475). For each
// discordant DEL cluster, take its dominant soft clip, match the clip consensus to the reciprocal
// breakpoint, build a <DEL> variation there, and raise its coverage to the far breakpoint's coverage so
// a low-VAF SV over a high-coverage locus is dropped by isGoodVar (as VarDict does). Marks the cluster
// used so findDELdisc skips it. Only the split-read-confirmed (softp!=0) and near-anchor (no-softp)
// branches are ported; both mirror the Java control flow exactly.
void findDEL(VariationData& vd, Reference& ref, const Config& cfg, const Region& region,
             int maxReadLength, const SVReloadFn& reload) {
    if (cfg.disableSV) return;
    auto& NIV = vd.nonInsertionVariants;

    // Synthetic pair-support Variation folded into the deletion (Java builds `tv` from del: half fwd,
    // half rev, quality scaled by mcnt/varsCount; here mcnt==varsCount so the scale is identity).
    auto buildTv = [](const Sclip& del, int mcnt) {
        Variation tv;
        tv.varsCount = mcnt; tv.highQualityReadsCount = mcnt;
        tv.varsCountOnForward = mcnt / 2; tv.varsCountOnReverse = mcnt - mcnt / 2;
        tv.meanQuality = del.meanQuality * mcnt / del.varsCount;
        tv.meanPosition = del.meanPosition * mcnt / del.varsCount;
        tv.meanMappingQuality = del.meanMappingQuality * mcnt / del.varsCount;
        tv.numberOfMismatches = del.numberOfMismatches * mcnt / del.varsCount;
        return tv;
    };
    auto dominantSoftp = [](const Sclip& del) {
        return del.soft.empty() ? 0 : dominantSoft(del);
    };

    // Forward DEL clusters (svfdel): reads anchor left, mates map far right; the 3' soft clip carries the
    // post-deletion (right-flank) sequence, matched forward (dir=1).
    for (Sclip& del : vd.svfdel) {
        if (del.used) continue;
        if (del.varsCount < cfg.minReads) continue;
        int softp = dominantSoftp(del);
        if (VERBOSE) vlog("\n\nWorking DEL 5' ", softp, " mate cluster cnt: ", del.varsCount, "\n");   // StructuralVariantsProcessor.java:159
        if (softp != 0) {
            auto it = vd.softClips3End.find(softp);
            if (it == vd.softClips3End.end()) continue;
            Sclip& scv = it->second;
            if (scv.used) continue;
            std::string seq = findconseq(scv);
            if (seq.empty() || (int)seq.size() < Reference::SEED_2) continue;
            jvGetRef(ref, cfg, del.mstart, del.mend, 300, true);   // StructuralVariantsProcessor.java:174 / 344
            if (!(ref.has(del.mstart) && ref.has(del.mend))) {
                ref.ensure(del.mstart - 500, del.mend + 500, cfg.numberNucleotideToExtend + 500);
                reload(del.mstart, del.mend);
            }
            Match m = findMatch(seq, ref, softp, 1, Reference::SEED_1, 3);
            int bp = m.bp;
            if (bp == 0) continue;
            if (!(bp - softp > 30 && isOverlapSV(softp, bp, del.end, del.mstart, maxReadLength))) continue;
            bp--;
            int dellen = bp - softp + 1;
            const auto& refseqs = ref;
            while (refseqs.has(bp) && refseqs.has(softp - 1) && refseqs.at(bp) == refseqs.at(softp - 1)) {
                bp--; if (bp != 0) softp--;
            }
            Variation& vref = getVariation(NIV, softp, "-" + std::to_string(dellen));
            vref.varsCount = 0;
            SVInfo& sv = vd.svInfoAt[softp];
            sv.type = "DEL"; sv.pairs += del.varsCount; sv.splits += scv.varsCount; sv.clusters++;
            if (!(vd.refCoverage.count(softp) && vd.refCoverage[softp] > del.varsCount))
                vd.refCoverage[softp] = del.varsCount;
            if (vd.refCoverage.count(bp) && vd.refCoverage[softp] < vd.refCoverage[bp])
                vd.refCoverage[softp] = vd.refCoverage[bp];
            Variation* refVar = ref.has(softp) ? getVariationMaybe(NIV, softp, ref.at(softp)) : nullptr;
            adjCnt(vref, scv, refVar);
            Variation tv = buildTv(del, del.varsCount);
            adjCnt(vref, tv);
            del.used = true;
            markSVDel(softp, bp, vd.svrdel, maxReadLength);
            if (VERBOSE) vlog("    Found DEL SV from 5' softclip unhappy reads: ", bp, " -", dellen, " Cnt: ", del.varsCount, " AdjCnt: ", del.varsCount, "\n");   // java:233
        } else {
            if (VERBOSE) vlog("\n\nWorking DEL 5' no softp mate cluster cnt: ", del.varsCount, "\n");   // java:237
            // Java no-softp branch (StructuralVariantsProcessor 236-238) loads ONLY the reference bases
            // (getReference) here - NOT the reads (no partialPipeline). Re-reading reads would pollute
            // maxReadLength / soft clips and perturb the downstream findDELdisc estimate, so ensure the
            // reference window without a read reload.
            jvGetRef(ref, cfg, del.mstart, del.mend, 300, true);   // java:240 / 403
            if (!(ref.has(del.mstart) && ref.has(del.mend)))
                ref.ensure(del.mstart - 500, del.mend + 500, cfg.numberNucleotideToExtend + 500);
            for (int i : javaSclipOrder(vd.softClips3End)) {   // Java iterates the HashMap in bucket order
                Sclip& scv = vd.softClips3End[i];
                if (scv.used) continue;
                if (!(i >= del.end - 3 && i - del.end < 3 * maxReadLength)) continue;
                std::string seq = findconseq(scv);
                if (seq.empty() || (int)seq.size() < Reference::SEED_2) continue;
                softp = i;
                Match m = findMatch(seq, ref, softp, 1, Reference::SEED_1, 3);
                int bp = m.bp;
                if (bp == 0) { m = findMatch(seq, ref, softp, 1, Reference::SEED_2, 0); bp = m.bp; }
                if (bp == 0) continue;
                if (!(bp - softp > 30 && isOverlapSV(softp, bp, del.end, del.mstart, maxReadLength))) continue;
                bp--;
                int dellen = bp - softp + 1;
                Variation& vref = getVariation(NIV, softp, "-" + std::to_string(dellen));
                vref.varsCount = 0;
                SVInfo& sv = vd.svInfoAt[softp];
                sv.type = "DEL"; sv.pairs += del.varsCount; sv.splits += scv.varsCount; sv.clusters++;
                if (!(vd.refCoverage.count(softp) && vd.refCoverage[softp] > del.varsCount))
                    vd.refCoverage[softp] = del.varsCount;
                if (vd.refCoverage.count(bp) && vd.refCoverage[softp] < vd.refCoverage[bp])
                    vd.refCoverage[softp] = vd.refCoverage[bp];
                adjCnt(vref, scv);
                Variation tv = buildTv(del, del.varsCount);
                adjCnt(vref, tv);
                del.used = true;
                markSVDel(softp, bp, vd.svrdel, maxReadLength);
                if (VERBOSE) vlog("    Found DEL SV from 5' softclip happy reads: ", bp, " -", dellen, " Cnt: ", del.varsCount, " AdjCnt: ", del.varsCount, "\n");   // java:304
                break;
            }
        }
    }

    // Reverse DEL clusters (svrdel): reads anchor right, mates map far left; the 5' soft clip carries the
    // pre-deletion (left-flank) sequence, matched on the reverse walk (dir=-1).
    for (Sclip& del : vd.svrdel) {
        if (del.used) continue;
        if (del.varsCount < cfg.minReads) continue;
        int softp = dominantSoftp(del);
        if (softp != 0) {
            if (VERBOSE) vlog("\n\nWorking DEL 3' ", softp, " mate cluster cnt: ", del.varsCount, "\n");   // java:330
            auto it = vd.softClips5End.find(softp);
            if (it == vd.softClips5End.end()) continue;
            Sclip& scv = it->second;
            if (scv.used) continue;
            std::string seq = findconseq(scv);
            if (seq.empty() || (int)seq.size() < Reference::SEED_2) continue;
            jvGetRef(ref, cfg, del.mstart, del.mend, 300, true);   // StructuralVariantsProcessor.java:174 / 344
            if (!(ref.has(del.mstart) && ref.has(del.mend))) {
                ref.ensure(del.mstart - 500, del.mend + 500, cfg.numberNucleotideToExtend + 500);
                reload(del.mstart, del.mend);
            }
            Match m = findMatch(seq, ref, softp, -1, Reference::SEED_1, 3);
            int bp = m.bp;
            if (bp == 0) { m = findMatch(seq, ref, softp, -1, Reference::SEED_2, 0); bp = m.bp; }
            if (bp == 0) continue;
            if (!(softp - bp > 30 && isOverlapSV(bp, softp, del.mend, del.start, maxReadLength))) continue;
            bp++; softp--;
            int dellen = softp - bp + 1;
            Variation& vref = getVariation(NIV, bp, "-" + std::to_string(dellen));
            vref.varsCount = 0;
            SVInfo& sv = vd.svInfoAt[bp];
            sv.type = "DEL"; sv.pairs += del.varsCount; sv.splits += scv.varsCount; sv.clusters++;
            adjCnt(vref, scv);
            if (!(vd.refCoverage.count(bp) && vd.refCoverage[bp] > del.varsCount))
                vd.refCoverage[bp] = del.varsCount;
            if (vd.refCoverage.count(softp) && vd.refCoverage[softp] > vd.refCoverage[bp])
                vd.refCoverage[bp] = vd.refCoverage[softp];
            Variation tv = buildTv(del, del.varsCount);
            adjCnt(vref, tv);
            del.used = true;
            markSVDel(bp, softp, vd.svfdel, maxReadLength);
            if (VERBOSE) vlog("    Found DEL SV from 3' softclip unhappy reads: ", bp, " -+", dellen, " Cnt: ", del.varsCount, " AdjCnt: ", del.varsCount, "\n");   // java:396
        } else {
            if (VERBOSE) vlog("\n\nWorking DEL 3' no softp mate cluster ", region.chr, " ", del.mstart, " ", del.mend, " cnt: ", del.varsCount, "\n");   // java:400
            // Java no-softp branch (StructuralVariantsProcessor 399-401) loads ONLY the reference bases
            // (getReference), NOT the reads - see the forward no-softp branch above.
            jvGetRef(ref, cfg, del.mstart, del.mend, 300, true);   // java:240 / 403
            if (!(ref.has(del.mstart) && ref.has(del.mend)))
                ref.ensure(del.mstart - 500, del.mend + 500, cfg.numberNucleotideToExtend + 500);
            for (int i : javaSclipOrder(vd.softClips5End)) {
                Sclip& scv = vd.softClips5End[i];
                if (scv.used) continue;
                if (!(i <= del.start + 3 && del.start - i < 3 * maxReadLength)) continue;
                std::string seq = findconseq(scv);
                if (seq.empty() || (int)seq.size() < Reference::SEED_2) continue;
                softp = i;
                Match m = findMatch(seq, ref, softp, -1, Reference::SEED_1, 3);
                int bp = m.bp;
                if (bp == 0) { m = findMatch(seq, ref, softp, -1, Reference::SEED_2, 0); bp = m.bp; }
                if (bp == 0) continue;
                if (!(softp - bp > 30 && isOverlapSV(bp, softp, del.mend, del.start, maxReadLength))) continue;
                bp++; softp--;
                int dellen = softp - bp + 1;
                Variation& vref = getVariation(NIV, bp, "-" + std::to_string(dellen));
                vref.varsCount = 0;
                SVInfo& sv = vd.svInfoAt[bp];
                sv.type = "DEL"; sv.pairs += del.varsCount; sv.splits += scv.varsCount; sv.clusters++;
                adjCnt(vref, scv);
                if (!vd.refCoverage.count(bp)) vd.refCoverage[bp] = del.varsCount;
                if (vd.refCoverage.count(softp) && vd.refCoverage[softp] > vd.refCoverage[bp])
                    vd.refCoverage[bp] = vd.refCoverage[softp];
                vd.refCoverage[bp] += scv.varsCount;   // incCnt(refCoverage, bp, scv.varsCount)
                Variation tv = buildTv(del, del.varsCount);
                adjCnt(vref, tv);
                del.used = true;
                markSVDel(bp, softp, vd.svfdel, maxReadLength);
                if (VERBOSE) vlog("    Found DEL SV from 3' softclip happy reads: ", bp, " -", dellen, " Cnt: ", del.varsCount, " AdjCnt: ", del.varsCount, "\n");   // java:469
                break;
            }
        }
    }
}

void findDELdisc(VariationData& vd, Reference& ref, const Config& cfg, const Region& region, int maxReadLength) {
    (void)region;
    auto& NIV = vd.nonInsertionVariants;
    const int MINDIST = 8 * maxReadLength;

    auto buildTv = [](const Sclip& del) {
        Variation tv;
        tv.varsCount = 2 * del.varsCount; tv.highQualityReadsCount = 2 * del.varsCount;
        tv.varsCountOnForward = del.varsCount; tv.varsCountOnReverse = del.varsCount;
        tv.meanQuality = 2 * del.meanQuality; tv.meanPosition = 2 * del.meanPosition;
        tv.meanMappingQuality = 2 * del.meanMappingQuality; tv.numberOfMismatches = 2 * del.numberOfMismatches;
        return tv;
    };

    // forward clusters (svfdel): (svfdel) --> | ........ | <-- (svrdel)
    for (auto& del : vd.svfdel) {
        if (del.used) continue;
        if (!vd.splice.empty() && std::abs(del.mlen) < 250000) continue;   // Java findDELdisc l.1002: stricter for RNA-Seq
        if (del.varsCount < cfg.minReads + 5) continue;
        if (del.mstart <= del.end + MINDIST) continue;
        if (del.varsCount == 0 || del.meanMappingQuality / del.varsCount <= Config::DISCPAIRQUAL) continue;
        int mlen = del.mstart - del.end - maxReadLength / (del.varsCount + 1);
        if (!(mlen > 0 && mlen > MINDIST)) continue;
        int bp = del.end + (maxReadLength / (del.varsCount + 1)) / 2;
        if (del.softp != 0) bp = del.softp;
        if (VERBOSE && !ref.jvHas(bp)) jvGetRef(ref, cfg, bp - 150, bp + 150, mlen < 1000 ? mlen : 1000, false);   // java:1025 / 1088
        ref.ensure(bp - 150, bp + 150, cfg.numberNucleotideToExtend + maxReadLength);
        Variation& vref = getVariation(NIV, bp, "-" + std::to_string(mlen));
        vref.varsCount = 0;
        SVInfo& sv = vd.svInfoAt[bp];
        sv.type = "DEL";
        { auto it = vd.softClips3End.find(del.end + 1); if (it != vd.softClips3End.end()) sv.splits += it->second.varsCount; }
        { auto it = vd.softClips5End.find(del.mstart);  if (it != vd.softClips5End.end())  sv.splits += it->second.varsCount; }
        sv.pairs += del.varsCount;
        sv.clusters++;
        if (VERBOSE) vlog("  Found DEL with discordant pairs only: cnt: ", del.varsCount, " BP: ", bp, " Len: ", mlen, " ", del.start, "-", del.end, "<->", del.mstart, "-", del.mend, "\n");   // java:1038
        Variation tv = buildTv(del);
        adjCnt(vref, tv);
        if (!vd.refCoverage.count(bp)) vd.refCoverage[bp] = 2 * del.varsCount;
        del.used = true;
        markSVDel(del.end, del.mstart, vd.svrdel, maxReadLength);
    }

    // reverse clusters (svrdel)
    for (auto& del : vd.svrdel) {
        if (del.used) continue;
        if (!vd.splice.empty() && std::abs(del.mlen) < 250000) continue;   // Java findDELdisc l.1069
        if (del.varsCount < cfg.minReads + 5) continue;
        if (del.start <= del.mend + MINDIST) continue;
        if (del.varsCount == 0 || del.meanMappingQuality / del.varsCount <= Config::DISCPAIRQUAL) continue;
        int mlen = del.start - del.mend - maxReadLength / (del.varsCount + 1);
        if (!(mlen > 0 && mlen > MINDIST)) continue;
        int bp = del.mend + (maxReadLength / (del.varsCount + 1)) / 2;
        if (VERBOSE && !ref.jvHas(bp)) jvGetRef(ref, cfg, bp - 150, bp + 150, mlen < 1000 ? mlen : 1000, false);   // java:1025 / 1088
        ref.ensure(bp - 150, bp + 150, cfg.numberNucleotideToExtend + maxReadLength);
        Variation& vr = getVariation(NIV, bp, "-" + std::to_string(mlen));
        vr.varsCount = 0;
        SVInfo& sv = vd.svInfoAt[bp];
        sv.type = "DEL";
        { auto it = vd.softClips3End.find(del.mend + 1); if (it != vd.softClips3End.end()) sv.splits += it->second.varsCount; }
        { auto it = vd.softClips5End.find(del.start);   if (it != vd.softClips5End.end())  sv.splits += it->second.varsCount; }
        sv.pairs += del.varsCount;
        sv.clusters += 1;
        if (VERBOSE) vlog("  Found DEL with discordant pairs only (reverse): cnt: ", del.varsCount, " BP: ", bp, " Len: ", mlen, " ", del.start, "-", del.end, "<->", del.mstart, "-", del.mend, "\n");   // java:1102
        if (del.softp != 0) { auto it = vd.softClips5End.find(del.softp); if (it != vd.softClips5End.end()) it->second.used = true; }
        Variation tv = buildTv(del);
        adjCnt(vr, tv);
        if (!vd.refCoverage.count(bp)) vd.refCoverage[bp] = 2 * del.varsCount;
        if (vd.refCoverage.count(del.start) && vd.refCoverage[bp] < vd.refCoverage[del.start])
            vd.refCoverage[bp] = vd.refCoverage[del.start];
        del.used = true;
        jvGetRef(ref, cfg, del.mstart - 100, del.mend + 100, 200, false);   // java:1128
        ref.ensure(del.mstart - 100, del.mend + 100, cfg.numberNucleotideToExtend + 200);
        markSVDel(del.mend, del.start, vd.svfdel, maxReadLength);
    }
}

// StructuralVariantsProcessor.findINVdisc (java 1141-1334): <INV> from reciprocal same-orientation
// discordant clusters only (no split reads needed). 5' pairs (svfinv5 x svrinv5) first, then 3' pairs
// (svfinv3 x svrinv3); the matching reciprocal lists of the other end are marked used.
void findINVdisc(VariationData& vd, Reference& ref, const Config& cfg, const Region& region, int maxReadLength) {
    (void)region;
    auto& NIV = vd.nonInsertionVariants;
    const int SVFLANK = Config::SVFLANK;
    auto run = [&](std::vector<Sclip>& fl, std::vector<Sclip>& rl, bool five,
                   std::vector<Sclip>& m1, std::vector<Sclip>& m2) {
        for (auto& f : fl) {
            if (f.used) continue;
            int cnt = f.varsCount, me = f.mend, ms = f.mstart, end = f.end, start = f.start;
            double nm = f.numberOfMismatches, pmean = f.meanPosition, qmean = f.meanQuality, Qmean = f.meanMappingQuality;
            if (five && !(Qmean / (double)cnt > Config::DISCPAIRQUAL)) continue;   // java 1160 (5' only)
            for (auto& r : rl) {
                if (r.used) continue;
                int rcnt = r.varsCount, rstart = r.start, rms = r.mstart;
                double rnm = r.numberOfMismatches, rpmean = r.meanPosition, rqmean = r.meanQuality, rQmean = r.meanMappingQuality;
                if (!(rQmean / (double)rcnt > Config::DISCPAIRQUAL)) continue;
                if (!(cnt + rcnt > cfg.minReads + 5)) continue;
                bool ov = five ? isOverlapSV(end, me, rstart, rms, maxReadLength)
                               : isOverlapSV(me, end, rms, rstart, maxReadLength);
                if (!ov) continue;
                int bp, pe;
                if (five) { bp = std::abs((end + rstart) / 2); pe = std::abs((me + rms) / 2); }
                else      { pe = std::abs((end + rstart) / 2); bp = std::abs((me + rms) / 2); }
                int need = five ? pe : bp;
                if (VERBOSE && !ref.jvHas(need)) jvGetRef(ref, cfg, need - 150, need + 150, 300, false);   // java:1186 / 1276
                if (!ref.has(need)) ref.ensure(need - 150, need + 150, cfg.numberNucleotideToExtend + 300);
                int len = pe - bp + 1;
                std::string ins5 = reverseComplement(joinRef(ref, bp, bp + SVFLANK - 1));
                std::string ins3 = reverseComplement(joinRef(ref, pe - SVFLANK + 1, pe));
                std::string ins = ins3 + "<inv" + std::to_string(len - 2 * SVFLANK) + ">" + ins5;
                if (len - 2 * SVFLANK <= 0) ins = reverseComplement(joinRef(ref, bp, pe));
                if (VERBOSE) {   // java:1197 (5') / 1287 (3')
                    if (five) vlog("  Found INV with discordant pairs only 5': cnt: ", cnt, " Len: ", len, " ", end, "-", rstart, "<->", me, "-", rms, " ", ins, "\n");
                    else      vlog("  Found INV with discordant pairs only 3': cnt: ", cnt, " Len: ", len, " ", me, "-", rms, "<->", end, "-", rstart, " ", ins, "\n");
                }
                Variation& vref = getVariation(NIV, bp, "-" + std::to_string(len) + "^" + ins);
                f.used = true; r.used = true;
                vref.pstd = true; vref.qstd = true;
                Variation tmp;
                tmp.varsCount = cnt + rcnt; tmp.highQualityReadsCount = cnt + rcnt;
                tmp.varsCountOnForward = cnt; tmp.varsCountOnReverse = rcnt;
                tmp.meanQuality = qmean + rqmean; tmp.meanPosition = pmean + rpmean;
                tmp.meanMappingQuality = Qmean + rQmean; tmp.numberOfMismatches = nm + rnm;
                adjCnt(vref, tmp);
                SVInfo& sv = vd.svInfoAt[bp];
                sv.type = "INV"; sv.pairs += cnt;
                if (five) {
                    { auto it = vd.softClips5End.find(start); if (it != vd.softClips5End.end()) sv.splits += it->second.varsCount; }
                    { auto it = vd.softClips5End.find(ms);    if (it != vd.softClips5End.end()) sv.splits += it->second.varsCount; }
                } else {
                    { auto it = vd.softClips3End.find(end + 1); if (it != vd.softClips3End.end()) sv.splits += it->second.varsCount; }
                    { auto it = vd.softClips3End.find(me + 1);  if (it != vd.softClips3End.end()) sv.splits += it->second.varsCount; }
                }
                sv.clusters++;
                if (!vd.refCoverage.count(bp)) vd.refCoverage[bp] = 2 * cnt;
                markSV(bp, pe, {&m1, &m2}, maxReadLength);
            }
        }
    };
    run(vd.svfinv5, vd.svrinv5, true, vd.svfinv3, vd.svrinv3);
    run(vd.svfinv3, vd.svrinv3, false, vd.svfinv5, vd.svrinv5);
}

// StructuralVariantsProcessor.findDUPdisc (StructuralVariantsProcessor.java 1330-1608). Turns a
// discordant duplication cluster (svfdup/svrdup) into a <DUP> at its breakpoint: refine the breakpoint
// from the dominant soft clip's split-read match, build the "+<dup>" insertion, and fold the pair count
// + both soft-clip split counts into the SV marker (Seg splits-pairs-clusters). Marks the cluster and
// the reciprocal-orientation clusters used. Emission mirrors the realignlgins split-read DUP path.
void findDUPdisc(VariationData& vd, Reference& ref, const Config& cfg, const Region& region,
                 int maxReadLength, const SVReloadFn& reload) {
    auto& NIV = vd.nonInsertionVariants;
    const int SVFLANK = Config::SVFLANK;
    auto isHasEq = [&](int a, int b) { return ref.has(a) && ref.has(b) && ref.at(a) == ref.at(b); };
    auto isLoaded = [&](int a, int b) { return a >= ref.loadedStart() && b <= ref.loadedEnd(); };
    auto mkTmp = [](int tcnt, int cntf, int cntr, double qf, double qr, double Qf, double Qr,
                    double pf, double pr, double nf, double nr) {
        Variation t; t.varsCount = tcnt; t.extracnt = tcnt; t.highQualityReadsCount = tcnt;
        t.varsCountOnForward = cntf; t.varsCountOnReverse = cntr;
        t.meanQuality = qf + qr; t.meanPosition = pf + pr;
        t.meanMappingQuality = Qf + Qr; t.numberOfMismatches = nf + nr;
        return t;
    };
    auto domSoft = [](const Sclip& dup) { return dominantSoft(dup); };  // Java stable sort by value desc

    // forward clusters (svfdup)
    for (auto& dup : vd.svfdup) {
        if (dup.used) continue;
        int ms = dup.mstart, me = dup.mend, cnt = dup.varsCount, end = dup.end, start = dup.start;
        double pmean = dup.meanPosition, qmean = dup.meanQuality, Qmean = dup.meanMappingQuality, nm = dup.numberOfMismatches;
        (void)start;
        if (!(cnt >= cfg.minReads + 5)) continue;
        if (!(Qmean / cnt > Config::DISCPAIRQUAL)) continue;
        int mlen = end - ms + maxReadLength / cnt;
        int bp = ms - (maxReadLength / cnt) / 2;
        int pe = end;
        if (!isLoaded(ms, me)) {
            if (VERBOSE && !ref.jvIsLoaded(ms, me) && !ref.jvHas(bp)) jvGetRef(ref, cfg, bp - 150, bp + 150, 300, false);   // java:1366
            if (!ref.has(bp)) ref.ensure(bp - 150, bp + 150, cfg.numberNucleotideToExtend + 300);
            reload(ms, me);
        }
        int cntf = cnt, cntr = cnt;
        double qmeanf = qmean, qmeanr = qmean, Qmeanf = Qmean, Qmeanr = Qmean;
        double pmeanf = pmean, pmeanr = pmean, nmf = nm, nmr = nm;
        if (!dup.soft.empty()) {
            pe = domSoft(dup);
            auto it3 = vd.softClips3End.find(pe);
            if (it3 == vd.softClips3End.end()) continue;
            if (it3->second.used) continue;
            Sclip& cs3 = it3->second;
            cntf = cs3.varsCount; qmeanf = cs3.meanQuality; Qmeanf = cs3.meanMappingQuality;
            pmeanf = cs3.meanPosition; nmf = cs3.numberOfMismatches;
            std::string seq = findconseq(cs3);
            Match match = findMatch(seq, ref, bp, 1, Reference::SEED_1, 3);
            int tbp = match.bp;
            if (tbp != 0 && tbp < pe) {
                cs3.used = true;
                while (isHasEq(pe - 1, tbp - 1)) { tbp--; if (tbp != 0) pe--; }
                mlen = pe - tbp; bp = tbp; pe--; end = pe;
                auto it5 = vd.softClips5End.find(bp);
                if (it5 != vd.softClips5End.end()) {
                    Sclip& cs5 = it5->second;
                    cntr = cs5.varsCount; qmeanr = cs5.meanQuality; Qmeanr = cs5.meanMappingQuality;
                    pmeanr = cs5.meanPosition; nmr = cs5.numberOfMismatches;
                }
            }
        }
        std::string ins5 = joinRef(ref, bp, bp + SVFLANK - 1);
        std::string ins3 = joinRef(ref, pe - SVFLANK + 1, pe);
        std::string ins = ins5 + "<dup" + std::to_string(mlen - 2 * SVFLANK) + ">" + ins3;
        Variation& vref = getVariation(vd.insertionVariants, bp, "+" + ins);
        vref.varsCount = 0;
        NIV[bp];
        SVInfo& sv = vd.svInfoAt[bp];
        sv.type = "DUP"; sv.pairs += cnt;
        if (dup.softp != 0) { auto it = vd.softClips3End.find(dup.softp); if (it != vd.softClips3End.end()) sv.splits += it->second.varsCount; }
        sv.clusters++;
        if (VERBOSE) vlog("  Found DUP with discordant pairs only (forward): cnt: ", cnt, " BP: ", bp, " END: ", pe, " ", ins, " Len: ", mlen, " ", start, "-", end, "<->", ms, "-", me, "\n");   // java:1449
        int tcnt = cntr + cntf;
        Variation tmp = mkTmp(tcnt, cntf, cntr, qmeanf, qmeanr, Qmeanf, Qmeanr, pmeanf, pmeanr, nmf, nmr);
        adjCnt(vref, tmp);
        dup.used = true;
        if (!vd.refCoverage.count(bp)) vd.refCoverage[bp] = tcnt;
        if (vd.refCoverage.count(end) && vd.refCoverage[bp] < vd.refCoverage[end]) vd.refCoverage[bp] = vd.refCoverage[end];
        auto tup = markDUPSV(bp, pe, {&vd.svrdup}, maxReadLength);
        sv.clusters += tup.first;
    }

    // reverse clusters (svrdup)
    for (auto& dup : vd.svrdup) {
        if (dup.used) continue;
        int ms = dup.mstart, me = dup.mend, cnt = dup.varsCount, start = dup.start;
        double pmean = dup.meanPosition, qmean = dup.meanQuality, Qmean = dup.meanMappingQuality, nm = dup.numberOfMismatches;
        if (cnt < cfg.minReads + 5) continue;
        if (!(Qmean / cnt > Config::DISCPAIRQUAL)) continue;
        int mlen = me - start + maxReadLength / cnt;
        int bp = start - (maxReadLength / cnt) / 2;
        int pe = mlen + bp - 1;
        int tpe = pe;
        if (!isLoaded(ms, me)) {
            if (VERBOSE && !ref.jvIsLoaded(ms, me) && !ref.jvHas(pe)) jvGetRef(ref, cfg, pe - 150, pe + 150, 300, false);   // java:1509
            if (!ref.has(pe)) ref.ensure(pe - 150, pe + 150, cfg.numberNucleotideToExtend + 300);
            reload(ms, me);
        }
        int cntf = cnt, cntr = cnt;
        double qmeanf = qmean, qmeanr = qmean, Qmeanf = Qmean, Qmeanr = Qmean;
        double pmeanf = pmean, pmeanr = pmean, nmf = nm, nmr = nm;
        if (!dup.soft.empty()) {
            bp = domSoft(dup);
            auto it5 = vd.softClips5End.find(bp);
            if (it5 == vd.softClips5End.end()) continue;
            Sclip& cs5 = it5->second;
            if (cs5.used) continue;
            cntr = cs5.varsCount; qmeanr = cs5.meanQuality; Qmeanr = cs5.meanMappingQuality;
            pmeanr = cs5.meanPosition; nmr = cs5.numberOfMismatches;
            std::string seq = findconseq(cs5);
            Match match = findMatch(seq, ref, pe, -1, Reference::SEED_1, 3);
            int tbp = match.bp;
            if (tbp != 0 && tbp > bp) {
                cs5.used = true;
                pe = tbp; mlen = pe - bp + 1; tpe = pe + 1;
                while (isHasEq(tpe, bp + (tpe - pe - 1))) tpe++;
                auto it3 = vd.softClips3End.find(tpe);
                if (it3 != vd.softClips3End.end()) {
                    Sclip& cs3 = it3->second;
                    cntf = cs3.varsCount; qmeanf = cs3.meanQuality; Qmeanf = cs3.meanMappingQuality;
                    pmeanf = cs3.meanPosition; nmf = cs3.numberOfMismatches;
                }
            }
        }
        std::string ins5 = joinRef(ref, bp, bp + SVFLANK - 1);
        std::string ins3 = joinRef(ref, pe - SVFLANK + 1, pe);
        std::string ins = ins5 + "<dup" + std::to_string(mlen - 2 * SVFLANK) + ">" + ins3;
        Variation& vref = getVariation(vd.insertionVariants, bp, "+" + ins);
        vref.varsCount = 0;
        NIV[bp];
        SVInfo& sv = vd.svInfoAt[bp];
        sv.type = "DUP"; sv.pairs += cnt;
        { auto it = vd.softClips5End.find(bp);  if (it != vd.softClips5End.end()) sv.splits += it->second.varsCount; }
        { auto it = vd.softClips3End.find(tpe); if (it != vd.softClips3End.end()) sv.splits += it->second.varsCount; }
        sv.clusters++;
        if (VERBOSE) vlog("  Found DUP with discordant pairs only (reverse): cnt: ", cnt, " BP: ", bp, " Len: ", mlen, " ", start, "-", dup.end, "<->", ms, "-", me, "\n");   // java:1584
        int tcnt = cntr + cntf;
        Variation tmp = mkTmp(tcnt, cntf, cntr, qmeanf, qmeanr, Qmeanf, Qmeanr, pmeanf, pmeanr, nmf, nmr);
        adjCnt(vref, tmp);
        dup.used = true;
        if (!vd.refCoverage.count(bp)) vd.refCoverage[bp] = tcnt;
        if (vd.refCoverage.count(me) && vd.refCoverage[bp] < vd.refCoverage[me]) vd.refCoverage[bp] = vd.refCoverage[me];
        auto tup = markDUPSV(bp, pe, {&vd.svfdup}, maxReadLength);
        sv.clusters += tup.first;
    }
}

// StructuralVariantsProcessor.findINVsub: pair-assisted inversion caller. Walks a discordant
// same-orientation INV cluster list (svfinv5/svrinv5/svfinv3/svrinv3), takes the cluster's dominant
// soft-clip position, finds the reciprocal breakpoint by matching the soft-clip consensus against the
// reverse-complemented reference (findMatchRev), and emits a "-<len>^<ins5><invM><ins3>" variation at
// the anchor position. The soft-clip reads are folded into the inversion and (dir==-1) subtracted from
// the reference variation via the 3-arg adjCnt, so the reference coverage is not double-counted.
// Returns after the first cluster that yields an inversion (mirrors the Java `return vref`).
static void findINVsub(std::vector<Sclip>& svref, int dir, int side,
                       VariationData& vd, Reference& ref, const Config& cfg,
                       const Region& region, int maxReadLength, const SVReloadFn& reload,
                       const std::vector<BamReader*>& bams) {
    auto& NIV = vd.nonInsertionVariants;
    for (Sclip& inv : svref) {
        if (inv.used) continue;
        if (inv.varsCount < cfg.minReads) continue;
        // dominant soft-clip position (max count; lowest position on tie), matching filterSV ordering.
        int softp = inv.soft.empty() ? 0 : dominantSoft(inv);
        std::map<int, Sclip>& sclip = dir == 1 ? vd.softClips3End : vd.softClips5End;
        if (VERBOSE) vlog("\n\nWorking INV ", softp, " ", dir, " _", side, " pair_cnt: ", inv.varsCount, "\n");   // java:521

        // Pull the reciprocal breakpoint's reference AND reads into the window if it lies outside it
        // (Java's getReference(500) + partialPipeline reload over [mstart-200, mend+200]). The re-read
        // populates refCoverage at the far anchor, so a low-VAF inversion sitting on a high-coverage
        // locus is AF-filtered exactly as in VarDict (without it, its Depth collapses to the alt count
        // and it is emitted as a false positive).
        if (!(ref.has(inv.mstart) && ref.has(inv.mend))) {
            jvGetRef(ref, cfg, inv.mstart, inv.mend, 500, true);   // java:524
            ref.ensure(inv.mstart - 500, inv.mend + 500, cfg.numberNucleotideToExtend + 500);
            reload(inv.mstart, inv.mend);
        }

        int bp = 0; Sclip* scv = nullptr; std::string seq, extra;
        if (softp != 0) {
            auto it = sclip.find(softp); if (it == sclip.end()) continue;
            scv = &it->second; if (scv->used) continue;
            seq = findconseq(*scv); if (seq.empty()) continue;
            Match m = findMatchRev(seq, ref, softp, dir); bp = m.bp; extra = m.extra;
            if (bp == 0) { m = findMatchRev(seq, ref, softp, dir, Reference::SEED_2, 0); bp = m.bp; extra = m.extra; }
            if (bp == 0) continue;
        } else {
            int sp = dir == 1 ? inv.end : inv.start;
            for (int i = 1; i <= 2 * maxReadLength; i++) {
                int cp = sp + i * dir;
                auto it = sclip.find(cp); if (it == sclip.end()) continue;
                scv = &it->second; if (scv->used) continue;
                seq = findconseq(*scv); if (seq.empty()) continue;
                Match m = findMatchRev(seq, ref, cp, dir); bp = m.bp; extra = m.extra;
                if (bp == 0) { m = findMatchRev(seq, ref, cp, dir, Reference::SEED_2, 0); bp = m.bp; extra = m.extra; }
                if (bp == 0) continue;
                softp = cp;
                if ((dir == 1 && std::abs(bp - inv.mend) < Config::MINSVCDIST * maxReadLength)
                    || (dir == -1 && std::abs(bp - inv.mstart) < Config::MINSVCDIST * maxReadLength)) break;
            }
            if (bp == 0) continue;
        }
        if (VERBOSE) vlog("    ", softp, " ", bp, " ", dir, " _", side, " ", seq, " pair_cnt: ", inv.varsCount, " soft_cnt: ", scv ? scv->varsCount : 0, "\n");   // java:594
        if (side == 5) { if (dir == -1) bp--; }
        else { if (dir == 1) { bp++; if (bp != 0) softp--; } else { softp--; } }
        if (side == 3) { int tmp = bp; bp = softp; softp = tmp; }
        auto comp = [](char ch) { return complementBase(ch); };
        if ((dir == -1 && side == 5) || (dir == 1 && side == 3)) {
            while (ref.has(softp) && ref.has(bp) && ref.at(softp) == comp(ref.at(bp))) { softp++; if (softp != 0) bp--; }
        }
        while (ref.has(softp - 1) && ref.has(bp + 1) && ref.at(softp - 1) == comp(ref.at(bp + 1))) { softp--; if (softp != 0) bp++; }

        if (bp > softp && bp - softp > 150 && (bp - softp) / (double)std::abs(inv.mlen) < 1.5) {
            int len = bp - softp + 1;
            std::string ins5 = reverseComplement(joinRef(ref, bp - Config::SVFLANK + 1, bp));
            std::string ins3 = reverseComplement(joinRef(ref, softp, softp + Config::SVFLANK - 1));
            std::string ins = ins5 + "<inv" + std::to_string(len - 2 * Config::SVFLANK) + ">" + ins3;
            if (len - 2 * Config::SVFLANK <= 0) ins = reverseComplement(joinRef(ref, softp, bp));
            if (dir == 1 && !extra.empty()) { extra = reverseComplement(extra); ins = extra + ins; }
            else if (dir == -1 && !extra.empty()) { ins = ins + extra; }
            std::string gt = "-" + std::to_string(len) + "^" + ins;

            Variation& vref = getVariation(NIV, softp, gt);
            inv.used = true; vref.pstd = true; vref.qstd = true;
            SVInfo& sv = vd.svInfoAt[softp];
            sv.type = "INV"; sv.splits += scv->varsCount; sv.pairs += inv.varsCount; sv.clusters++;

            Variation* vrefSoftp = (dir == -1 && ref.has(softp))
                ? getVariationMaybe(NIV, softp, ref.at(softp)) : nullptr;
            adjCnt(vref, *scv, vrefSoftp);
            vd.refCoverage[softp] = vd.refCoverage.count(softp - 1) ? vd.refCoverage[softp - 1] : inv.varsCount;
            scv->used = true;
            // Java re-runs realigndel on the single {softp:{gt:inv.varsCount}} INV "deletion" hash
            // (StructuralVariantsProcessor.findINVsub l.658-667). The opposite-strand soft clip at softp
            // (reverse-complement of scv) gets attracted into the inversion, raising AltDepth/coverage.
            realignOneDel(vd, ref, cfg, region, maxReadLength, bams, softp, gt, inv.varsCount);
            if (VERBOSE) {   // java:676
                std::string cov = refCovStr(vd, softp);
                vlog("  Found INV SV: ", seq, " ", softp, " ", gt, " BP: ", bp, " cov: ", cov, " Cnt: ", inv.varsCount, " EXTRA: ", extra, " ", inv.mstart, " ",
                     inv.mend, " ", inv.mlen, " cnt: ", scv->varsCount, " ", (bp - softp) / std::abs(inv.mlen), "\t DIR: ", dir, " Side: _", side, "\n");
            }
            return;
        }
    }
}

void findINV(VariationData& vd, Reference& ref, const Config& cfg, const Region& region,
             int maxReadLength, const SVReloadFn& reload, const std::vector<BamReader*>& bams) {
    if (cfg.disableSV) return;
    findINVsub(vd.svfinv5, 1, 5, vd, ref, cfg, region, maxReadLength, reload, bams);
    findINVsub(vd.svrinv5, -1, 5, vd, ref, cfg, region, maxReadLength, reload, bams);
    findINVsub(vd.svfinv3, 1, 3, vd, ref, cfg, region, maxReadLength, reload, bams);
    findINVsub(vd.svrinv3, -1, 3, vd, ref, cfg, region, maxReadLength, reload, bams);
}


// StructuralVariantsProcessor.checkPairs (1748-1790): the best-supported unused discordant DEL cluster
// whose breakpoint midpoints overlap [start,end]; every overlapping cluster is marked used.
struct PairsData { int pairs = 0; double pmean = 0, qmean = 0, Qmean = 0, nm = 0; };
static PairsData checkPairs(const std::string& chr, int start, int end, std::initializer_list<std::vector<Sclip>*> lists, int rlen) {
    PairsData pd;
    for (auto* lst : lists) {
        for (auto& svr : *lst) {
            if (svr.used) continue;
            int s = (svr.start + svr.end) / 2, e = (svr.mstart + svr.mend) / 2;
            if (s > e) std::swap(s, e);
            if (!isOverlapSV(start, end, s, e, rlen)) continue;
            if (svr.varsCount > pd.pairs)
                pd = { svr.varsCount, svr.meanPosition, svr.meanQuality, svr.meanMappingQuality, svr.numberOfMismatches };
            svr.used = true;
            if (VERBOSE) vlog("      Pair [", chr, ":", s, "-", e, "] overlapping [", chr, ":", start, "-", end, "] found and marked.\n");   // java:1778
        }
    }
    return pd;
}

// findsv candidate deletion: Variation carrying the discordant-pair support folded into the split clip.
static Variation pairsVariation(const PairsData& pd) {
    Variation t;
    t.varsCount = pd.pairs; t.highQualityReadsCount = pd.pairs;
    t.varsCountOnForward = pd.pairs / 2; t.varsCountOnReverse = pd.pairs - pd.pairs / 2;
    t.meanPosition = pd.pmean; t.meanQuality = pd.qmean; t.meanMappingQuality = pd.Qmean; t.numberOfMismatches = pd.nm;
    return t;
}

// StructuralVariantsProcessor.findsv: split-read SVs on 3'/5' soft clips. The forward findMatch branch
// (candidate DEL/DUP) needs discordant-pair support via checkPairs, which is unported (no discordant SV
// pairs are collected on WES targets, so checkPairs would return 0 and Java just `continue`s); the DUP
// sub-branch is empty in Java. Only the candidate-inversion path (findMatch fails, findMatchRev matches
// the reverse strand) emits variations here, producing the split-read <INV> calls (SVinfo cnt-0-0).
void findsv(VariationData& vd, Reference& ref, const Config& cfg, const Region& region, int maxReadLength) {
    auto& NIV = vd.nonInsertionVariants;

    // fillAndSortTmpSV: unused soft clips within the current segment, sorted by count descending.
    struct SortSclip { int position; Sclip* sc; int count; };
    auto fillAndSort = [&](std::map<int, Sclip>& clips) {
        std::vector<SortSclip> tmp;
        // Java fills the list from the HashMap<Integer,Sclip> entry set, so equal counts keep hash order.
        std::vector<int> keys; keys.reserve(clips.size());
        for (auto& kv : clips) keys.push_back(kv.first);
        for (int pos : javaSclipOrder(clips)) {
            Sclip& sc = clips[pos];
            if (sc.used) continue;
            if (pos < region.start || pos > region.end) continue;
            tmp.push_back({pos, &sc, sc.varsCount});
        }
        std::stable_sort(tmp.begin(), tmp.end(),
                         [](const SortSclip& a, const SortSclip& b) { return a.count > b.count; });
        return tmp;
    };
    auto& refseq = ref;   // reference.referenceSequences accessor
    auto isHasAndEq = [&](char c, int pos) { return refseq.has(pos) && refseq.at(pos) == c; };

    // 5' soft clips
    for (auto& t5 : fillAndSort(vd.softClips5End)) {
        int p5 = t5.position;
        Sclip& sc5v = *t5.sc;
        int cnt5 = t5.count;
        if (cnt5 < cfg.minReads) break;
        if (sc5v.used) continue;
        // StructuralVariantsProcessor.findsv l.705: skip a soft clip already claimed (used) by the
        // dominant discordant SV cluster at this position (its SOFTP2SV[p5][0]).
        if (auto it = vd.SOFTP2SV.find(p5); it != vd.SOFTP2SV.end() && !it->second.empty() && it->second[0]->used) continue;
        std::string seq = findconseq(sc5v);
        if (seq.empty() || (int)seq.size() < Reference::SEED_2) continue;
        if (VERBOSE) vlog("  Finding SV 5': ", seq, " ", p5, " cnt: ", cnt5, "\n");   // StructuralVariantsProcessor.java:719
        Match match = findMatch(seq, ref, p5, -1, Reference::SEED_1, 3);
        int bp = match.bp;
        std::string EXTRA = match.extra;
        if (bp != 0) {
            if (bp < p5) {   // candidate deletion (Java findsv 5', l.719-765); the else (DUP) branch is empty in Java
                PairsData pd = checkPairs(region.chr, bp, p5, {&vd.svfdel, &vd.svrdel}, maxReadLength);
                if (pd.pairs == 0) continue;
                p5--; bp++;
                int dellen = p5 - bp + 1;
                Variation& vref = getVariation(NIV, bp, "-" + std::to_string(dellen));
                vref.varsCount = 0;
                SVInfo& sv = vd.svInfoAt[bp];
                sv.type = "DEL"; sv.pairs += pd.pairs; sv.splits += cnt5; sv.clusters += 1;
                if (!vd.refCoverage.count(bp)) vd.refCoverage[bp] = pd.pairs + sc5v.varsCount;
                if (vd.refCoverage.count(p5 + 1) && vd.refCoverage[bp] < vd.refCoverage[p5 + 1]) vd.refCoverage[bp] = vd.refCoverage[p5 + 1];
                adjCnt(vref, sc5v);
                Variation tmp = pairsVariation(pd);
                adjCnt(vref, tmp);
                if (VERBOSE) vlog("    Finding candidate deletion 5'\n");   // java:769
            }
            continue;
        }
        // candidate inversion
        Match matchRev = findMatchRev(seq, ref, p5, -1);
        bp = matchRev.bp; EXTRA = matchRev.extra;
        if (bp == 0) continue;
        if (!(std::abs(bp - p5) > Config::SVFLANK)) continue;
        if (bp <= p5) { int temp = bp; bp = p5; p5 = temp; }
        bp--;
        while (refseq.has(bp + 1) && isHasAndEq(complementBase(refseq.at(bp + 1)), p5 - 1)) {
            p5--; if (p5 != 0) bp++;
        }
        std::string ins5 = reverseComplement(joinRef(ref, bp - Config::SVFLANK + 1, bp));
        std::string ins3 = reverseComplement(joinRef(ref, p5, p5 + Config::SVFLANK - 1));
        int mid = bp - p5 - (int)ins5.size() - (int)ins3.size() + 1;
        std::string vn = "-" + std::to_string(bp - p5 + 1) + "^" + ins5 + "<inv" + std::to_string(mid) + ">" + ins3 + EXTRA;
        if (mid <= 0) {
            std::string tins = reverseComplement(joinRef(ref, p5, bp));
            vn = "-" + std::to_string(bp - p5 + 1) + "^" + tins + EXTRA;
        }
        Variation& vref = getVariation(NIV, p5, vn);
        SVInfo& sv = vd.svInfoAt[p5];
        sv.type = "INV"; sv.splits += cnt5;
        adjCnt(vref, sc5v);
        vd.refCoverage[p5] += cnt5;
        if (vd.refCoverage.count(bp) && vd.refCoverage[p5] < vd.refCoverage[bp]) vd.refCoverage[p5] = vd.refCoverage[bp];
        if (VERBOSE) vlog("    Found INV: ", p5, " ", vn, " Cnt:", cnt5, "\n");   // java:822
    }

    // 3' soft clips
    for (auto& t3 : fillAndSort(vd.softClips3End)) {
        int p3 = t3.position;
        Sclip& sc3v = *t3.sc;
        int cnt3 = t3.count;
        if (cnt3 < cfg.minReads) break;
        if (sc3v.used) continue;
        // StructuralVariantsProcessor.findsv l.835: skip a soft clip already claimed by its SV cluster.
        if (auto it = vd.SOFTP2SV.find(p3); it != vd.SOFTP2SV.end() && !it->second.empty() && it->second[0]->used) continue;
        std::string seq = findconseq(sc3v);
        if (seq.empty() || (int)seq.size() < Reference::SEED_2) continue;
        if (VERBOSE) vlog("  Finding SV 3': ", seq, " ", p3, " cnt: ", cnt3, "\n");   // java:849
        Match match = findMatch(seq, ref, p3, 1, Reference::SEED_1, 3);
        int bp = match.bp;
        std::string EXTRA = match.extra;
        if (bp != 0) {
            if (bp > p3) {   // candidate deletion (Java findsv 3', l.845-905)
                PairsData pd = checkPairs(region.chr, p3, bp, {&vd.svfdel, &vd.svrdel}, maxReadLength);
                if (pd.pairs == 0) continue;
                int dellen = bp - p3;
                bp--;
                while (refseq.has(bp) && refseq.has(p3 - 1) && refseq.at(bp) == refseq.at(p3 - 1)) {
                    bp--; if (bp != 0) p3--;
                }
                Variation& vref = getVariation(NIV, p3, "-" + std::to_string(dellen));
                vref.varsCount = 0;
                SVInfo& sv = vd.svInfoAt[p3];
                sv.type = "DEL"; sv.pairs += pd.pairs; sv.splits += cnt3; sv.clusters += 1;
                if (!vd.refCoverage.count(p3)) vd.refCoverage[p3] = pd.pairs + sc3v.varsCount;
                if (vd.refCoverage.count(bp) && vd.refCoverage[bp] < vd.refCoverage[p3]) vd.refCoverage[bp] = vd.refCoverage[p3];
                adjCnt(vref, sc3v);
                Variation tmp = pairsVariation(pd);
                adjCnt(vref, tmp);
                if (VERBOSE) vlog("    Finding candidate deletion 3'\n");   // java:905
            }
            continue;
        }
        // candidate inversion
        Match matchRev = findMatchRev(seq, ref, p3, 1);
        bp = matchRev.bp; EXTRA = matchRev.extra;
        if (bp == 0) continue;
        if (std::abs(bp - p3) <= Config::SVFLANK) continue;
        if (bp < p3) { int tmp = bp; bp = p3; p3 = tmp; p3++; bp--; }
        while (refseq.has(bp + 1) && isHasAndEq(complementBase(refseq.at(bp + 1)), p3 - 1)) {
            p3--; if (p3 != 0) bp++;
        }
        std::string ins5 = reverseComplement(joinRef(ref, bp - Config::SVFLANK + 1, bp));
        std::string ins3 = reverseComplement(joinRef(ref, p3, p3 + Config::SVFLANK - 1));
        int mid = bp - p3 - 2 * Config::SVFLANK + 1;
        std::string vn = "-" + std::to_string(bp - p3 + 1) + "^" + EXTRA + ins5 + "<inv" + std::to_string(mid) + ">" + ins3;
        if (mid <= 0) {
            std::string tins = reverseComplement(joinRef(ref, p3, bp));
            vn = "-" + std::to_string(bp - p3 + 1) + "^" + EXTRA + tins;
        }
        Variation& vref = getVariation(NIV, p3, vn);
        SVInfo& sv = vd.svInfoAt[p3];
        sv.type = "INV"; sv.splits += cnt3;
        adjCnt(vref, sc3v);
        vd.refCoverage[p3] += cnt3;
        if (vd.refCoverage.count(bp) && vd.refCoverage[p3] < vd.refCoverage[bp]) vd.refCoverage[p3] = vd.refCoverage[bp];
        if (VERBOSE) vlog("    Found INV: ", p3, " BP: ", bp, " Cov: ", refCovStr(vd, p3), " ", refCovStr(vd, bp), " ", vn, " EXTRA: ", EXTRA, " Cnt: ", cnt3, "\n");   // java:961
    }
}

} // namespace vardict
