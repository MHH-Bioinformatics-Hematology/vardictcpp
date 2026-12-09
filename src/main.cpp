#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <algorithm>
#include <map>
#include <atomic>
#include <thread>
#include <mutex>
#include <condition_variable>
#include <getopt.h>
#include <stdexcept>
#include <set>
#include <memory>
#include <regex>

#include "config.hpp"
#include "var2vcf.hpp"
#include "region.hpp"
#include "reference.hpp"
#include "simd.hpp"
#include "util.hpp"

#ifndef VARDICTCPP_VERSION
#define VARDICTCPP_VERSION "5"
#endif
#include <chrono>
#include "verbose.hpp"
#include "cigar_parser.hpp"
#include "realigner.hpp"
#include "tovars.hpp"
#include "printer.hpp"
#include "somatic.hpp"
#include "amplicon.hpp"

using namespace vardict;

static void usage() {
    std::fprintf(stderr,
      "vardictcpp - C++ port of VarDict (single-sample simple/pileup calling)\n"
      "Accepts VarDict's option syntax as commons-cli 1.2 does: -th 8, -VS STRICT, long aliases such as\n"
      "--nosv; values are separate tokens (-f0.001 is rejected, as in VarDictJava 1.8.3).\n"
      "Usage: vardictcpp -G ref.fa -b in.bam [-N sample] [-R chr:s-e | BED] [options]\n"
      "  -N optional: derived from the BAM name as VarDictJava does (-n regex supported).\n"
      "  Acted on: -G -b -N -n -R -c -S -E -g -x -d -z -k -f -r -B -q -Q -O -P -o -m -X -I -L -M -T -K -Y\n"
      "            -w -W -A -F -p -t -h -i -J -j -D -DP -3 -u -UN -U/--nosv --deldupvar -V -a -chimeric -C -Z -y/--verbose\n"
      "            -fisher -mfreq -nmfreq --chunk -th/--threads\n"
      "  Accepted but without effect: -v -VS -s -e\n"
      "  (-T is applied in the matching loop only; a few insertion rows still differ from Java.)\n"
      "  Somatic (paired) mode: -b 'tumor|normal' -N 'tumor|normal' (55-column output)\n"
      "  Amplicon (multiplex) mode: -a EDGE:FRACTION with an 8-column amplicon BED (38-column output)\n"
      "  --seed INT   vardictcpp extension: seed for -Z downsampling (java.util.Random); makes -Z reproducible at -th 1\n"
      "               (without it the seed is the current time in ms, as in VarDictJava)\n"
      "  --chunk INT  split regions longer than INT bp into windows (bounds memory)\n"
      "  --vcf        write VCF directly (port of var2vcf_valid.pl / var2vcf_paired.pl)\n"
      "  --noend      VCF: no END info tag (var2vcf -E)\n"
      "  --vcfpass    VCF: only PASS variants (var2vcf -S)\n"
      "  --vcfall     VCF: every variant at a position, not only the one with the highest allele\n"
      "               frequency (var2vcf -A)\n");
}

// Parse an integer option/field value, rejecting anything that is not a whole number so a typo turns
// into a clear message instead of a silent 0 (std::atoi) or an uncaught std::invalid_argument crash.
// `what` is woven into the error, e.g. "option -f" or "BED line 12 start".
static long parseIntOr(const std::string& v, const std::string& what) {
    try {
        size_t pos = 0;
        long r = std::stol(v, &pos);
        if (pos != v.size()) throw std::invalid_argument(v);
        return r;
    } catch (const std::exception&) {
        throw std::runtime_error(what + " expects an integer, got '" + v + "'");
    }
}

static double parseDoubleOr(const std::string& v, const std::string& what) {
    try {
        size_t pos = 0;
        double r = std::stod(v, &pos);
        if (pos != v.size()) throw std::invalid_argument(v);
        return r;
    } catch (const std::exception&) {
        throw std::runtime_error(what + " expects a number, got '" + v + "'");
    }
}

// RegionBuilder.correctChromosome (RegionBuilder.java:211): resolve a requested contig name against the
// FIRST BAM's header only. If the name is absent, strip a leading "chr", else prepend "chr". The result
// is the name used for the reference fetch, the BAM query and the printed Chr column.
static std::string correctChromosome(const BamReader& bam, const std::string& chr) {
    if (bam.hasContig(chr)) return chr;
    if (chr.rfind("chr", 0) == 0) return chr.substr(3);
    return "chr" + chr;
}

static std::vector<Region> loadBed(const Config& c, const BamReader& bamHdr) {
    std::vector<Region> regs;
    std::ifstream in(c.bed);
    if (!in) throw std::runtime_error("cannot open BED file '" + c.bed + "'");
    const int need = std::max({c.colChr, c.colStart, c.colEnd, c.colGene});
    std::string line;
    long lineno = 0;
    while (std::getline(in, line)) {
        ++lineno;
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty() || line[0] == '#') continue;
        if (line.rfind("track", 0) == 0 || line.rfind("browser", 0) == 0) continue;
        std::vector<std::string> f = splitRegex(line, c.delimiter);
        const std::string where = "BED '" + c.bed + "' line " + std::to_string(lineno);
        if ((int)f.size() < need) {
            throw std::runtime_error(where + ": found " + std::to_string(f.size()) +
                " column(s) but -c/-S/-E/-g need at least " + std::to_string(need) +
                " (the file must be tab-separated; supply a gene/name column or adjust -g)");
        }
        Region r;
        r.chr = f[c.colChr - 1];
        r.chr = correctChromosome(bamHdr, r.chr);   // RegionBuilder.java:64
        if (r.chr.empty()) throw std::runtime_error(where + ": empty chromosome name in column " + std::to_string(c.colChr));
        int s = (int)parseIntOr(f[c.colStart - 1], where + " start (column " + std::to_string(c.colStart) + ")");
        int e = (int)parseIntOr(f[c.colEnd - 1], where + " end (column " + std::to_string(c.colEnd) + ")");
        if (s > e) throw std::runtime_error(where + ": start " + std::to_string(s) + " is greater than end " + std::to_string(e));
        if (c.zeroBased && s < e) s += 1; // BED half-open -> 1-based
        r.start = s - c.numberNucleotideToExtend;
        r.end   = e + c.numberNucleotideToExtend;
        r.gene = (c.colGene - 1 < (int)f.size()) ? f[c.colGene - 1] : r.chr;
        regs.push_back(r);
    }
    if (regs.empty()) throw std::runtime_error("no usable regions found in BED file '" + c.bed + "'");
    return regs;
}

// CmdParser.buildOptions + commons-cli 1.2 BasicParser. Every name (short or long, with 1 or 2 leading
// hyphens, exactly as Parser.processOption strips them) maps to a canonical short option name.
// arg: 0 = flag, 1 = required argument, 2 = optional argument (Option.hasOptionalArg(s)(1): -z, -k, -th).
// Number-typed options are converted lazily by the accessors below, as CmdParser does with
// getParsedOptionValue, so a malformed number is an error exactly where Java raises ParseException.
struct OptDef { const char* canon; int arg; };
static const std::map<std::string, OptDef> VARDICT_OPTS = {
    // flags
    {"H",{"H",0}},{"?",{"H",0}},{"h",{"h",0}},{"header",{"h",0}},{"v",{"v",0}},{"i",{"i",0}},{"splice",{"i",0}},
    {"p",{"p",0}},{"C",{"C",0}},{"D",{"D",0}},{"debug",{"D",0}},{"t",{"t",0}},{"dedup",{"t",0}},{"3",{"3",0}},
    {"K",{"K",0}},{"u",{"u",0}},{"UN",{"UN",0}},{"chimeric",{"chimeric",0}},{"deldupvar",{"deldupvar",0}},
    {"fisher",{"fisher",0}},{"U",{"U",0}},{"nosv",{"U",0}},{"y",{"y",0}},{"verbose",{"y",0}},
    // optional argument
    {"z",{"z",2}},{"k",{"k",2}},{"th",{"th",2}},
    // required argument
    {"F",{"F",1}},{"a",{"a",1}},{"amplicon",{"a",1}},{"c",{"c",1}},{"G",{"G",1}},{"R",{"R",1}},{"d",{"d",1}},
    {"n",{"n",1}},{"N",{"N",1}},{"b",{"b",1}},{"S",{"S",1}},{"E",{"E",1}},{"s",{"s",1}},{"e",{"e",1}},
    {"g",{"g",1}},{"x",{"x",1}},{"f",{"f",1}},{"r",{"r",1}},{"B",{"B",1}},{"Q",{"Q",1}},{"q",{"q",1}},
    {"m",{"m",1}},{"T",{"T",1}},{"trim",{"T",1}},{"X",{"X",1}},{"P",{"P",1}},{"Z",{"Z",1}},
    {"downsample",{"Z",1}},{"o",{"o",1}},{"O",{"O",1}},{"V",{"V",1}},{"I",{"I",1}},{"M",{"M",1}},
    {"VS",{"VS",1}},{"DP",{"DP",1}},{"default-printer",{"DP",1}},{"A",{"A",1}},{"W",{"W",1}},
    {"insert-std",{"W",1}},{"w",{"w",1}},{"insert-size",{"w",1}},{"L",{"L",1}},{"Y",{"Y",1}},
    {"ref-extension",{"Y",1}},{"adaptor",{"adaptor",1}},{"J",{"J",1}},{"crispr",{"J",1}},{"j",{"j",1}},
    {"mfreq",{"mfreq",1}},{"nmfreq",{"nmfreq",1}},{"chunk",{"chunk",1}},
    // vardictcpp extensions (not VarDictJava options)
    {"threads",{"threads",1}},{"seed",{"seed",1}},
    {"vcf",{"vcf",0}},{"noend",{"noend",0}},{"vcfpass",{"vcfpass",0}},{"vcfall",{"vcfall",0}},
};

// Option.hasOption strips up to two leading hyphens (Util.stripLeadingHyphens).
static std::string stripHyphens(const std::string& a) {
    if (a.compare(0, 2, "--") == 0) return a.substr(2);
    if (!a.empty() && a[0] == '-') return a.substr(1);
    return a;
}

// TypeHandler.createNumber: a '.' means Double.valueOf, anything else Long.valueOf (so "1e-3" and "0x10"
// are rejected, as is any trailing text). Number.intValue() truncates a double toward zero.
static double parseNumber(const std::string& v, const std::string& what) {
    try {
        size_t pos = 0;
        double r;
        if (v.find('.') != std::string::npos) r = std::stod(v, &pos);
        else r = (double)std::stoll(v, &pos, 10);
        if (pos != v.size() || v.find_first_of("xXeEpP") != std::string::npos) throw std::invalid_argument(v);
        return r;
    } catch (const std::exception&) {
        throw std::runtime_error(what + " expects a number, got '" + v + "'");
    }
}

static std::string cpuThreadsDefault() {
    unsigned n = std::thread::hardware_concurrency();
    return std::to_string(n ? n : 1);
}

// Iteration order of a java.util.HashMap<String,?> filled with `keys` (distinct, in insertion order):
// ascending bucket index ((h ^ h>>>16) & (cap-1)), insertion order within a bucket (resize keeps it).
static std::vector<std::string> javaHashMapOrder(const std::vector<std::string>& keys) {
    size_t cap = 16;
    while (keys.size() > cap * 3 / 4) cap *= 2;
    std::vector<std::pair<size_t, size_t>> idx;  // (bucket, insertion index)
    for (size_t i = 0; i < keys.size(); ++i) {
        uint32_t h = 0;
        for (unsigned char ch : keys[i]) h = 31 * h + ch;
        h ^= h >> 16;
        idx.emplace_back(h & (cap - 1), i);
    }
    std::sort(idx.begin(), idx.end());
    std::vector<std::string> out;
    for (auto& p : idx) out.push_back(keys[p.second]);
    return out;
}

static int run(int argc, char** argv) {
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--version" || a == "-version") {
            std::printf("vardictcpp %s (SIMD backend: %s)\n", VARDICTCPP_VERSION, simd::backend());
            return 0;
        }
    }
    Config c;
    std::map<std::string, std::string> opt;   // canonical option name -> value (first occurrence wins, as getOptionValue)
    std::vector<std::string> positional;
    std::map<std::string, bool> optArgGiven;  // optional-argument options: was a value supplied?

    // commons-cli 1.2 Parser.parse over BasicParser tokens: "--" ends options, "-" and non-hyphen tokens are
    // arguments, any other hyphen token must be a known option (UnrecognizedOptionException otherwise).
    // Parser.processArgs: an option argument is the next token unless that token is itself a known option.
    auto isKnown = [&](const std::string& tok) { return VARDICT_OPTS.count(stripHyphens(tok)) != 0; };
    bool eatRest = false;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (eatRest) { positional.push_back(a); continue; }
        if (a == "--") { eatRest = true; continue; }
        if (a == "-" || a.empty() || a[0] != '-') { positional.push_back(a); continue; }
        std::string name = stripHyphens(a);
        std::string inlineVal;
        bool hasInline = false;
        auto it = VARDICT_OPTS.find(name);
        if (it == VARDICT_OPTS.end()) {   // vardictcpp also takes --opt=value for long names
            auto eq = name.find('=');
            if (eq != std::string::npos && a.compare(0, 2, "--") == 0) {
                auto it2 = VARDICT_OPTS.find(name.substr(0, eq));
                if (it2 != VARDICT_OPTS.end() && it2->second.arg) {
                    inlineVal = name.substr(eq + 1); hasInline = true; name = name.substr(0, eq); it = it2;
                }
            }
        }
        if (it == VARDICT_OPTS.end()) {
            std::fprintf(stderr, "vardictcpp: unrecognized option: %s\n", a.c_str());
            usage(); return 1;
        }
        const std::string canon = it->second.canon;
        const int argKind = it->second.arg;
        std::string value;
        bool haveValue = false;
        if (argKind) {
            if (hasInline) { value = inlineVal; haveValue = true; }
            else if (i + 1 < argc && !(argv[i + 1][0] == '-' && isKnown(argv[i + 1]))) { value = argv[++i]; haveValue = true; }
            else if (argKind == 1) { std::fprintf(stderr, "vardictcpp: option %s requires a value\n", a.c_str()); return 1; }
        }
        if (!opt.count(canon)) opt[canon] = haveValue ? value : std::string();
        if (argKind == 2) optArgGiven[canon] = haveValue;
    }
    auto has = [&](const char* k){ return opt.count(k) != 0; };
    auto val = [&](const char* k, const char* d){ auto it = opt.find(k); return it == opt.end() ? std::string(d) : it->second; };
    // CmdParser.getIntValue / getDoubleValue / getColumnValue: absent -> default, else the parsed Number.
    auto dval = [&](const char* k, double d){ auto it = opt.find(k); return it == opt.end() ? d : parseNumber(it->second, std::string("option -") + k); };
    auto ival = [&](const char* k, int d){ return (int)dval(k, (double)d); };

    // Amplicon (multiplex) mode: -a EDGE:FRACTION (GlobalReadOnlyScope.ampliconBasedCalling).
    if (has("a")) {
        c.amplicon = true;
        std::string a = opt["a"];
        auto colon = a.find(':');
        // Java: distanceToAmplicon = toInt(split[0]); overlapFraction = parseDouble(split[1]);
        // on NumberFormatException it falls back to 10 / 0.95.
        try {
            c.ampEdge = std::stoi(colon == std::string::npos ? a : a.substr(0, colon));
            c.ampFraction = std::stod(colon == std::string::npos ? std::string() : a.substr(colon + 1));
        } catch (...) { c.ampEdge = 10; c.ampFraction = 0.95; }
    }
    c.fisher = has("fisher");
    if (has("adaptor")) {   // CmdParser.java:166-168: comma-separated adaptor sequences
        std::vector<std::string> ad; std::string cur; std::string a = opt["adaptor"];
        for (char ch : a) { if (ch == ',') { ad.push_back(cur); cur.clear(); } else cur += ch; }
        if (!cur.empty()) ad.push_back(cur);   // Java String.split drops trailing empties
        setAdaptors(ad);
    }

    // CmdParser.setFastaFile: -G absent falls back to a site default path (unusable here), so it is an error.
    c.ref = val("G", "");
    const std::string bamRaw = val("b", "");   // Configuration.BamNames.bamRaw
    c.bam = bamRaw;
    // Somatic (paired) mode: -b "tumor|normal". BamNames splits on '|'.
    {
        auto pipe = c.bam.find('|');
        if (pipe != std::string::npos) {
            c.somatic = true;
            c.bam2 = c.bam.substr(pipe + 1);
            c.bam = c.bam.substr(0, pipe);
        }
    }
    c.region = val("R", "");
    c.colChr = ival("c", 1);
    c.colStart = ival("S", 2);
    c.colEnd = ival("E", 3);
    c.colGene = ival("g", 4);
    if (has("s")) ival("s", 0);   // -s/-e (segment columns) are validated like Java, not used by the port
    if (has("e")) ival("e", 0);
    c.freq = dval("f", 0.01);
    if (has("f")) c.freqText = val("f", "0.01");
    c.minReads = ival("r", 2);
    c.minBiasReads = ival("B", 2);
    c.goodq = dval("q", 22.5);
    c.mapqMin = dval("O", 0);
    c.readPosFilter = ival("P", 5);
    c.qratio = dval("o", 1.5);
    c.lofreq = dval("V", 0.05);
    c.vext = ival("X", 2);
    c.mismatch = ival("m", 8);
    c.indelsize = ival("I", 50);
    c.SVMINLEN = ival("L", 1000);
    c.INSSIZE = ival("w", 300);
    c.INSSTD = ival("W", 100);
    c.INSSTDAMT = ival("A", 4);
    c.monomerMsiFrequency = dval("mfreq", 0.25);
    c.nonMonomerMsiFrequency = dval("nmfreq", 0.1);
    c.numberNucleotideToExtend = ival("x", 0);
    // CmdParser: config.samfilter = cmd.getOptionValue("F", "0x504"), decoded by SamView with Integer.decode.
    if (has("F")) {
        const std::string& fs = opt["F"];
        char* endp = nullptr;
        long fv = std::strtol(fs.c_str(), &endp, 0);
        if (fs.empty() || *endp != '\0') throw std::runtime_error("option -F expects an integer (decimal, 0x hex or 0 octal), got '" + fs + "'");
        c.samFilterFlag = (int)fv;
        c.samFilterIsZeroStr = fs == "0";   // Java samfilter.equals("0") (RecordPreprocessor, CigarParser.java:319)
    }
    // CmdParser: -z/-k take an optional 0/1 (getIntValue default 1); zeroBased = (value == 1).
    if (has("z")) c.zeroBased = 1 == (optArgGiven["z"] ? ival("z", 1) : 1);
    c.performLocalRealignment = !has("k") || 1 == (optArgGiven["k"] ? ival("k", 1) : 1);
    c.doPileup = has("p");
    if (c.doPileup) { c.freq = -1; c.minReads = 0; }   // CmdParser.java:134-138
    c.outputSplicing = has("i");
    c.crisprCuttingSite = ival("J", 0);
    c.crisprFilteringBp = ival("j", 0);
    c.removeDuplicates = has("t");
    c.printHeader = has("h");
    c.chimeric = has("chimeric");
    c.disableSV = has("U");                   // -U / --nosv
    c.deleteDuplicateVariants = has("deldupvar");
    if (has("Z")) { c.downsample = true; c.downsampling = dval("Z", 0); }   // CmdParser.java:125
    {   // RecordPreprocessor.RND = new Random(System.currentTimeMillis()); --seed replaces the time seed
        long long sd = has("seed") ? (long long)parseIntOr(val("seed", "0"), "option --seed")
                                   : (long long)std::chrono::duration_cast<std::chrono::milliseconds>(
                                         std::chrono::system_clock::now().time_since_epoch()).count();
        downsampleRng().seed(sd);
    }
    verboseFlag() = c.y = has("y");              // -y / --verbose (Configuration.y)
    c.chromosomeNameIsNumber = has("C");      // RecordPreprocessor.getChrName
    c.debug = has("D");
    c.moveIndelsTo3 = has("3");
    c.uniqueModeAlignment = has("u");
    c.uniqueModeSecondInPair = has("UN");
    c.referenceExtension = ival("Y", 1200);
    c.trimBasesAfter = ival("T", 0);
    c.minMatch = has("M") ? ival("M", 0) : 0;
    c.includeNInTotalDepth = has("K");
    c.delimiter = val("d", "\t");
    // CmdParser.java:172-179: -DP picks the printer for variant rows; only "ERR" differs (System.err), any
    // other value falls back to OUT. The header is always printed on System.out (Mode.printHeader).
    c.printerErr = has("DP") && opt["DP"] == "ERR";
    if (has("Q")) { c.hasMappingQuality = true; c.mappingQuality = ival("Q", 0); }
    c.chunkSize = ival("chunk", 0);
    // --vcf: native var2vcf output (implies --fisher for the SBF/ODDRATIO columns). --noend / --vcfpass /
    // --vcfall mirror var2vcf's -E / -S / -A (which cannot reuse -E/-S/-A here, VarDict uses those letters).
    c.vcf = has("vcf");
    if (c.vcf) c.fisher = true;
    c.vcfNoEnd = has("noend");
    c.vcfPassOnly = has("vcfpass");
    c.vcfAll = has("vcfall");
    // CmdParser.readThreadsCount: -th without a value = available processors; threads = max(that, 1).
    if (has("threads")) c.threads = std::max(1, ival("threads", 1));
    else if (has("th")) c.threads = std::max(1, optArgGiven["th"] ? ival("th", 1) : std::stoi(cpuThreadsDefault()));
    else c.threads = 1;
    if (has("H")) { usage(); return 0; }

    // Sample names: VarDictLauncher.getSampleNames / getSampleNamesSomatic.
    {
        std::string regexp;
        bool haveRegexp = false;
        if (has("n")) {   // CmdParser: strip one leading and one trailing '/'
            regexp = opt["n"];
            if (!regexp.empty() && regexp[0] == '/') regexp.erase(0, 1);
            if (!regexp.empty() && regexp.back() == '/') regexp.pop_back();
            haveRegexp = true;   // Java: sampleNameRegexp != null (an empty one still counts for the somatic branch)
        }
        const bool haveN = has("N");
        auto firstGroup = [](const std::regex& rx, const std::string& text, std::string& out) {
            std::smatch m;
            if (std::regex_search(text, m, rx) && m.size() > 1) { out = m[1].str(); return true; }
            return false;
        };
        std::string sample, samplem;   // samplem: GlobalReadOnlyScope.samplem (never printed)
        bool haveSample = false;
        if (haveN) { sample = opt["N"]; haveSample = true; }
        else {
            // Patterns.SAMPLE_PATTERN / SAMPLE_PATTERN2 (the unescaped '.' there matches any character).
            static const std::regex SAMPLE_PATTERN(R"(([^\/\._]+).sorted[^\/]*.bam)");
            haveSample = (!haveRegexp || regexp.empty()) ? firstGroup(SAMPLE_PATTERN, bamRaw, sample)
                                                        : firstGroup(std::regex(regexp), bamRaw, sample);
        }
        if (!haveSample) {
            static const std::regex SAMPLE_PATTERN2(R"(([^\/]+)[_\.][^\/]*bam)");
            haveSample = firstGroup(SAMPLE_PATTERN2, bamRaw, sample);
        }
        if (!haveSample) sample = "null";   // Java prints the null String
        c.sampleOut = sample;
        if (c.somatic && !c.region.empty()) {   // only with -R (VarDictLauncher.initResources)
            if (haveRegexp) {
                std::regex rn(regexp);
                std::string g;
                if (firstGroup(rn, c.bam, g)) sample = g;
                if (firstGroup(rn, c.bam2, g)) samplem = g;
            } else if (haveN) {
                // String.split("\\|"): trailing empty strings are dropped
                std::vector<std::string> parts; std::string cur;
                for (char ch : opt["N"]) { if (ch == '|') { parts.push_back(cur); cur.clear(); } else cur += ch; }
                parts.push_back(cur);
                while (!parts.empty() && parts.back().empty()) parts.pop_back();
                if (parts.empty()) parts.push_back(std::string());
                sample = parts[0];
                samplem = parts.size() > 1 ? parts[1] : parts[0] + "_match";
            }
            c.sampleOut = sample;
        }
        // Names for the native paired VCF (var2vcf_paired.pl derives them from -N "tumor|normal" itself).
        c.sample = c.sampleOut;
        if (c.somatic && haveN) {
            auto npipe = opt["N"].find('|');
            if (npipe != std::string::npos) { c.sample2 = opt["N"].substr(npipe + 1); c.sample = opt["N"].substr(0, npipe); }
        }
    }

    if (!positional.empty()) c.bed = positional[0];
    if (c.ref.empty()) { std::fprintf(stderr, "vardictcpp: a reference FASTA is required (-G ref.fa)\n\n"); usage(); return 1; }
    if (c.bam.empty()) { std::fprintf(stderr, "vardictcpp: an input BAM is required (-b in.bam)\n\n"); usage(); return 1; }
    if (!c.region.empty() && !c.bed.empty())
        std::fprintf(stderr, "vardictcpp: warning: both a region (-R) and a BED were given; using -R and ignoring the BED\n");

    // Amplicon (multiplex) mode: process by segment, comparing calls across overlapping amplicons.
    if (c.amplicon) {
        if (c.bed.empty()) { std::fprintf(stderr, "vardictcpp: amplicon mode (-a) requires a BED file\n"); return 1; }
        std::ifstream bin(c.bed);
        if (!bin) { std::fprintf(stderr, "cannot open BED %s\n", c.bed.c_str()); return 1; }
        std::vector<std::string> raws; std::string line;
        while (std::getline(bin, line)) if (!line.empty() && line[0] != '#') raws.push_back(line);
        BamReader bam0(c.bam);
        auto segments = buildAmpRegions(raws, c, [&](const std::string& x){ return correctChromosome(bam0, x); });
        if (c.printHeader) printAmpliconHeader(stdout);
        Reference ref(c.ref);
        BamReader bam(c.bam);
        for (auto& seg : segments) {
            std::vector<std::map<int, AmpVars>> vars;
            for (auto& region : seg) {
                ref.load(region.chr, region.start, region.end, c.referenceExtension + c.numberNucleotideToExtend);
                VariationData vd;
                CigarParser(c, ref, bam).process(region, vd);
                adjustMNP(vd, ref, c, region);
                auto reload = [&](int ms, int me) {
                    Region rr; rr.chr = region.chr; rr.start = ms - 200; rr.end = me + 200; rr.gene = region.gene;
                    CigarParser(c, ref, bam).process(rr, vd, /*reloadMode=*/true);
                };
                if (c.performLocalRealignment) {   // VariationRealigner.java:87: -k 0 skips realignIndels()
                    realigndel(vd, ref, c, region, vd.maxReadLength, {&bam});
                    realignins(vd, ref, c, region, vd.maxReadLength);
                    realignlgdel(vd, ref, c, region, vd.maxReadLength, reload, {&bam});
                    realignlgins30(vd, ref, c, region, vd.maxReadLength, {&bam});
                    realignlgins(vd, ref, c, region, vd.maxReadLength, reload, {&bam});
                }
                adjSNV(vd, ref);
                vars.push_back(buildAmpVars(c, region, vd, ref));
            }
            std::string buf;
            appendAmpliconSegment(buf, c, seg, vars);
            std::fputs(buf.c_str(), c.printerErr ? stderr : stdout);
        }
        return 0;
    }

    // Build regions.
    std::vector<Region> regions;
    if (!c.region.empty()) {
        // Expect chr:start-end (commas allowed, e.g. chr7:55,019,017-55,211,628). A bare "chr7" or any
        // other shape is a common mistake, so report it clearly instead of crashing in the parser.
        auto colon = c.region.find(':');
        auto dash = (colon == std::string::npos) ? std::string::npos : c.region.find('-', colon + 1);
        if (colon == std::string::npos || dash == std::string::npos || colon == 0)
            throw std::runtime_error("invalid region '" + c.region +
                "' for -R; expected chr:start-end, e.g. chr7:1-159138663");
        Region r;
        { BamReader bam0(c.bam); r.chr = correctChromosome(bam0, c.region.substr(0, colon)); }  // RegionBuilder.java:188
        std::string ss = c.region.substr(colon + 1, dash - colon - 1);
        std::string es = c.region.substr(dash + 1);
        ss.erase(std::remove(ss.begin(), ss.end(), ','), ss.end());
        es.erase(std::remove(es.begin(), es.end(), ','), es.end());
        int s = (int)parseIntOr(ss, "region start in -R '" + c.region + "'");
        int e = (int)parseIntOr(es, "region end in -R '" + c.region + "'");
        if (s > e) throw std::runtime_error("region start " + std::to_string(s) +
            " is greater than end " + std::to_string(e) + " in -R '" + c.region + "'");
        r.start = s - c.numberNucleotideToExtend;
        r.end   = e + c.numberNucleotideToExtend;
        r.gene = r.chr;
        regions.push_back(r);
    } else if (!c.bed.empty()) {
        // VarDict only auto-zero-bases the 4-column *custom* format, which applies when -c is NOT set.
        // When -c/-S/-E/-g are given the BED is treated 1-based unless -z is passed explicitly.
        { BamReader bam0(c.bam); regions = loadBed(c, bam0); }
    } else {
        std::fprintf(stderr, "vardictcpp: no target given; pass a region (-R chr:start-end) or a BED file\n\n");
        usage();
        return 1;
    }
    regions = splitLongRegions(regions, c.chunkSize);

    // Preflight: open the reference and BAM once (surfacing missing-file / missing-index errors up
    // front with a clear message) and check that the requested chromosomes actually exist in both.
    // Mismatched naming (e.g. "chr7" vs "7") is the usual reason a run silently produces no calls.
    {
        Reference refChk(c.ref);
        BamReader bamChk(c.bam);
        std::set<std::string> chrs;
        for (const auto& r : regions) chrs.insert(r.chr);
        size_t missingRef = 0;
        for (const auto& chr : chrs) {
            bool inRef = refChk.hasContig(chr);
            bool inBam = bamChk.hasContig(chr);
            if (!inRef) {
                ++missingRef;
                std::fprintf(stderr, "vardictcpp: warning: chromosome '%s' is not in the reference '%s'; it will be skipped\n",
                             chr.c_str(), c.ref.c_str());
            } else if (!inBam) {
                std::fprintf(stderr, "vardictcpp: warning: chromosome '%s' is not in the BAM '%s'; no reads there\n",
                             chr.c_str(), c.bam.c_str());
            }
        }
        if (missingRef == chrs.size())
            throw std::runtime_error("none of the requested chromosomes were found in the reference '" + c.ref +
                "'; check that the chromosome naming matches (e.g. 'chr7' vs '7')");
    }

    if (c.outputSplicing && c.printHeader) std::fputs("Sample\tChr\tIntron\tIntron count\n", stdout);  // SplicingMode.printHeader
    else if (c.printHeader) { if (c.somatic) printSomaticHeader(stdout); else printHeader(stdout, c.crisprCuttingSite != 0); }

    // Process one region into a fresh output buffer. Each call uses its own Reference/CigarParser so
    // it is safe to run concurrently (htslib faidx/BAM handles are not shared across threads). vd is
    // released at the end of the call, so per-region memory never accumulates.
    // Run the full counting + realignment pipeline for one BAM over a region and return its per-position
    // variation data. VarDict loads reference with numberNucleotideToExtend + referenceExtension(1200)
    // padding; realignment flanks + the seed index for findMatch need this wider window.
    // initMaxRL seeds vd.maxReadLength before counting. In somatic mode SomaticMode seeds the NORMAL
    // (BAM2) pipeline with the TUMOR's final maxReadLength (SomaticMode.java:118), so the normal's
    // realignment/softclip window (2*maxReadLength) matches the tumor's read length, not its own. The
    // tumor (BAM1) and all simple-mode runs seed 0 (SomaticMode.java:107).
    // VariationRealigner.process + StructuralVariantsProcessor.process on one VariationData (shared by the
    // single-BAM pipeline and the combineAnalysis merged pipeline), with the -y banners.
    auto realignAndFindSVs = [&](VariationData& vd, Reference& ref, const Region& region,
                                 const std::vector<BamReader*>& bams, const SVReloadFn& reload) {
        if (VERBOSE) vlog("TIME: Start realign: ", jnow(), "\n");   // VariationRealigner.java:83
        if (c.performLocalRealignment) {   // VariationRealigner.java:87: -k 0 skips realignIndels()
            if (VERBOSE) vlog("Start Realigndel\n");
            realigndel(vd, ref, c, region, vd.maxReadLength, bams);
            if (VERBOSE) vlog("Start Realignins\n");
            realignins(vd, ref, c, region, vd.maxReadLength);
            if (VERBOSE) vlog("Start Realignlgdel\n");
            realignlgdel(vd, ref, c, region, vd.maxReadLength, reload, bams);
            if (VERBOSE) vlog("Start Realignlgins30\n");
            realignlgins30(vd, ref, c, region, vd.maxReadLength, bams);
            if (VERBOSE) vlog("Start Realignlgins\n");
            realignlgins(vd, ref, c, region, vd.maxReadLength, reload, bams);
        }
        // StructuralVariantsProcessor.findAllSVs (java:107-135) with its -y banners, in Java order.
        if (!c.disableSV) {
            if (VERBOSE) vlog("Start Structural Variants: DEL\n\n");
            findDEL(vd, ref, c, region, vd.maxReadLength, reload);
            if (VERBOSE) vlog("Start Structural Variants: INV\n\n");
            findINV(vd, ref, c, region, vd.maxReadLength, reload, bams);
            if (VERBOSE) vlog("Start Structural Variants\n\n");
            findsv(vd, ref, c, region, vd.maxReadLength);
            if (VERBOSE) vlog("Start Structural Variants: DEL discordant pairs only\n\n");
            findDELdisc(vd, ref, c, region, vd.maxReadLength);
            if (VERBOSE) vlog("Start Structural Variants: INV discordant pairs only\n\n");
            findINVdisc(vd, ref, c, region, vd.maxReadLength);
            if (VERBOSE) vlog("Start Structural Variants: DUP discordant pairs only\n\n");
            findDUPdisc(vd, ref, c, region, vd.maxReadLength, reload);
        }
        adjSNV(vd, ref);
        if (VERBOSE) { outputClipping(vd, c); vlog("TIME: Finish realign:", jnow(), "\n"); }   // java:94-96
    };

    auto runPipeline = [&](Reference& ref, BamReader& b, const Region& region, int initMaxRL = 0, bool logRef = true) {
        if (VERBOSE && logRef) vlog("TIME: Getting REF: ", jnow(), "\n");   // ReferenceResource.java:90
        ref.load(region.chr, region.start, region.end, c.referenceExtension + c.numberNucleotideToExtend);
        if (VERBOSE && logRef) vlog("TIME: Got REF: ", jnow(), "\n");   // ReferenceResource.java:127
        VariationData vd;
        vd.maxReadLength = initMaxRL;
        CigarParser(c, ref, b).process(region, vd);
        // Realignment order mirrors VariationRealigner: filterAllSVStructures (collapse discordant-pair
        // SV clusters) runs first, then adjustMNP, then realigndel, realignins, realignlgdel, ...
        if (!c.disableSV) filterSVStructures(vd, vd.maxReadLength);
        adjustMNP(vd, ref, c, region);
        // reload(ms,me) re-reads coverage over [ms-200, me+200] into vd (reloadMode: no SV clusters).
        auto reload = [&](int ms, int me) {
            Region rr; rr.chr = region.chr; rr.start = ms - 200; rr.end = me + 200; rr.gene = region.gene;
            CigarParser(c, ref, b).process(rr, vd, /*reloadMode=*/true);
        };
        realignAndFindSVs(vd, ref, region, {&b}, reload);
        return vd;
    };

    // combineAnalysis merged pipeline: CigarParser runs over BOTH BAMs into ONE VariationData (they
    // accumulate), then the same realign/SV/adjSNV sequence as runPipeline. Mirrors SomaticMode.pipeline
    // invoked with bam = bam1:bam2 inside SomaticPostProcessModule.combineAnalysis.
    auto runMergedPipeline = [&](Reference& ref, BamReader& b1, BamReader& b2, const Region& region) {
        if (VERBOSE) vlog("TIME: Getting REF: ", jnow(), "\n");
        ref.load(region.chr, region.start, region.end, c.referenceExtension + c.numberNucleotideToExtend);
        if (VERBOSE) vlog("TIME: Got REF: ", jnow(), "\n");
        VariationData vd;
        const std::string mergedLabel = b1.path() + ":" + b2.path();   // Scope.bam of the merged pipeline
        CigarParser(c, ref, b1).label(mergedLabel).process(region, vd);
        CigarParser(c, ref, b2).label(mergedLabel).quiet().process(region, vd);
        if (!c.disableSV) filterSVStructures(vd, vd.maxReadLength);
        adjustMNP(vd, ref, c, region);
        auto reload = [&](int ms, int me) {
            Region rr; rr.chr = region.chr; rr.start = ms - 200; rr.end = me + 200; rr.gene = region.gene;
            CigarParser(c, ref, b1).label(mergedLabel).process(rr, vd, /*reloadMode=*/true);
            CigarParser(c, ref, b2).label(mergedLabel).quiet().process(rr, vd, /*reloadMode=*/true);
        };
        realignAndFindSVs(vd, ref, region, {&b1, &b2}, reload);
        return vd;
    };

    auto processRegion = [&](const Region& region, Reference& ref, BamReader& bam, BamReader* bam2) {
        std::string buf;
        if (c.outputSplicing) {
            // SplicingMode: only the CigarParser pass; print intron counts in Java HashMap order.
            if (VERBOSE) vlog("TIME: Getting REF: ", jnow(), "\n");
            ref.load(region.chr, region.start, region.end, 1200 + c.numberNucleotideToExtend);
            if (VERBOSE) vlog("TIME: Got REF: ", jnow(), "\n");
            VariationData vd;
            CigarParser(c, ref, bam).process(region, vd);
            for (const auto& key : javaHashMapOrder(vd.spliceOrder))
                buf += c.sample + "\t" + region.chr + "\t" + key + "\t" + std::to_string(vd.spliceCount[key]) + "\n";
            return buf;
        }
        if (c.somatic) {
            // SomaticMode: run the pipeline on the tumor (BAM1) and normal (BAM2) separately, then
            // SomaticPostProcessModule compares the two per-position candidate sets. pos1 is built while
            // the reference window is loaded for BAM1; BAM2's pipeline reloads the same window (identical
            // ref bases), so pos1/pos2 both see consistent reference context.
            VariationData vd1 = runPipeline(ref, bam, region);
            auto pos1 = callVariantsSomatic(c, region, vd1, ref);
            // BAM2 (normal) pipeline seeded with BAM1's maxReadLength (SomaticMode.java:118).
            VariationData vd2 = runPipeline(ref, *bam2, region, vd1.maxReadLength, false);
            auto pos2 = callVariantsSomatic(c, region, vd2, ref);
            int maxRL = std::max(vd1.maxReadLength, vd2.maxReadLength);
            // combineAnalysis callback: re-run the merged pipeline over a widened window and return the
            // variant at (position, desc). pos1/pos2 are already built, so reloading `ref` here is safe.
            CombineFn combine = [&, maxRL](int vstart, int vend, int position,
                                           const std::string& desc, Variant& outv) -> bool {
                Region r2; r2.chr = region.chr; r2.start = vstart - maxRL; r2.end = vend + maxRL; r2.gene = region.gene;
                VariationData vdm = runMergedPipeline(ref, bam, *bam2, r2);
                auto posm = callVariantsSomatic(c, r2, vdm, ref);
                for (const auto& sp : posm) {
                    if (sp.position != position) continue;
                    for (const auto& vv : sp.variants)
                        if (vv.descriptionString == desc) { outv = vv; return true; }
                }
                return false;
            };
            appendSomaticRegion(buf, c, region, pos1, pos2, combine);
        } else {
            VariationData vd = runPipeline(ref, bam, region);
            auto variants = callVariants(c, region, vd, ref);
            for (const auto& v : variants) appendVariant(buf, c, region, v);
        }
        return buf;
    };

    // --vcf buffers the full TSV (var2vcf reorders chromosomes); otherwise stream per region.
    std::string vcfBuf;
    auto sink = [&](const std::string& s){ if (c.vcf) vcfBuf += s; else std::fputs(s.c_str(), c.printerErr ? stderr : stdout); };
    const int nreg = (int)regions.size();
    int nthreads = std::max(1, std::min(c.threads, nreg));
    if (nthreads == 1) {
        Reference ref(c.ref);
        BamReader bam(c.bam);
        std::unique_ptr<BamReader> bam2;
        if (c.somatic) bam2.reset(new BamReader(c.bam2));
        for (const auto& region : regions) sink(processRegion(region, ref, bam, bam2.get()));
    } else {

    // Region-parallel with ordered streaming output (mirrors VarDictJava's AbstractParallelMode:
    // workers steal regions; a single consumer flushes buffers in region order so output is
    // deterministic and memory stays bounded to a small window of completed-but-unprinted regions).
    std::vector<std::string> results(nreg);
    std::vector<char> done(nreg, 0);
    std::atomic<int> nextWork{0};
    std::mutex m;
    std::condition_variable cv;
    int printed = 0;

    auto worker = [&]() {
        Reference ref(c.ref); // per-thread faidx handle
        BamReader bam(c.bam); // per-thread BAM file/index/header handle
        std::unique_ptr<BamReader> bam2;
        if (c.somatic) bam2.reset(new BamReader(c.bam2));
        int i;
        while ((i = nextWork.fetch_add(1)) < nreg) {
            std::string buf = processRegion(regions[i], ref, bam, bam2.get());
            std::lock_guard<std::mutex> lk(m);
            results[i] = std::move(buf);
            done[i] = 1;
            cv.notify_all();
        }
    };

    std::vector<std::thread> pool;
    for (int t = 0; t < nthreads; ++t) pool.emplace_back(worker);

    // Consumer: flush region buffers strictly in order as they complete.
    {
        std::unique_lock<std::mutex> lk(m);
        while (printed < nreg) {
            cv.wait(lk, [&]{ return done[printed]; });
            std::string out = std::move(results[printed]);
            results[printed].clear(); results[printed].shrink_to_fit();
            done[printed] = 0;
            ++printed;
            lk.unlock();
            sink(out);
            lk.lock();
        }
    }
    for (auto& t : pool) t.join();
    }  // end multi-threaded branch
    if (c.vcf) {
        std::string vcf = c.somatic ? var2vcfPaired(c, vcfBuf) : var2vcfSingle(c, vcfBuf);
        std::fputs(vcf.c_str(), stdout);
    }
    return 0;
}

int main(int argc, char** argv) {
    // Convert any error (bad option value, unreadable/unindexed BAM, missing reference, malformed BED
    // or region, ...) into a single clear "vardictcpp: <what>" line and a non-zero exit, instead of an
    // uncaught-exception "terminate called" abort that tells the user nothing.
    try {
        return run(argc, argv);
    } catch (const std::exception& e) {
        std::fprintf(stderr, "vardictcpp: %s\n", e.what());
        return 1;
    } catch (...) {
        std::fprintf(stderr, "vardictcpp: an unknown error occurred\n");
        return 1;
    }
}
