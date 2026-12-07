#pragma once
// Faithful port of com.astrazeneca.vardict.Utils (the Perl-compat string layer) + numeric rounding.
#include <string>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <regex>
#include <vector>
#include <atomic>
#include <cstdint>

namespace vardict {

// java.util.Random (48-bit LCG), shared by all threads with a lock-free CAS exactly like the JDK, as
// RecordPreprocessor.RND is. Used for -Z downsampling.
class JavaRandom {
public:
    void seed(int64_t s) { seed_.store((s ^ 0x5DEECE66DLL) & MASK, std::memory_order_relaxed); }
    int next(int bits) {
        int64_t oldS = seed_.load(std::memory_order_relaxed), nextS;
        do { nextS = (oldS * 0x5DEECE66DLL + 0xBLL) & MASK; }
        while (!seed_.compare_exchange_weak(oldS, nextS, std::memory_order_relaxed));
        return (int)(nextS >> (48 - bits));
    }
    double nextDouble() { return (double)(((int64_t)next(26) << 27) + next(27)) * (1.0 / (double)(1LL << 53)); }
private:
    static constexpr int64_t MASK = (1LL << 48) - 1;
    std::atomic<int64_t> seed_{0};
};
inline JavaRandom& downsampleRng() { static JavaRandom r; return r; }
// Report an unrecoverable condition (where VarDictJava would die with an exception) and exit; safe from
// worker threads, where a throw would reach std::terminate.
[[noreturn]] inline void fatalError(const std::string& msg) {
    std::fprintf(stderr, "vardictcpp: error: %s\n", msg.c_str());
    std::fflush(stderr);
    std::_Exit(1);
}


// String.split(regex): trailing empty strings dropped; a leading empty field is kept (a zero-width match at
// the start never produces one). The default "\t" and other plain single characters skip the regex engine.
inline std::vector<std::string> splitRegex(const std::string& line, const std::string& delim) {
    std::vector<std::string> f;
    if (delim.size() == 1 && std::string(".$|()[{^?*+\\").find(delim[0]) == std::string::npos) {
        size_t b = 0;
        for (;;) { size_t e = line.find(delim[0], b); if (e == std::string::npos) { f.push_back(line.substr(b)); break; }
                   f.push_back(line.substr(b, e - b)); b = e + 1; }
    } else if (delim == "\\t") {
        return splitRegex(line, "\t");
    } else {
        std::regex rx(delim);
        std::sregex_token_iterator it(line.begin(), line.end(), rx, -1), end;
        for (; it != end; ++it) f.push_back(it->str());
    }
    while (!f.empty() && f.back().empty()) f.pop_back();
    return f;
}

// substr(string, idx): Perl-style; negative idx counts from the right end.
inline std::string substr(const std::string& s, int idx) {
    if (idx >= 0) return s.substr(std::min((int)s.size(), idx));
    return s.substr(std::max(0, (int)s.size() + idx));
}

// substr(string, begin, len): negative begin counts from right; len<0 means "up to len from the end".
inline std::string substr(const std::string& s, int begin, int len) {
    int n = (int)s.size();
    if (begin < 0) begin = n + begin;
    if (begin < 0) begin = 0;
    if (begin > n) begin = n;
    if (len > 0) {
        int end = std::min(begin + len, n);
        return s.substr(begin, end - begin);
    } else if (len == 0) {
        return "";
    } else {
        int end = n + len;
        if (end < begin) return "";
        return s.substr(begin, end - begin);
    }
}

// charAt with negative-index support; returns (char)-1 (0xFF) when out of range, like Utils.charAt.
inline char charAt(const std::string& s, int index) {
    if (index < 0) {
        int i = (int)s.size() + index;
        if (i < 0) return (char)-1;
        return s[i];
    }
    if (index >= (int)s.size()) return (char)-1;
    return s[index];
}

inline std::string reverseStr(std::string s) { std::reverse(s.begin(), s.end()); return s; }

inline char complementBase(char c) {
    switch (c) {
        case 'A': return 'T'; case 'T': return 'A'; case 'C': return 'G'; case 'G': return 'C';
        case 'a': return 't'; case 't': return 'a'; case 'c': return 'g'; case 'g': return 'c';
        case 'N': return 'N'; default: return c;
    }
}
inline std::string complementStr(std::string s) { for (auto& c : s) c = complementBase(c); return s; }
inline std::string reverseComplement(std::string s) { return complementStr(reverseStr(std::move(s))); }

// roundHalfEven(pattern, value): mimic Java DecimalFormat(pattern).format then parse back to double.
// `pattern` like "0.0000" -> 4 fractional digits, HALF_EVEN (banker's) rounding.
inline double roundHalfEven(const std::string& pattern, double value) {
    int decimals = 0;
    auto dot = pattern.find('.');
    if (dot != std::string::npos) decimals = (int)(pattern.size() - dot - 1);
    // Round the EXACT double value (as Java's DecimalFormat/BigDecimal does), not value*scale.
    // Multiplying by 10^decimals can snap a value that is only epsilon away from a .5 boundary
    // (e.g. 99.0/220.0 == 0.45000000000000001) exactly onto x.5, turning a clean round-up into a
    // false banker's-rounding tie (-> 0.4). glibc printf performs correct round-half-to-even on the
    // exact stored double, matching Java, so format-then-parse reproduces DecimalFormat's result.
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*f", decimals, value);
    return std::strtod(buf, nullptr);
}

// getRoundedValueToPrint: integer -> "0" pattern; else pattern with trailing zeros stripped.
std::string getRoundedValueToPrint(const std::string& pattern, double value);

// Format a value the way SimpleOutputVariant does: "0" when exactly zero, else fixed precision.
inline std::string fmtOrZero(double v, int decimals) {
    if (v == 0) return "0";
    char buf[64];
    char pat[16];
    std::snprintf(pat, sizeof(pat), "%%.%df", decimals);
    std::snprintf(buf, sizeof(buf), pat, v);
    return buf;
}

} // namespace vardict
