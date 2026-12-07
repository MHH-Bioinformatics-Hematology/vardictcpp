#pragma once
// -y / --verbose support: VarDictJava prints progress and diagnostics to STDERR when Configuration.y is
// set. Messages are built as one string and written with a single write(2), so concurrent threads never
// split a message (Java's System.err interleaves per call as well).
#include <string>
#include <chrono>
#include <ctime>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <unistd.h>
#include <sys/time.h>

namespace vardict {

inline bool& verboseFlag() { static bool v = false; return v; }
#define VERBOSE (::vardict::verboseFlag())

inline void vwrite(const std::string& s) {
    const char* p = s.data(); size_t n = s.size();
    while (n) { ssize_t w = ::write(2, p, n); if (w <= 0) break; p += w; n -= (size_t)w; }
}

// Double.toString (JDK 19+: shortest decimal that round-trips; sci notation outside [1e-3, 1e7)).
inline std::string jdouble(double d) {
    if (std::isnan(d)) return "NaN";
    if (std::isinf(d)) return d < 0 ? "-Infinity" : "Infinity";
    if (d == 0) return std::signbit(d) ? "-0.0" : "0.0";
    char buf[40];
    int prec = 1;
    for (; prec <= 17; ++prec) { std::snprintf(buf, sizeof buf, "%.*e", prec - 1, d); if (std::strtod(buf, nullptr) == d) break; }
    // buf = [-]d.ddde[+-]XX
    std::string s(buf);
    bool neg = s[0] == '-'; if (neg) s.erase(0, 1);
    size_t e = s.find('e');
    int ex = std::atoi(s.c_str() + e + 1);
    std::string digs; for (size_t i = 0; i < e; ++i) if (s[i] != '.') digs += s[i];
    while (digs.size() > 1 && digs.back() == '0') digs.pop_back();
    std::string out;
    double ad = std::fabs(d);
    if (ad >= 1e-3 && ad < 1e7) {
        if (ex >= 0) {
            std::string ip = digs.substr(0, std::min<size_t>(digs.size(), ex + 1));
            while ((int)ip.size() < ex + 1) ip += '0';
            std::string fp = (int)digs.size() > ex + 1 ? digs.substr(ex + 1) : "0";
            out = ip + "." + fp;
        } else {
            out = "0." + std::string(-ex - 1, '0') + digs;
        }
    } else {
        out = digs.substr(0, 1) + "." + (digs.size() > 1 ? digs.substr(1) : "0") + "E" + std::to_string(ex);
    }
    return neg ? "-" + out : out;
}

// LocalDateTime.now().toString(): ISO local date-time; the fraction is printed with 3, 6 or 9 digits
// (trailing zero groups dropped), seconds omitted when zero. Microsecond clock like the JDK on Linux.
inline std::string jnow() {
    struct timeval tv; gettimeofday(&tv, nullptr);
    time_t t = tv.tv_sec; struct tm tmv; localtime_r(&t, &tmv);
    char b[64];
    std::snprintf(b, sizeof b, "%04d-%02d-%02dT%02d:%02d", tmv.tm_year + 1900, tmv.tm_mon + 1, tmv.tm_mday, tmv.tm_hour, tmv.tm_min);
    std::string s(b);
    long us = tv.tv_usec;
    if (tmv.tm_sec != 0 || us != 0) {
        std::snprintf(b, sizeof b, ":%02d", tmv.tm_sec); s += b;
        long ns = us * 1000;
        if (ns != 0) {
            if (ns % 1000000 == 0) std::snprintf(b, sizeof b, ".%03ld", ns / 1000000);
            else if (ns % 1000 == 0) std::snprintf(b, sizeof b, ".%06ld", ns / 1000);
            else std::snprintf(b, sizeof b, ".%09ld", ns);
            s += b;
        }
    }
    return s;
}

// Java string conversion of the value kinds the messages print.
inline std::string vs(const std::string& s) { return s; }
inline std::string vs(const char* s) { return s; }
inline std::string vs(char c) { return std::string(1, c); }
inline std::string vs(bool b) { return b ? "true" : "false"; }
inline std::string vs(int v) { return std::to_string(v); }
inline std::string vs(long v) { return std::to_string(v); }
inline std::string vs(long long v) { return std::to_string(v); }
inline std::string vs(unsigned v) { return std::to_string(v); }
inline std::string vs(size_t v) { return std::to_string(v); }
inline std::string vs(double v) { return jdouble(v); }

inline void vcatAppend(std::string&) {}
template <class T, class... R> void vcatAppend(std::string& o, const T& a, const R&... r) { o += vs(a); vcatAppend(o, r...); }
// Concatenate the Java string forms of all arguments.
template <class... A> std::string vcat(const A&... a) { std::string o; vcatAppend(o, a...); return o; }
// Write the concatenation to stderr as one message.
template <class... A> void vlog(const A&... a) { vwrite(vcat(a...)); }

} // namespace vardict
