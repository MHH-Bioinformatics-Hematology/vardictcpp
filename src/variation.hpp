#pragma once
// Ports variations/Variation.java, Sclip.java, Mate.java.
#include <string>
#include <cstring>
#include <stdexcept>
#include <type_traits>
#include <iterator>
#include <map>
#include <vector>
#include <memory>

namespace vardict {

// variations/Variation.java -- per-allele accumulator at a position.
struct Variation {
    int   varsCount = 0;
    int   varsCountOnForward = 0;
    int   varsCountOnReverse = 0;
    double meanPosition = 0;
    double meanQuality = 0;
    double meanMappingQuality = 0;
    double numberOfMismatches = 0;
    int   lowQualityReadsCount = 0;
    int   highQualityReadsCount = 0;
    bool  pstd = false;
    bool  qstd = false;
    int   pp = 0;
    double pq = 0;
    int   extracnt = 0;

    inline void incDir(bool reverse) { reverse ? ++varsCountOnReverse : ++varsCountOnForward; }
    inline void decDir(bool reverse) { reverse ? --varsCountOnReverse : --varsCountOnForward; }
    inline int  getDir(bool reverse) const { return reverse ? varsCountOnReverse : varsCountOnForward; }
    inline void addDir(bool reverse, int add) { if (reverse) varsCountOnReverse += add; else varsCountOnForward += add; }
    inline void subDir(bool reverse, int sub) { if (reverse) varsCountOnReverse -= sub; else varsCountOnForward -= sub; }
};

// A position's allele map (VarDict's VariationMap without the SV marker, which is tracked separately
// when SV support lands). std::map keeps a deterministic ordered iteration.
// Allele map of one position: the subset of std::map<std::string, Variation> the port uses, kept as a
// singly-linked list sorted by key. A position holds a handful of alleles (usually 1-3), so a linear
// probe with an inline equality test beats the red-black tree's ~3 string compares per lookup.
// Iteration order is the ascending std::string order, i.e. identical to std::map; nodes never move, so
// references and iterators stay valid across later insertions, as with std::map.
// Same ordering as std::less<std::string> (unsigned byte compare, then length).
struct AlleleLess {
    bool operator()(const std::string& a, const std::string& b) const {
        const size_t na = a.size(), nb = b.size(), n = na < nb ? na : nb;
        const unsigned char* p = reinterpret_cast<const unsigned char*>(a.data());
        const unsigned char* q = reinterpret_cast<const unsigned char*>(b.data());
        if (n > 16) { int c = std::memcmp(p, q, n); return c != 0 ? c < 0 : na < nb; }
        for (size_t i = 0; i < n; ++i) if (p[i] != q[i]) return p[i] < q[i];
        return na < nb;
    }
};

class VarMap {
public:
    struct Node {
        std::pair<const std::string, Variation> kv;
        Node* next = nullptr;
        explicit Node(const std::string& k) : kv(k, Variation()) {}
        Node(const std::string& k, const Variation& v) : kv(k, v) {}
    };
    template <bool Const>
    class Iter {
        using NodeP = typename std::conditional<Const, const Node*, Node*>::type;
        NodeP n_ = nullptr;
        friend class VarMap;
    public:
        using value_type = std::pair<const std::string, Variation>;
        using reference = typename std::conditional<Const, const value_type&, value_type&>::type;
        using pointer = typename std::conditional<Const, const value_type*, value_type*>::type;
        using difference_type = std::ptrdiff_t;
        using iterator_category = std::forward_iterator_tag;
        Iter() = default;
        explicit Iter(NodeP n) : n_(n) {}
        template <bool C2, class = typename std::enable_if<Const && !C2>::type>
        Iter(const Iter<C2>& o) : n_(o.n_) {}
        reference operator*() const { return n_->kv; }
        pointer operator->() const { return &n_->kv; }
        Iter& operator++() { n_ = n_->next; return *this; }
        Iter operator++(int) { Iter t = *this; n_ = n_->next; return t; }
        bool operator==(const Iter& o) const { return n_ == o.n_; }
        bool operator!=(const Iter& o) const { return n_ != o.n_; }
        template <bool> friend class Iter;
    };
    using iterator = Iter<false>;
    using const_iterator = Iter<true>;

    // Index of the one-base alleles A/C/G/T (the reference base and SNVs) so base() is one load.
    static int baseCode(char c) { return c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : c == 'T' ? 3 : -1; }

    VarMap() = default;
    VarMap(const VarMap& o) { copyFrom(o); }
    VarMap(VarMap&& o) noexcept : head_(o.head_), n_(o.n_) { std::memcpy(single_, o.single_, sizeof single_); o.head_ = nullptr; o.n_ = 0; std::memset(o.single_, 0, sizeof o.single_); }
    VarMap& operator=(const VarMap& o) { if (this != &o) { clear(); copyFrom(o); } return *this; }
    VarMap& operator=(VarMap&& o) noexcept {
        if (this != &o) { clear(); head_ = o.head_; n_ = o.n_; std::memcpy(single_, o.single_, sizeof single_); o.head_ = nullptr; o.n_ = 0; std::memset(o.single_, 0, sizeof o.single_); }
        return *this;
    }
    ~VarMap() { clear(); }

    iterator begin() { return iterator(head_); }
    iterator end() { return iterator(nullptr); }
    const_iterator begin() const { return const_iterator(head_); }
    const_iterator end() const { return const_iterator(nullptr); }
    bool empty() const { return head_ == nullptr; }
    size_t size() const { return n_; }

    iterator find(const std::string& k) { return iterator(findNode(k)); }
    const_iterator find(const std::string& k) const { return const_iterator(findNode(k)); }
    size_t count(const std::string& k) const { return findNode(k) ? 1 : 0; }
    Variation& at(const std::string& k) {
        Node* n = findNode(k);
        if (!n) throw std::out_of_range("VarMap::at");
        return n->kv.second;
    }
    const Variation& at(const std::string& k) const {
        Node* n = findNode(k);
        if (!n) throw std::out_of_range("VarMap::at");
        return n->kv.second;
    }
    Variation& operator[](const std::string& k) {
        Node** link = &head_;
        for (; *link; link = &(*link)->next) {
            const std::string& nk = (*link)->kv.first;
            if (nk.size() == k.size() && std::memcmp(nk.data(), k.data(), k.size()) == 0) return (*link)->kv.second;
            if (AlleleLess()(k, nk)) break;     // sorted: the key belongs before this node
        }
        Node* n = new Node(k);
        n->next = *link;
        *link = n;
        ++n_;
        if (k.size() == 1) { int bc = baseCode(k[0]); if (bc >= 0) single_[bc] = n; }
        return n->kv.second;
    }
    // Hot-path lookup for one-base alleles (the reference base and SNVs): no std::string construction.
    Variation& base(char c) {
        const int bc = baseCode(c);
        if (bc >= 0 && single_[bc]) return single_[bc]->kv.second;
        Node** link = &head_;
        const unsigned char uc = (unsigned char)c;
        for (; *link; link = &(*link)->next) {
            const std::string& nk = (*link)->kv.first;
            if (nk.empty()) continue;                       // "" sorts before everything
            const unsigned char f = (unsigned char)nk[0];
            if (f < uc) continue;
            if (f == uc && nk.size() == 1) return (*link)->kv.second;
            break;                                          // "c" belongs before this node
        }
        Node* n = new Node(std::string(1, c));
        n->next = *link;
        *link = n;
        ++n_;
        if (bc >= 0) single_[bc] = n;
        return n->kv.second;
    }
    iterator erase(iterator it) {
        Node* target = it.n_;
        Node** link = &head_;
        while (*link != target) link = &(*link)->next;
        *link = target->next;
        if (target->kv.first.size() == 1) { int bc = baseCode(target->kv.first[0]); if (bc >= 0) single_[bc] = nullptr; }
        iterator nx(target->next);
        delete target;
        --n_;
        return nx;
    }
    size_t erase(const std::string& k) {
        iterator it = find(k);
        if (it == end()) return 0;
        erase(it);
        return 1;
    }
    void clear() {
        for (Node* n = head_; n;) { Node* nx = n->next; delete n; n = nx; }
        head_ = nullptr; n_ = 0;
        std::memset(single_, 0, sizeof single_);
    }

private:
    Node* findNode(const std::string& k) const {
        for (Node* n = head_; n; n = n->next) {
            const std::string& nk = n->kv.first;
            if (nk.size() == k.size() && std::memcmp(nk.data(), k.data(), k.size()) == 0) return n;
        }
        return nullptr;
    }
    void copyFrom(const VarMap& o) {
        Node** link = &head_;
        for (Node* n = o.head_; n; n = n->next) {
            Node* c = new Node(n->kv.first, n->kv.second);
            *link = c; link = &c->next; ++n_;
            if (c->kv.first.size() == 1) { int bc = baseCode(c->kv.first[0]); if (bc >= 0) single_[bc] = c; }
        }
    }
    Node* head_ = nullptr;
    size_t n_ = 0;
    Node* single_[4] = {nullptr, nullptr, nullptr, nullptr};   // A,C,G,T one-base alleles
};

// variations/Mate.java
struct Mate {
    int mateStart_ms=0, mateEnd_me=0, mateLength_mlen=0, start_s=0, end_e=0;
    double pmean_rp=0, qmean_q=0, Qmean_Q=0, nm=0;
};

// collection/VariationMap.SV: per-position structural-variant marker (pairs/splits/clusters) that
// ToVarsBuilder joins as "<splits>-<pairs>-<clusters>" into the SV_info output column.
struct SVInfo {
    std::string type;
    int pairs=0, splits=0, clusters=0;
};

// variations/Sclip.java (extends Variation)
struct Sclip : Variation {
    std::map<int, std::map<char,int>> nt;                          // pos -> base -> count
    std::map<int, std::map<char, std::shared_ptr<Variation>>> seq; // pos -> base -> Variation
    std::string sequence;
    bool sequenceSet = false;   // Java: Sclip.sequence != null (findconseq result cached, even when empty)
    bool used = false;
    int insOrder = 0;   // creation sequence (Java HashMap bucket-chain order); 0 = unset
    int start=0, end=0, mstart=0, mend=0, mlen=0, disc=0, softp=0;
    std::map<int,int> soft;
    std::vector<int> softOrder;   // insertion order of `soft` keys (Java: LinkedHashMap, Sclip.java:41)
    std::vector<Mate> mates;
};

// Key of the largest count in Sclip.soft; ties resolve to the first-inserted key, as Java's stable
// sort (comparing(value).reversed()) over the LinkedHashMap entry set does
// (VariationRealigner.java:199-202, StructuralVariantsProcessor.java:152-157,322-327,1371-1378).
inline int dominantSoft(const Sclip& s) {
    int bestp = 0, bestc = -1;
    for (int p : s.softOrder) { int c = s.soft.at(p); if (c > bestc) { bestc = c; bestp = p; } }
    return bestp;
}

} // namespace vardict
