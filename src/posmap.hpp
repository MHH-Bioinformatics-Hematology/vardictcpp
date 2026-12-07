#pragma once
// Position-keyed map used for the per-position counting tables (VariationData). Same observable
// behaviour as the std::unordered_map<int, V> it replaces for the operations the port uses:
//   * references/pointers to mapped values stay valid across later insertions (values live in a deque),
//   * operator[] default-constructs a missing entry, find/count/at/erase/clear/range-for work as usual.
// Iteration order is insertion order; every caller that iterates sorts the result into a total order
// first (unordered_map's order was unspecified), so outputs are unchanged. The index is an
// open-addressing table with a multiplicative hash -- no prime-modulus division and no per-node
// allocation, which is what dominated the per-base counting path.
#include <cstdint>
#include <memory>
#include <new>
#include <type_traits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace vardict {

template <class V>
class PosMap {
    struct Node { std::pair<const int, V> kv; bool live; Node(int k) : kv(k, V()), live(true) {} };
    // Append-only chunked node store: O(1) index -> node with a shift/mask, node addresses never move.
    class Nodes {
        static constexpr size_t SH = 6, CH = size_t(1) << SH, MK = CH - 1;
        struct Chunk { alignas(Node) unsigned char raw[CH * sizeof(Node)]; };
        std::vector<std::unique_ptr<Chunk>> chunks_;
        size_t n_ = 0;
        Node* slot(size_t i) const { return reinterpret_cast<Node*>(chunks_[i >> SH]->raw) + (i & MK); }
    public:
        Nodes() = default;
        Nodes(const Nodes& o) { for (size_t i = 0; i < o.n_; ++i) emplace_back(*o.slot(i)); }
        Nodes(Nodes&& o) noexcept : chunks_(std::move(o.chunks_)), n_(o.n_) { o.n_ = 0; o.chunks_.clear(); }
        Nodes& operator=(const Nodes& o) { if (this != &o) { clear(); for (size_t i = 0; i < o.n_; ++i) emplace_back(*o.slot(i)); } return *this; }
        Nodes& operator=(Nodes&& o) noexcept { if (this != &o) { clear(); chunks_ = std::move(o.chunks_); n_ = o.n_; o.n_ = 0; o.chunks_.clear(); } return *this; }
        ~Nodes() { clear(); }
        size_t size() const { return n_; }
        Node& operator[](size_t i) const { return *slot(i); }
        Node& back() const { return *slot(n_ - 1); }
        template <class... A> void emplace_back(A&&... a) {
            if ((n_ >> SH) >= chunks_.size()) chunks_.emplace_back(new Chunk);
            ::new (static_cast<void*>(slot(n_))) Node(std::forward<A>(a)...);
            ++n_;
        }
        void clear() { for (size_t i = 0; i < n_; ++i) slot(i)->~Node(); n_ = 0; chunks_.clear(); }
    };
public:
    using value_type = std::pair<const int, V>;
    // Iterators address nodes by index, so they stay valid across later insertions (like references).
    template <bool Const>
    class Iter {
        using Owner = typename std::conditional<Const, const PosMap, PosMap>::type;
        Owner* m_ = nullptr;
        size_t i_ = 0;
        void skip() { while (i_ < m_->nodes_.size() && !m_->nodes_[i_].live) ++i_; }
    public:
        using value_type = std::pair<const int, V>;
        using reference = typename std::conditional<Const, const value_type&, value_type&>::type;
        using pointer = typename std::conditional<Const, const value_type*, value_type*>::type;
        using difference_type = std::ptrdiff_t;
        using iterator_category = std::forward_iterator_tag;
        Iter() = default;
        Iter(Owner* m, size_t i) : m_(m), i_(i) { skip(); }
        template <bool C2, class = typename std::enable_if<Const && !C2>::type>
        Iter(const Iter<C2>& o) : m_(o.m_), i_(o.i_) {}
        reference operator*() const { return m_->nodes_[i_].kv; }
        pointer operator->() const { return &m_->nodes_[i_].kv; }
        Iter& operator++() { ++i_; skip(); return *this; }
        Iter operator++(int) { Iter t = *this; ++*this; return t; }
        bool operator==(const Iter& o) const { return i_ == o.i_; }
        bool operator!=(const Iter& o) const { return i_ != o.i_; }
        size_t index() const { return i_; }
        template <bool> friend class Iter;
    };
    using iterator = Iter<false>;
    using const_iterator = Iter<true>;

    iterator begin() { return iterator(this, 0); }
    iterator end() { return iterator(this, nodes_.size()); }
    const_iterator begin() const { return const_iterator(this, 0); }
    const_iterator end() const { return const_iterator(this, nodes_.size()); }
    // Enable a dense index for positions [lo, hi]: lookups/inserts there are one array load instead of a
    // hash probe. Positions outside the window keep using the hash index. Only valid while empty.
    void setWindow(int lo, int hi) {
        if (live_ != 0 || nodes_.size() != 0 || hi < lo || (int64_t)hi - lo > (4 << 20)) return;
        dlo_ = lo;
        dense_.assign((size_t)((int64_t)hi - lo + 1), -1);
    }
    size_t size() const { return live_; }
    bool empty() const { return live_ == 0; }

    iterator find(int key) {
        int32_t i = lookup(key);
        return i < 0 ? end() : iterator(this, (size_t)i);
    }
    const_iterator find(int key) const {
        int32_t i = lookup(key);
        return i < 0 ? end() : const_iterator(this, (size_t)i);
    }
    size_t count(int key) const { return lookup(key) >= 0 ? 1 : 0; }
    V& at(int key) {
        int32_t i = lookup(key);
        if (i < 0) throw std::out_of_range("PosMap::at");
        return nodes_[i].kv.second;
    }
    const V& at(int key) const {
        int32_t i = lookup(key);
        if (i < 0) throw std::out_of_range("PosMap::at");
        return nodes_[i].kv.second;
    }
    V& operator[](int key) {
        const uint32_t d = (uint32_t)(key - dlo_);
        if (d < dense_.size()) {
            int32_t& ix = dense_[d];
            if (ix >= 0) return nodes_[ix].kv.second;
            ix = (int32_t)nodes_.size();
            nodes_.emplace_back(key);
            ++live_;
            return nodes_.back().kv.second;
        }
        if (slots_.empty()) rehash(64);
        size_t mask = slots_.size() - 1;
        size_t h = hash(key) & mask;
        size_t firstTomb = SIZE_MAX;
        for (;; h = (h + 1) & mask) {
            Slot& s = slots_[h];
            if (s.idx == EMPTY) break;
            if (s.idx == TOMB) { if (firstTomb == SIZE_MAX) firstTomb = h; continue; }
            if (s.key == key) return nodes_[s.idx].kv.second;
        }
        if (firstTomb != SIZE_MAX) h = firstTomb;
        else if ((used_ + 1) * 2 > slots_.size()) {          // grow, then re-probe for the free slot
            rehash(slots_.size() * 2);
            mask = slots_.size() - 1;
            h = hash(key) & mask;
            while (slots_[h].idx != EMPTY) h = (h + 1) & mask;
        }
        if (slots_[h].idx == EMPTY) ++used_;
        slots_[h].key = key;
        slots_[h].idx = (int32_t)nodes_.size();
        nodes_.emplace_back(key);
        ++live_;
        return nodes_.back().kv.second;
    }
    void erase(iterator it) {
        size_t idx = it.index();
        int key = nodes_[idx].kv.first;
        const uint32_t d = (uint32_t)(key - dlo_);
        if (d < dense_.size()) {
            dense_[d] = -1;
        } else {
            size_t mask = slots_.size() - 1;
            for (size_t h = hash(key) & mask;; h = (h + 1) & mask) {
                if (slots_[h].idx == (int32_t)idx) { slots_[h].idx = TOMB; break; }
            }
        }
        nodes_[idx].live = false;
        nodes_[idx].kv.second = V();     // release the value's storage
        --live_;
    }
    size_t erase(int key) {
        iterator it = find(key);
        if (it == end()) return 0;
        erase(it);
        return 1;
    }
    void clear() { nodes_.clear(); slots_.clear(); dense_.clear(); used_ = 0; live_ = 0; }

private:
    struct Slot { int key = 0; int32_t idx = EMPTY; };
    static constexpr int32_t EMPTY = -1, TOMB = -2;
    // Identity hash: neighbouring positions land in neighbouring slots (cache-friendly sweeps along a read).
    static size_t hash(int key) { return (size_t)(uint32_t)key; }
    int32_t lookup(int key) const {
        const uint32_t d = (uint32_t)(key - dlo_);
        if (d < dense_.size()) return dense_[d];
        if (slots_.empty()) return -1;
        size_t mask = slots_.size() - 1;
        for (size_t h = hash(key) & mask;; h = (h + 1) & mask) {
            const Slot& s = slots_[h];
            if (s.idx == EMPTY) return -1;
            if (s.idx >= 0 && s.key == key) return s.idx;
        }
    }
    void rehash(size_t n) {
        std::vector<Slot> ns(n);
        size_t mask = n - 1;
        used_ = 0;
        for (const Slot& s : slots_) {
            if (s.idx < 0) continue;
            size_t h = hash(s.key) & mask;
            while (ns[h].idx != EMPTY) h = (h + 1) & mask;
            ns[h] = s; ++used_;
        }
        slots_.swap(ns);
    }
    Nodes nodes_;
    int dlo_ = 0;                     // optional dense window [dlo_, dlo_ + dense_.size())
    std::vector<int32_t> dense_;      // position -> node index (-1 = absent) inside the window
    std::vector<Slot> slots_;
    size_t used_ = 0;     // non-EMPTY slots (live + tombstones)
    size_t live_ = 0;
};

} // namespace vardict
