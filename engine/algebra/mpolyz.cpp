
/**************************************************************************
 *                                                                        *
 *  Regina - A Normal Surface Theory Calculator                           *
 *  Computational Engine                                                  *
 *                                                                        *
 *  Copyright (c) 1999-2026, Ben Burton                                   *
 *  For further details contact Ben Burton (bab@debian.org).              *
 *                                                                        *
 *  This program is free software: you can redistribute it and/or         *
 *  modify it under the terms of the GNU General Public License as        *
 *  published by the Free Software Foundation, either version 3 of the    *
 *  License, or (at your option) any later version.                       *
 *                                                                        *
 *  As an exception, when this program is distributed through (i) the     *
 *  App Store by Apple Inc.; (ii) the Mac App Store by Apple Inc.; or     *
 *  (iii) Google Play by Google Inc., then that store may impose any      *
 *  digital rights management, device limits and/or redistribution        *
 *  restrictions that are required by its terms of service.               *
 *                                                                        *
 *  This program is distributed in the hope that it will be useful, but   *
 *  WITHOUT ANY WARRANTY; without even the implied warranty of            *
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU     *
 *  General Public License for more details.                              *
 *                                                                        *
 *  You should have received a copy of the GNU General Public License     *
 *  along with this program. If not, see <https://www.gnu.org/licenses/>. *
 *                                                                        *

/*
 * Sparse polynomials over Z with packed exponents; see mpolyz.h.
 *
 * Each output term of a product or quotient is produced once, from the
 * products that share its monomial, so intermediate sums are never written
 * out term by term.  Multiplication and exact division choose, per call:
 * a single-term shortcut; a dense array indexed by the exponents in mixed
 * radix, when the degree box is small compared with the work; or a heap
 * (Johnson 1974 for products, Monagan and Pearce 2007 for quotients),
 * with one-word monomials compared as plain integers.  Coefficient sums
 * stay in a 128-bit machine integer while every factor fits in a long.
 */

#include <algorithm>
#include <climits>
#include "algebra/laurentmv.h"
#include "algebra/mpolyz.h"
#include "utilities/exception.h"

namespace regina::detail {

MPolyCtx::MPolyCtx(size_t n, unsigned long maxDeg) : nVars(n) {
    unsigned need = 1;
    while (need < 62 && (maxDeg >> need) != 0)
        ++need;
    if ((maxDeg >> need) != 0)
        throw InvalidArgument("MPolyCtx: exponent too large");
    bits = need + 1; // plus the guard bit
    fieldsPerWord = 64 / bits;
    // Use the low fields of a word first, so that the numbers one-word
    // monomials make stay small (this is what the dense routines index by).
    if (n > 0 && n < fieldsPerWord)
        fieldsPerWord = unsigned(n);
    words = (n == 0 ? 1 : (n + fieldsPerWord - 1) / fieldsPerWord);
    guard.assign(words, 0);
    for (size_t v = 0; v < n; ++v)
        guard[v / fieldsPerWord] |= (uint64_t(1) << (shift(v) + bits - 1));
}

namespace {
    inline int cmpMono(const uint64_t* a, const uint64_t* b, size_t w) {
        for (size_t i = 0; i < w; ++i)
            if (a[i] != b[i])
                return (a[i] > b[i] ? 1 : -1);
        return 0;
    }
    inline bool eqMono(const uint64_t* a, const uint64_t* b, size_t w) {
        for (size_t i = 0; i < w; ++i)
            if (a[i] != b[i])
                return false;
        return true;
    }
    // out = a + b; throws on overflow of any field.
    inline void addMono(uint64_t* out, const uint64_t* a, const uint64_t* b,
            const MPolyCtx& ctx) {
        for (size_t i = 0; i < ctx.words; ++i) {
            out[i] = a[i] + b[i];
            if (out[i] & ctx.guard[i])
                throw MPolyOverflow();
        }
    }
    // out = a - b if b divides a (fieldwise), returning false otherwise.
    inline bool subMono(uint64_t* out, const uint64_t* a, const uint64_t* b,
            const MPolyCtx& ctx) {
        for (size_t i = 0; i < ctx.words; ++i) {
            if (a[i] < b[i])
                return false;
            out[i] = a[i] - b[i];
            if (out[i] & ctx.guard[i])
                return false;
        }
        return true;
    }
    inline bool isConstMono(const uint64_t* a, size_t w) {
        for (size_t i = 0; i < w; ++i)
            if (a[i])
                return false;
        return true;
    }
    inline void push(MPolyZ& p, const uint64_t* m, Integer c) {
        p.e.insert(p.e.end(), m, m + p.ctx->words);
        p.c.push_back(std::move(c));
    }
}

bool MPolyZ::isOne() const {
    return size() == 1 && c[0] == 1 && isConstMono(exp(0), ctx->words);
}

MPolyZ MPolyZ::fromLaurent(const LaurentMV& p, const MPolyCtx& ctx) {
    MPolyZ ans(ctx);
    size_t w = ctx.words;
    std::vector<uint64_t> m(w);
    std::vector<std::pair<std::vector<uint64_t>, Integer>> terms;
    for (const auto& [exp, coeff] : p.terms()) {
        std::fill(m.begin(), m.end(), 0);
        for (size_t v = 0; v < ctx.nVars; ++v) {
            if (exp[v] < 0)
                throw ImpossibleScenario("MPolyZ: negative exponent");
            if (static_cast<unsigned long>(exp[v]) > ctx.maxExponent())
                throw MPolyOverflow();
            ctx.add(m.data(), v, exp[v]);
        }
        terms.emplace_back(m, coeff);
    }
    std::sort(terms.begin(), terms.end(), [](const auto& a, const auto& b) {
        return a.first > b.first; // words compare lexicographically
    });
    for (auto& t : terms)
        push(ans, t.first.data(), std::move(t.second));
    return ans;
}

LaurentMV MPolyZ::toLaurent() const {
    LaurentMV ans(ctx->nVars);
    LaurentMV::Exponent x(ctx->nVars);
    for (size_t i = 0; i < size(); ++i) {
        for (size_t v = 0; v < ctx->nVars; ++v)
            x[v] = long(ctx->get(exp(i), v));
        ans.addTerm(x, c[i]);
    }
    return ans;
}

MPolyZ MPolyZ::operator - () const {
    MPolyZ ans(*this);
    for (auto& x : ans.c)
        x.negate();
    return ans;
}

MPolyZ sub(const MPolyZ& a, const MPolyZ& b) {
    MPolyZ ans(*a.ctx);
    size_t w = a.ctx->words;
    ans.e.reserve(a.e.size() + b.e.size());
    ans.c.reserve(a.size() + b.size());
    size_t i = 0, j = 0;
    while (i < a.size() || j < b.size()) {
        int r = (j >= b.size() ? 1 : i >= a.size() ? -1 :
            cmpMono(a.exp(i), b.exp(j), w));
        if (r > 0) {
            push(ans, a.exp(i), a.c[i]);
            ++i;
        } else if (r < 0) {
            push(ans, b.exp(j), -b.c[j]);
            ++j;
        } else {
            Integer x = a.c[i] - b.c[j];
            if (! x.isZero())
                push(ans, a.exp(i), std::move(x));
            ++i;
            ++j;
        }
    }
    return ans;
}

namespace {
    // A sum of products of Integers, kept in a 128-bit machine integer for
    // as long as every factor is native and nothing overflows.
    class ProductSum {
        private:
#ifdef INT128_AVAILABLE
            Int128 small_ = 0;
#endif
            Integer big_;
            bool hasBig_ = false;

            void addBig(const Integer& x, const Integer& y, bool negate) {
                Integer t(x);
                t *= y;
                if (negate)
                    big_ -= t;
                else
                    big_ += t;
                hasBig_ = true;
            }
        public:
            void add(const Integer& x, const Integer& y) {
#ifdef INT128_AVAILABLE
                // On overflow the builtin still writes the wrapped result,
                // so write to a temporary.
                Int128 t;
                if (x.isNative() && y.isNative() && ! __builtin_add_overflow(
                        small_, Int128(x.unsafeValue<long>()) *
                            y.unsafeValue<long>(), &t)) {
                    small_ = t;
                    return;
                }
#endif
                addBig(x, y, false);
            }
            void sub(const Integer& x, const Integer& y) {
#ifdef INT128_AVAILABLE
                // On overflow the builtin still writes the wrapped result,
                // so write to a temporary.
                Int128 t;
                if (x.isNative() && y.isNative() && ! __builtin_sub_overflow(
                        small_, Int128(x.unsafeValue<long>()) *
                            y.unsafeValue<long>(), &t)) {
                    small_ = t;
                    return;
                }
#endif
                addBig(x, y, true);
            }
            /** The sum, plus \a start. */
            Integer value(Integer start = Integer()) const {
#ifdef INT128_AVAILABLE
                if (small_ >= LONG_MIN && small_ <= LONG_MAX)
                    start += long(small_);
                else {
                    // small_ = hi * 2^64 + lo, with 0 <= lo < 2^64.
                    auto lo = static_cast<uint64_t>(
                        static_cast<UInt128>(small_));
                    Integer x(long(small_ >> 64));
                    x *= 4294967296L;
                    x += long(lo >> 32);
                    x *= 4294967296L;
                    x += long(lo & 0xffffffffu);
                    start += x;
                }
#endif
                if (hasBig_)
                    start += big_;
                return start;
            }
    };

    // A heap entry for one-word monomials: the monomial itself, and which
    // product it belongs to.
    struct Entry1 {
        uint64_t m;
        size_t i;
        bool operator < (const Entry1& rhs) const { return m < rhs.m; }
    };

    // A max-heap of Entry1, with the one operation the loops below need
    // most: replace the top and sift it down, in a single pass.
    class Heap1 {
        private:
            std::vector<Entry1> h_;
        public:
            void reserve(size_t n) { h_.reserve(n); }
            bool empty() const { return h_.empty(); }
            const Entry1& top() const { return h_.front(); }
            void push(Entry1 x) {
                size_t i = h_.size();
                h_.push_back(x);
                while (i > 0) {
                    size_t p = (i - 1) / 2;
                    if (! (h_[p].m < x.m))
                        break;
                    h_[i] = h_[p];
                    i = p;
                }
                h_[i] = x;
            }
            /** Replaces the top by x. */
            void replaceTop(Entry1 x) {
                size_t n = h_.size(), i = 0;
                while (true) {
                    size_t c = 2 * i + 1;
                    if (c >= n)
                        break;
                    if (c + 1 < n && h_[c].m < h_[c + 1].m)
                        ++c;
                    if (! (x.m < h_[c].m))
                        break;
                    h_[i] = h_[c];
                    i = c;
                }
                h_[i] = x;
            }
            void popTop() {
                Entry1 last = h_.back();
                h_.pop_back();
                if (! h_.empty())
                    replaceTop(last);
            }
    };
}

namespace {
    // Heap arithmetic for one-word monomials.  A one-word monomial is a
    // number, monomials multiply by adding these numbers (the guard bits
    // stop carries between fields), and the order of terms is the order of
    // these numbers.  So the heaps can hold these numbers directly.
    // f times g with a heap, for one-word monomials.
    void mulHeap1(MPolyZ& ans, const MPolyZ& f, const MPolyZ& g) {
        // f is the shorter factor; heap entry i is the product f_i g_{j[i]}.
        uint64_t guard = f.ctx->guard[0];
        size_t m = f.size(), l = g.size();
        std::vector<size_t> j(m, 0);
        Heap1 heap;
        heap.reserve(m);
        for (size_t i = 0; i < m; ++i) {
            uint64_t x = f.e[i] + g.e[0];
            if (x & guard)
                throw MPolyOverflow();
            heap.push({ x, i });
        }
        ans.e.reserve(m + l);
        ans.c.reserve(m + l);
        while (! heap.empty()) {
            uint64_t top = heap.top().m;
            ProductSum acc;
            while (! heap.empty() && heap.top().m == top) {
                size_t i = heap.top().i;
                acc.add(f.c[i], g.c[j[i]]);
                if (++j[i] < l) {
                    uint64_t x = f.e[i] + g.e[j[i]];
                    if (x & guard)
                        throw MPolyOverflow();
                    heap.replaceTop({ x, i });
                } else
                    heap.popTop();
            }
            Integer x = acc.value();
            if (! x.isZero()) {
                ans.e.push_back(top);
                ans.c.push_back(std::move(x));
            }
        }
    }

    // Exact division a/b with a heap, for one-word monomials.
    bool divHeap1(MPolyZ& q, const MPolyZ& a, const MPolyZ& b) {
        const MPolyCtx& ctx = *a.ctx;
        uint64_t guard = ctx.guard[0], bLead = b.e.front();
        size_t lb = b.size();
        // Heap entry t is the product b_{i[t]} q_t (with i[t] >= 1).
        std::vector<size_t> i;
        Heap1 heap;
        size_t k = 0;
        while (true) {
            bool haveA = (k < a.size());
            if (! haveA && heap.empty())
                return true;
            uint64_t top = (heap.empty() ? a.e[k] :
                ! haveA ? heap.top().m : std::max(a.e[k], heap.top().m));
            ProductSum acc;
            while (! heap.empty() && heap.top().m == top) {
                size_t t = heap.top().i;
                acc.sub(b.c[i[t]], q.c[t]);
                if (++i[t] < lb) {
                    uint64_t x = b.e[i[t]] + q.e[t];
                    if (x & guard)
                        throw MPolyOverflow();
                    heap.replaceTop({ x, t });
                } else
                    heap.popTop();
            }
            Integer x;
            if (haveA && a.e[k] == top)
                x = acc.value(a.c[k++]);
            else
                x = acc.value();
            if (x.isZero())
                continue;
            uint64_t qe;
            if (! subMono(&qe, &top, &bLead, ctx))
                return false;
            if (! (x % b.c[0]).isZero())
                return false;
            x.divByExact(b.c[0]);
            size_t t = q.size();
            q.e.push_back(qe);
            q.c.push_back(std::move(x));
            i.push_back(1);
            if (lb > 1) {
                uint64_t y = b.e[1] + qe;
                if (y & guard)
                    throw MPolyOverflow();
                heap.push({ y, t });
            }
        }
    }
}

namespace {
    // Dense arithmetic in a box.  The exponents of a product (or of a
    // quotient times its divisor) in each variable lie between known
    // bounds, so the monomials index a box by mixed radix, with variable 0
    // most significant.  Then the order of the indices is the order of
    // the monomials, and when the box is small enough a plain array
    // indexed by them can replace the heap.
    constexpr uint64_t maxBox = (uint64_t(1) << 24);

    struct Box {
        const MPolyCtx& ctx;
        std::vector<unsigned long> lo, size; // per variable
        std::vector<uint64_t> stride;        // per variable
        uint64_t volume;

        // The box from lo to hi in each variable; volume is 0 if the box
        // is too large.
        Box(const MPolyCtx& c, std::vector<unsigned long> l,
                const std::vector<unsigned long>& hi, uint64_t limit) :
                ctx(c), lo(std::move(l)), size(c.nVars), stride(c.nVars) {
            volume = 1;
            for (size_t v = c.nVars; v-- > 0; ) {
                size[v] = hi[v] - lo[v] + 1;
                stride[v] = volume;
                if (size[v] > limit / volume) {
                    volume = 0;
                    return;
                }
                volume *= size[v];
            }
            if (volume > limit)
                volume = 0;
        }

        // The index of exponents e (which must lie in the box).
        uint64_t index(const unsigned long* e) const {
            uint64_t ans = 0;
            for (size_t v = 0; v < ctx.nVars; ++v)
                ans += (e[v] - lo[v]) * stride[v];
            return ans;
        }

        // The packed monomial at index k.
        void monomial(uint64_t* m, uint64_t k) const {
            std::fill(m, m + ctx.words, 0);
            for (size_t v = 0; v < ctx.nVars; ++v) {
                ctx.add(m, v, lo[v] + k / stride[v]);
                k %= stride[v];
            }
        }
    };

    // The exponents of every term of p, nVars per term, and the least and
    // greatest exponent of each variable.
    void unpack(const MPolyZ& p, std::vector<unsigned long>& e,
            std::vector<unsigned long>& lo, std::vector<unsigned long>& hi) {
        const MPolyCtx& ctx = *p.ctx;
        size_t n = ctx.nVars;
        e.resize(p.size() * n);
        lo.assign(n, ~0UL);
        hi.assign(n, 0);
        for (size_t i = 0; i < p.size(); ++i)
            for (size_t v = 0; v < n; ++v) {
                unsigned long x = ctx.get(p.exp(i), v);
                e[i * n + v] = x;
                lo[v] = std::min(lo[v], x);
                hi[v] = std::max(hi[v], x);
            }
    }

    // f times g, densely, or false if the box is too large.
    bool mulDense(MPolyZ& ans, const MPolyZ& f, const MPolyZ& g) {
        const MPolyCtx& ctx = *f.ctx;
        size_t n = ctx.nVars;
        std::vector<unsigned long> fe, flo, fhi, ge, glo, ghi;
        unpack(f, fe, flo, fhi);
        unpack(g, ge, glo, ghi);
        std::vector<unsigned long> lo(n), hi(n);
        for (size_t v = 0; v < n; ++v) {
            lo[v] = flo[v] + glo[v];
            hi[v] = fhi[v] + ghi[v];
            if (hi[v] > ctx.maxExponent())
                throw MPolyOverflow();
        }
        Box box(ctx, std::move(lo), hi,
            std::min<uint64_t>(maxBox, 4 * f.size() * g.size() + 64));
        if (! box.volume)
            return false;
        // Index f's terms from f's own corner and g's from g's, so that
        // the indices add.
        std::vector<uint64_t> fi(f.size()), gi(g.size());
        for (size_t i = 0; i < f.size(); ++i) {
            uint64_t k = 0;
            for (size_t v = 0; v < n; ++v)
                k += (fe[i * n + v] - flo[v]) * box.stride[v];
            fi[i] = k;
        }
        for (size_t j = 0; j < g.size(); ++j) {
            uint64_t k = 0;
            for (size_t v = 0; v < n; ++v)
                k += (ge[j * n + v] - glo[v]) * box.stride[v];
            gi[j] = k;
        }
        std::vector<ProductSum> acc(box.volume);
        for (size_t i = 0; i < f.size(); ++i)
            for (size_t j = 0; j < g.size(); ++j)
                acc[fi[i] + gi[j]].add(f.c[i], g.c[j]);
        std::vector<uint64_t> m(ctx.words);
        for (uint64_t k = box.volume; k-- > 0; ) {
            Integer x = acc[k].value();
            if (! x.isZero()) {
                box.monomial(m.data(), k);
                push(ans, m.data(), std::move(x));
            }
        }
        return true;
    }

    // Exact division a/b, densely.  Returns 1 if b divides a (with q the
    // quotient), 0 if not, and -1 if the box is too large.
    int divDense(MPolyZ& q, const MPolyZ& a, const MPolyZ& b) {
        const MPolyCtx& ctx = *a.ctx;
        size_t n = ctx.nVars;
        // If b divides a then every product q_t b_s lies in a's box.
        std::vector<unsigned long> ae, alo, ahi, be, blo, bhi;
        unpack(a, ae, alo, ahi);
        unpack(b, be, blo, bhi);
        for (size_t v = 0; v < n; ++v)
            if (bhi[v] - blo[v] > ahi[v] - alo[v])
                return 0;
        Box box(ctx, alo, ahi,
            std::min<uint64_t>(maxBox, 16 * a.size() + 4096));
        if (! box.volume)
            return -1;
        // Index b's terms from b's own corner; a quotient term qe then
        // contributes at index(qe + blo) + bi[s].
        std::vector<uint64_t> bi(b.size());
        for (size_t s = 0; s < b.size(); ++s) {
            uint64_t k = 0;
            for (size_t v = 0; v < n; ++v)
                k += (be[s * n + v] - blo[v]) * box.stride[v];
            bi[s] = k;
        }
        std::vector<ProductSum> r(box.volume);
        std::vector<unsigned long> qe(n);
        std::vector<uint64_t> qm(ctx.words);
        size_t ai = 0;
        uint64_t aNext = (a.size() ? box.index(ae.data()) : 0);
        for (uint64_t k = box.volume; k-- > 0; ) {
            Integer x;
            if (ai < a.size() && aNext == k) {
                x = r[k].value(a.c[ai++]);
                if (ai < a.size())
                    aNext = box.index(ae.data() + ai * n);
            } else
                x = r[k].value();
            if (x.isZero())
                continue;
            // The leading term here must be qe times b's leading term,
            // and q b must stay inside a's box.
            uint64_t rest = k, qCorner = 0;
            for (size_t v = 0; v < n; ++v) {
                unsigned long mv = box.lo[v] + rest / box.stride[v];
                rest %= box.stride[v];
                if (mv < be[v])
                    return 0;
                qe[v] = mv - be[v];
                if (qe[v] + blo[v] < alo[v] || qe[v] + bhi[v] > ahi[v])
                    return 0;
                qCorner += (qe[v] + blo[v] - alo[v]) * box.stride[v];
            }
            if (! (x % b.c[0]).isZero())
                return 0;
            x.divByExact(b.c[0]);
            for (size_t s = 1; s < b.size(); ++s)
                r[qCorner + bi[s]].sub(x, b.c[s]);
            std::fill(qm.begin(), qm.end(), 0);
            for (size_t v = 0; v < n; ++v)
                ctx.add(qm.data(), v, qe[v]);
            push(q, qm.data(), std::move(x));
        }
        return 1;
    }
}

MPolyZ mul(const MPolyZ& a, const MPolyZ& b) {
    const MPolyCtx& ctx = *a.ctx;
    MPolyZ ans(ctx);
    if (a.isZero() || b.isZero())
        return ans;
    // The heap runs over the terms of the shorter factor f; entry i holds
    // the product f_i g_{j[i]}.
    const MPolyZ& f = (a.size() <= b.size() ? a : b);
    const MPolyZ& g = (a.size() <= b.size() ? b : a);
    if (f.size() == 1) {
        // A single term: no sorting needed.
        std::vector<uint64_t> m(ctx.words);
        ans.e.reserve(g.e.size());
        ans.c.reserve(g.size());
        for (size_t j = 0; j < g.size(); ++j) {
            addMono(m.data(), f.exp(0), g.exp(j), ctx);
            push(ans, m.data(), f.c[0] * g.c[j]);
        }
        return ans;
    }
    // For small products the box is not worth setting up.
    if (f.size() * g.size() >= 32 && mulDense(ans, f, g))
        return ans;
    if (ctx.words == 1) {
        mulHeap1(ans, f, g);
        return ans;
    }
    size_t w = ctx.words, m = f.size(), l = g.size();
    std::vector<size_t> j(m, 0);
    std::vector<uint64_t> cur(m * w);
    std::vector<size_t> heap;
    heap.reserve(m);
    auto less = [&](size_t x, size_t y) {
        return cmpMono(cur.data() + x * w, cur.data() + y * w, w) < 0;
    };
    for (size_t i = 0; i < m; ++i) {
        addMono(cur.data() + i * w, f.exp(i), g.exp(0), ctx);
        heap.push_back(i);
    }
    std::make_heap(heap.begin(), heap.end(), less);
    std::vector<uint64_t> top(w);
    ans.e.reserve(w * (m + l));
    ans.c.reserve(m + l);
    while (! heap.empty()) {
        std::copy_n(cur.data() + heap.front() * w, w, top.data());
        ProductSum sum;
        while (! heap.empty() && eqMono(cur.data() + heap.front() * w,
                top.data(), w)) {
            std::pop_heap(heap.begin(), heap.end(), less);
            size_t i = heap.back();
            heap.pop_back();
            sum.add(f.c[i], g.c[j[i]]);
            if (++j[i] < l) {
                addMono(cur.data() + i * w, f.exp(i), g.exp(j[i]), ctx);
                heap.push_back(i);
                std::push_heap(heap.begin(), heap.end(), less);
            }
        }
        Integer acc = sum.value();
        if (! acc.isZero())
            push(ans, top.data(), std::move(acc));
    }
    return ans;
}

bool divExact(MPolyZ& q, const MPolyZ& a, const MPolyZ& b) {
    const MPolyCtx& ctx = *a.ctx;
    if (b.isZero())
        throw InvalidArgument("divExact(): division by zero");
    q = MPolyZ(ctx);
    if (a.isZero())
        return true;
    if (b.size() == 1) {
        // A single term divides each term separately.
        std::vector<uint64_t> m(ctx.words);
        for (size_t i = 0; i < a.size(); ++i) {
            if (! subMono(m.data(), a.exp(i), b.exp(0), ctx) ||
                    ! (a.c[i] % b.c[0]).isZero()) {
                q = MPolyZ(ctx);
                return false;
            }
            Integer x = a.c[i];
            x.divByExact(b.c[0]);
            push(q, m.data(), std::move(x));
        }
        return true;
    }
    int ok = (a.size() >= 32 ? divDense(q, a, b) : -1);
    if (ok < 0 && ctx.words == 1)
        ok = divHeap1(q, a, b);
    if (ok >= 0) {
        if (! ok)
            q = MPolyZ(ctx);
        return ok;
    }
    size_t w = ctx.words, lb = b.size();
    // Heap entry k is the product b_{i[k]} q_k (with i[k] >= 1).
    std::vector<size_t> i;
    std::vector<uint64_t> cur;
    std::vector<size_t> heap;
    auto less = [&](size_t x, size_t y) {
        return cmpMono(cur.data() + x * w, cur.data() + y * w, w) < 0;
    };
    std::vector<uint64_t> top(w), qe(w);
    size_t k = 0;
    while (true) {
        bool haveA = (k < a.size());
        bool haveH = ! heap.empty();
        if (! haveA && ! haveH)
            return true;
        const uint64_t* hm = (haveH ? cur.data() + heap.front() * w :
            nullptr);
        if (haveA && (! haveH || cmpMono(a.exp(k), hm, w) >= 0))
            std::copy_n(a.exp(k), w, top.data());
        else
            std::copy_n(hm, w, top.data());
        Integer acc;
        if (haveA && eqMono(a.exp(k), top.data(), w)) {
            acc = a.c[k];
            ++k;
        }
        while (! heap.empty() && eqMono(cur.data() + heap.front() * w,
                top.data(), w)) {
            std::pop_heap(heap.begin(), heap.end(), less);
            size_t t = heap.back();
            heap.pop_back();
            acc -= b.c[i[t]] * q.c[t];
            if (++i[t] < lb) {
                addMono(cur.data() + t * w, b.exp(i[t]), q.exp(t), ctx);
                heap.push_back(t);
                std::push_heap(heap.begin(), heap.end(), less);
            }
        }
        if (acc.isZero())
            continue;
        if (! subMono(qe.data(), top.data(), b.exp(0), ctx))
            return false;
        if (! (acc % b.c[0]).isZero())
            return false;
        acc.divByExact(b.c[0]);
        size_t t = q.size();
        push(q, qe.data(), std::move(acc));
        if (lb > 1) {
            i.push_back(1);
            cur.resize(cur.size() + w);
            addMono(cur.data() + t * w, b.exp(1), q.exp(t), ctx);
            heap.push_back(t);
            std::push_heap(heap.begin(), heap.end(), less);
        } else {
            i.push_back(lb);
            cur.resize(cur.size() + w);
        }
    }
}

namespace {
    // The routines below work at a level v: the polynomials involve only
    // the variables v, v+1, ..., so the variable v is the most significant
    // one present and the terms come in blocks of equal degree in it.

    unsigned long degIn(const MPolyZ& p, size_t v) {
        return p.isZero() ? 0 : p.ctx->get(p.exp(0), v);
    }

    // The coefficients of p as a polynomial in variable v, highest degree
    // first, with variable v removed.
    std::vector<MPolyZ> coeffsIn(const MPolyZ& p, size_t v) {
        std::vector<MPolyZ> ans;
        const MPolyCtx& ctx = *p.ctx;
        size_t w = ctx.words;
        std::vector<uint64_t> m(w);
        unsigned long d = ~0UL;
        for (size_t i = 0; i < p.size(); ++i) {
            unsigned long di = ctx.get(p.exp(i), v);
            if (di != d) {
                ans.emplace_back(ctx);
                d = di;
            }
            std::copy_n(p.exp(i), w, m.data());
            ctx.clear(m.data(), v);
            push(ans.back(), m.data(), p.c[i]);
        }
        return ans;
    }

    // The leading coefficient of p in variable v.
    MPolyZ leadIn(const MPolyZ& p, size_t v) {
        const MPolyCtx& ctx = *p.ctx;
        MPolyZ ans(ctx);
        size_t w = ctx.words;
        std::vector<uint64_t> m(w);
        unsigned long d = degIn(p, v);
        for (size_t i = 0; i < p.size() && ctx.get(p.exp(i), v) == d; ++i) {
            std::copy_n(p.exp(i), w, m.data());
            ctx.clear(m.data(), v);
            push(ans, m.data(), p.c[i]);
        }
        return ans;
    }

    // p * x_v^k; this keeps the order since x_v is the most significant
    // variable present.
    MPolyZ shiftIn(MPolyZ p, size_t v, unsigned long k) {
        const MPolyCtx& ctx = *p.ctx;
        if (degIn(p, v) + k > ctx.maxExponent())
            throw MPolyOverflow();
        for (size_t i = 0; i < p.size(); ++i)
            ctx.add(p.e.data() + i * ctx.words, v, k);
        return p;
    }

    MPolyZ constant(const MPolyCtx& ctx, Integer c) {
        MPolyZ ans(ctx);
        if (! c.isZero()) {
            std::vector<uint64_t> zero(ctx.words, 0);
            push(ans, zero.data(), std::move(c));
        }
        return ans;
    }

    void makeLeadPositive(MPolyZ& p) {
        if (! p.isZero() && p.c[0].sign() < 0)
            for (auto& x : p.c)
                x.negate();
    }

    MPolyZ quotient(const MPolyZ& a, const MPolyZ& b) {
        MPolyZ q(*a.ctx);
        if (! divExact(q, a, b))
            throw ImpossibleScenario("MPolyZ gcd: inexact division");
        return q;
    }

    MPolyZ gcdAt(const MPolyZ& a, const MPolyZ& b, size_t v);

    // The content of p in variable v: the gcd of its coefficients.
    MPolyZ contentIn(const MPolyZ& p, size_t v) {
        MPolyZ g(*p.ctx);
        for (const auto& c : coeffsIn(p, v)) {
            g = gcdAt(g, c, v + 1);
            if (g.isOne())
                break;
        }
        return g;
    }

    // The pseudo-remainder of a by b in variable v.
    MPolyZ premIn(MPolyZ a, const MPolyZ& b, size_t v) {
        unsigned long db = degIn(b, v);
        MPolyZ lb = leadIn(b, v);
        while (! a.isZero() && degIn(a, v) >= db) {
            unsigned long da = degIn(a, v);
            MPolyZ la = leadIn(a, v);
            a = sub(mul(lb, a), shiftIn(mul(la, b), v, da - db));
        }
        return a;
    }

    MPolyZ gcdAt(const MPolyZ& a, const MPolyZ& b, size_t v) {
        const MPolyCtx& ctx = *a.ctx;
        if (a.isZero()) {
            MPolyZ ans(b);
            makeLeadPositive(ans);
            return ans;
        }
        if (b.isZero()) {
            MPolyZ ans(a);
            makeLeadPositive(ans);
            return ans;
        }
        if (v >= ctx.nVars) {
            Integer g = a.c[0].gcd(b.c[0]);
            if (g.sign() < 0)
                g.negate();
            return constant(ctx, std::move(g));
        }
        unsigned long da = degIn(a, v), db = degIn(b, v);
        if (da == 0 && db == 0)
            return gcdAt(a, b, v + 1);
        MPolyZ ca = contentIn(a, v), cb = contentIn(b, v);
        MPolyZ c = gcdAt(ca, cb, v + 1);
        if (da == 0 || db == 0)
            return c;
        MPolyZ p = quotient(a, ca), q = quotient(b, cb);
        if (da < db)
            std::swap(p, q);
        MPolyZ g(ctx);
        while (true) {
            MPolyZ r = premIn(p, q, v);
            if (r.isZero()) {
                g = std::move(q);
                break;
            }
            if (degIn(r, v) == 0) {
                g = constant(ctx, Integer(1));
                break;
            }
            p = std::move(q);
            q = quotient(r, contentIn(r, v));
        }
        // g is primitive up to sign.
        MPolyZ ans = mul(c, g);
        makeLeadPositive(ans);
        return ans;
    }
}

MPolyZ gcd(const MPolyZ& a, const MPolyZ& b) {
    return gcdAt(a, b, 0);
}

MPolyZ determinant(std::vector<std::vector<MPolyZ>>& a, const MPolyCtx& ctx) {
    size_t n = a.size();
    MPolyZ one = constant(ctx, Integer(1));
    if (n == 0)
        return one;
    MPolyZ prev(one);
    bool negate = false;
    for (size_t k = 0; k + 1 < n; ++k) {
        if (a[k][k].isZero()) {
            size_t r = k + 1;
            while (r < n && a[r][k].isZero())
                ++r;
            if (r == n)
                return MPolyZ(ctx);
            std::swap(a[r], a[k]);
            negate = ! negate;
        }
        for (size_t i = k + 1; i < n; ++i)
            for (size_t j = k + 1; j < n; ++j) {
                MPolyZ t = sub(mul(a[i][j], a[k][k]), mul(a[i][k], a[k][j]));
                if (prev.isOne())
                    a[i][j] = std::move(t);
                else if (! divExact(a[i][j], t, prev))
                    throw ImpossibleScenario("determinant(): inexact "
                        "Bareiss division");
            }
        prev = a[k][k];
    }
    MPolyZ ans(a[n - 1][n - 1]);
    return negate ? -ans : ans;
}

} // namespace regina::detail
