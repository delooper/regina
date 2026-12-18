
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
 **************************************************************************/

#include <algorithm>
#include <type_traits>
#include <utility>

#include <algorithm>
#include <sstream>
#include "algebra/groebner.h"
#include "utilities/exception.h"

namespace regina {

namespace {

using Exp = std::vector<long>;

/**
 * A polynomial in n variables: its non-zero terms, sorted by decreasing
 * monomial.  The exponents are stored contiguously, n per term, so that
 * building a polynomial costs one allocation rather than one per term.
 */
struct Poly {
    std::vector<long> e;
    std::vector<Integer> c;

    size_t size() const { return c.size(); }
    bool empty() const { return c.empty(); }
    const long* exp(size_t i, size_t n) const { return e.data() + i * n; }
    const long* lead() const { return e.data(); }
    const Integer& lc() const { return c.front(); }
    void clear() {
        e.clear();
        c.clear();
    }
    void push(const long* x, size_t n, Integer coeff) {
        e.insert(e.end(), x, x + n);
        c.push_back(std::move(coeff));
    }
};

/**
 * The monomial order: grevlex on the first `elim` variables, ties broken by
 * grevlex on the rest.  With elim == 0 this is plain grevlex.
 */
class Order {
    private:
        size_t n_;
        size_t elim_;

        static int grevlex(const long* a, const long* b, size_t lo,
                size_t hi) {
            long da = 0, db = 0;
            for (size_t i = lo; i < hi; ++i) {
                da += a[i];
                db += b[i];
            }
            if (da != db)
                return (da > db ? 1 : -1);
            for (size_t i = hi; i > lo; --i)
                if (a[i - 1] != b[i - 1])
                    return (a[i - 1] < b[i - 1] ? 1 : -1);
            return 0;
        }

    public:
        Order(size_t n, size_t elim) : n_(n), elim_(elim) {}
        size_t n() const { return n_; }

        // Returns 1, 0 or -1 according to whether a >, = or < b.
        int cmp(const long* a, const long* b) const {
            if (elim_ > 0) {
                int r = grevlex(a, b, 0, elim_);
                if (r)
                    return r;
            }
            return grevlex(a, b, elim_, n_);
        }
};

bool divides(const long* a, const long* b, size_t n) {
    for (size_t i = 0; i < n; ++i)
        if (a[i] > b[i])
            return false;
    return true;
}

bool coprime(const long* a, const long* b, size_t n) {
    for (size_t i = 0; i < n; ++i)
        if (a[i] > 0 && b[i] > 0)
            return false;
    return true;
}

Exp lcmExp(const long* a, const long* b, size_t n) {
    Exp ans(a, a + n);
    for (size_t i = 0; i < n; ++i)
        if (b[i] > ans[i])
            ans[i] = b[i];
    return ans;
}

Exp diffExp(const long* a, const long* b, size_t n) {
    Exp ans(a, a + n);
    for (size_t i = 0; i < n; ++i)
        ans[i] -= b[i];
    return ans;
}

/**
 * Is lcm(a, b) equal to l?
 */
bool sameLcm(const long* a, const long* b, const Exp& l) {
    for (size_t i = 0; i < l.size(); ++i)
        if (std::max(a[i], b[i]) != l[i])
            return false;
    return true;
}

bool dividesCoeff(const Integer& a, const Integer& b) {
    return (b % a).isZero();
}

Poly toPoly(const LaurentMV& f, const Order& ord) {
    size_t n = ord.n();
    std::vector<std::pair<const Exp*, const Integer*>> terms;
    terms.reserve(f.countTerms());
    for (const auto& [e, c] : f.terms()) {
        for (long x : e)
            if (x < 0)
                throw InvalidArgument("strongGroebnerBasis(): "
                    "a generator has a negative exponent");
        terms.emplace_back(&e, &c);
    }
    std::sort(terms.begin(), terms.end(), [&ord](const auto& a,
            const auto& b) {
        return ord.cmp(a.first->data(), b.first->data()) > 0;
    });
    Poly ans;
    ans.e.reserve(n * terms.size());
    ans.c.reserve(terms.size());
    for (const auto& [e, c] : terms)
        ans.push(e->data(), n, *c);
    return ans;
}

LaurentMV fromPoly(const Poly& p, size_t n) {
    LaurentMV ans(n);
    for (size_t i = 0; i < p.size(); ++i)
        ans.addTerm(Exp(p.exp(i, n), p.exp(i, n) + n), p.c[i]);
    return ans;
}

/**
 * The number of terms written by combine() on this thread.  Gröbner basis
 * computations use it to measure their work (see GroebnerOptions::maxWork).
 */
thread_local size_t termsWritten = 0;

/**
 * Sets out = a * t^sf * f[fStart..] + b * t^sg * g, where f[fStart..]
 * means the terms of f from index fStart on.  Either of a, b may be zero.
 *
 * If f is passed as a non-const reference then its coefficients may be
 * moved from: the caller must not use f afterwards (except to reassign it).
 * In that case g must not be the same object as f unless b is zero.
 */
template <typename PolyRef>
void combine(Poly& out, const Integer& a, const Exp& sf, PolyRef& f,
        size_t fStart, const Integer& b, const Exp& sg, const Poly& g,
        const Order& ord) {
    constexpr bool consume = ! std::is_const_v<PolyRef>;
    size_t n = ord.n();
    out.clear();
    bool useF = ! a.isZero(), useG = ! b.isZero();
    size_t nf = (useF ? f.size() : fStart), ng = (useG ? g.size() : 0);
    out.e.reserve(n * (nf - fStart + ng));
    out.c.reserve(nf - fStart + ng);
    // The common case f - q t^s g: the terms of f are copied unchanged.
    bool fIsCopy = (a == 1 &&
        std::all_of(sf.begin(), sf.end(), [](long x) { return x == 0; }));

    Exp ef(n), eg(n);
    auto loadF = [&](size_t i) {
        const long* x = f.exp(i, n);
        for (size_t k = 0; k < n; ++k)
            ef[k] = x[k] + sf[k];
    };
    auto loadG = [&](size_t j) {
        const long* x = g.exp(j, n);
        for (size_t k = 0; k < n; ++k)
            eg[k] = x[k] + sg[k];
    };
    size_t i = fStart, j = 0;
    if (i < nf)
        loadF(i);
    if (j < ng)
        loadG(j);
    while (i < nf || j < ng) {
        int r;
        if (j >= ng)
            r = 1;
        else if (i >= nf)
            r = -1;
        else
            r = ord.cmp(ef.data(), eg.data());
        if (r > 0) {
            if constexpr (consume) {
                if (fIsCopy)
                    out.push(ef.data(), n, std::move(f.c[i]));
                else
                    out.push(ef.data(), n, a * f.c[i]);
            } else
                out.push(ef.data(), n, fIsCopy ? f.c[i] : a * f.c[i]);
            if (++i < nf)
                loadF(i);
        } else if (r < 0) {
            out.push(eg.data(), n, b * g.c[j]);
            if (++j < ng)
                loadG(j);
        } else {
            Integer x = b * g.c[j];
            if (fIsCopy)
                x += f.c[i];
            else
                x += a * f.c[i];
            if (! x.isZero())
                out.push(ef.data(), n, std::move(x));
            if (++i < nf)
                loadF(i);
            if (++j < ng)
                loadG(j);
        }
    }
    termsWritten += out.size();
}

/**
 * f -= q * t^s * g, using scratch as the work space.
 */
void subtractMultiple(Poly& f, const Integer& q, const Exp& s,
        const Poly& g, const Order& ord, Poly& scratch) {
    static thread_local Exp zero;
    zero.assign(ord.n(), 0);
    combine(scratch, Integer(1), zero, f, 0, -q, s, g, ord);
    std::swap(f, scratch);
}

/**
 * The working state of a Gröbner basis computation: every element ever
 * added, and the indices of those still in the basis (the reducers).
 * See buchberger() for how elements leave the basis.
 */
struct Basis {
    std::vector<Poly> G;
    std::vector<size_t> reducers;
};

/**
 * Strong top-reduction: while some reducer g has lm(g) | lm(f) and
 * lc(g) | lc(f), cancel the leading term of f.
 */
void topReduce(Poly& f, const Basis& B, const Order& ord, Poly& scratch) {
    size_t n = ord.n();
    while (! f.empty()) {
        const Poly* by = nullptr;
        for (size_t k : B.reducers) {
            const Poly& g = B.G[k];
            if (divides(g.lead(), f.lead(), n) &&
                    dividesCoeff(g.lc(), f.lc())) {
                by = &g;
                break;
            }
        }
        if (! by)
            return;
        Integer q = f.lc();
        q.divByExact(by->lc());
        subtractMultiple(f, q, diffExp(f.lead(), by->lead(), n), *by,
            ord, scratch);
    }
}

/**
 * The canonical reduction of every term of f, as described for
 * strongNormalForm(): each coefficient is reduced modulo the smallest
 * leading coefficient among the reducers whose leading monomial divides
 * its monomial.  Reducer leading coefficients must be positive.
 */
Poly fullReduce(Poly f, const std::vector<Poly>& G,
        const std::vector<size_t>& reducers, const Order& ord) {
    size_t n = ord.n();
    Poly done, scratch;
    static thread_local Exp zero;
    zero.assign(n, 0);
    // Terms f[0..start) have already been moved to done.
    size_t start = 0;
    while (start < f.size()) {
        const long* lead = f.exp(start, n);
        const Poly* best = nullptr;
        for (size_t k : reducers) {
            const Poly& g = G[k];
            if (divides(g.lead(), lead, n) &&
                    (! best || g.lc() < best->lc()))
                best = &g;
        }
        if (best) {
            Integer q = f.c[start].divisionAlg(best->lc()).first;
            if (! q.isZero()) {
                combine(scratch, Integer(1), zero, f, start, -q,
                    diffExp(lead, best->lead(), n), *best, ord);
                std::swap(f, scratch);
                start = 0;
                continue;
            }
        }
        // The leading term is finished.
        done.push(lead, n, std::move(f.c[start]));
        ++start;
    }
    return done;
}

void makeLeadPositive(Poly& f) {
    if (! f.empty() && f.lc().sign() < 0)
        for (auto& x : f.c)
            x.negate();
}

Poly sPoly(const Poly& f, const Poly& g, const Order& ord) {
    size_t n = ord.n();
    const Integer& a = f.lc();
    const Integer& b = g.lc();
    Exp l = lcmExp(f.lead(), g.lead(), n);
    Integer m = a.lcm(b);
    Integer cf = m;
    cf.divByExact(a);
    Integer cg = m;
    cg.divByExact(b);
    Poly ans;
    combine(ans, cf, diffExp(l.data(), f.lead(), n), f, 0,
        -cg, diffExp(l.data(), g.lead(), n), g, ord);
    return ans;
}

Poly gPoly(const Poly& f, const Poly& g, const Order& ord) {
    size_t n = ord.n();
    Integer u, v;
    f.lc().gcdWithCoeffs(g.lc(), u, v);
    Exp l = lcmExp(f.lead(), g.lead(), n);
    Poly ans;
    combine(ans, u, diffExp(l.data(), f.lead(), n), f, 0,
        v, diffExp(l.data(), g.lead(), n), g, ord);
    return ans;
}

/**
 * Strong Buchberger.  Returns a (not necessarily reduced) strong Gröbner
 * basis, with positive leading coefficients.
 */
std::vector<Poly> buchberger(std::vector<Poly> input, const Order& ord,
        const GroebnerOptions& opt) {
    size_t n = ord.n();
    Basis B;
    std::vector<Poly>& G = B.G;
    Poly scratch;

    struct Pair {
        size_t i, j; // i < j
        Exp lcm;
    };
    // A heap of pairs, smallest lcm on top (the normal strategy); ties
    // are broken by index so that the computation is deterministic.
    std::vector<Pair> pairs;
    auto later = [&ord](const Pair& x, const Pair& y) {
        int r = ord.cmp(x.lcm.data(), y.lcm.data());
        if (r)
            return r > 0;
        if (x.j != y.j)
            return x.j > y.j;
        return x.i > y.i;
    };
    // pending[j][i] for i < j: is the pair {i, j} still in the heap?
    std::vector<std::vector<char>> pending;
    auto isPending = [&pending](size_t i, size_t j) {
        return (i < j ? pending[j][i] : pending[i][j]) != 0;
    };

    // Elements are never removed from G, so that indices stay valid, but
    // an element can die: see addElement().
    std::vector<char> alive;
    // Elements of the ideal waiting to be reduced and added.
    std::vector<Poly> work;

    // Adds h, which must be top-irreducible by the live elements.  Any
    // live element whose leading term h strongly divides is replaced by
    // its top-reduction, which goes onto the work list; its pairs are
    // dropped.  This is Aichinger's soft reduction, which may be
    // interleaved with adding S-polynomials (arXiv:2406.06994, Alg 7.7
    // and Thm 7.8).
    auto addElement = [&](Poly h) {
        size_t k = G.size();
        std::vector<size_t> victims;
        // The slow mode (no pruning) keeps every element, for testing.
        if (opt.prune) {
            auto displaced = [&](size_t r) {
                if (divides(h.lead(), G[r].lead(), n) &&
                        dividesCoeff(h.lc(), G[r].lc())) {
                    victims.push_back(r);
                    return true;
                }
                return false;
            };
            B.reducers.erase(std::remove_if(B.reducers.begin(),
                B.reducers.end(), displaced), B.reducers.end());
        }
        for (size_t v : victims)
            alive[v] = 0;

        pending.emplace_back(k, 0);
        for (size_t i : B.reducers) {
            pending[k][i] = 1;
            pairs.push_back({ i, k, lcmExp(G[i].lead(), h.lead(), n) });
            std::push_heap(pairs.begin(), pairs.end(), later);
        }
        B.reducers.push_back(k);
        alive.push_back(1);
        G.push_back(std::move(h));

        for (size_t v : victims)
            work.push_back(std::move(G[v]));
    };

    // Reduces f and, if it is non-zero, adds it (and then anything that
    // adding it displaces).  Reducing the tail keeps coefficients small
    // and does not change the leading term.
    auto addReduced = [&](Poly f) {
        work.push_back(std::move(f));
        while (! work.empty()) {
            Poly h = std::move(work.back());
            work.pop_back();
            topReduce(h, B, ord, scratch);
            if (h.empty())
                continue;
            makeLeadPositive(h);
            Poly tail;
            static thread_local Exp zero;
            zero.assign(n, 0);
            combine(tail, Integer(1), zero, h, 1, Integer(0), zero, h, ord);
            tail = fullReduce(std::move(tail), G, B.reducers, ord);
            h.e.resize(n);
            h.c.resize(1);
            h.e.insert(h.e.end(), tail.e.begin(), tail.e.end());
            for (auto& x : tail.c)
                h.c.push_back(std::move(x));
            addElement(std::move(h));
        }
    };

    // Smaller leading terms first.
    std::sort(input.begin(), input.end(), [&ord](const Poly& x,
            const Poly& y) {
        return ord.cmp(x.lead(), y.lead()) < 0;
    });
    size_t startWork = termsWritten;
    auto overWork = [&]() {
        return opt.maxWork && termsWritten - startWork > opt.maxWork;
    };
    for (auto& f : input) {
        addReduced(std::move(f));
        if (overWork())
            throw UnsolvedCase("strongGroebnerBasis(): the work limit "
                "was reached");
    }

    size_t processed = 0;
    while (! pairs.empty()) {
        std::pop_heap(pairs.begin(), pairs.end(), later);
        Pair p = std::move(pairs.back());
        pairs.pop_back();
        pending[p.j][p.i] = 0;
        if (! (alive[p.i] && alive[p.j]))
            continue;

        // Order the pair so that |c1| <= |c2|.
        size_t i1 = p.i, i2 = p.j;
        if (G[i1].lc() > G[i2].lc())
            std::swap(i1, i2);
        const Integer& c1 = G[i1].lc();
        const Integer& c2 = G[i2].lc();
        bool sCase = dividesCoeff(c1, c2);

        std::vector<Poly> todo;
        if (opt.prune) {
            // Aichinger, Thm 5.5.
            if (coprime(G[i1].lead(), G[i2].lead(), n) &&
                    (c1 == 1 || c2 == 1))
                continue;
            if (opt.chainCriteria) {
                // Lichtblau, Thms 12 and 13: a third element f3 whose
                // leading monomial divides the lcm, with a coefficient
                // condition, and whose pairs with both are done.
                bool skip = false;
                Integer g = (sCase ? c1 : c1.gcd(c2));
                for (size_t k : B.reducers) {
                    if (k == i1 || k == i2)
                        continue;
                    if (! divides(G[k].lead(), p.lcm.data(), n))
                        continue;
                    // Either both other pairs are done, or both have
                    // strictly smaller lcm (so they come first in the
                    // induction on the lcm).
                    if ((isPending(k, i1) || isPending(k, i2)) &&
                            (sameLcm(G[k].lead(), G[i1].lead(), p.lcm) ||
                             sameLcm(G[k].lead(), G[i2].lead(), p.lcm)))
                        continue;
                    const Integer& c3 = G[k].lc();
                    if (sCase)
                        skip = dividesCoeff(c3, c1) ||
                            (dividesCoeff(c1, c3) && dividesCoeff(c3, c2));
                    else
                        skip = dividesCoeff(c3, g);
                    if (skip)
                        break;
                }
                if (skip)
                    continue;
            }
            if (sCase)
                todo.push_back(sPoly(G[i1], G[i2], ord));
            else
                todo.push_back(gPoly(G[i1], G[i2], ord));
        } else {
            todo.push_back(sPoly(G[i1], G[i2], ord));
            todo.push_back(gPoly(G[i1], G[i2], ord));
        }
        // Only pairs that survive the criteria count towards the limit.
        if (opt.maxPairs && ++processed > opt.maxPairs)
            throw UnsolvedCase("strongGroebnerBasis(): the pair limit "
                "was reached");
        for (Poly& h : todo)
            addReduced(std::move(h));
        if (overWork())
            throw UnsolvedCase("strongGroebnerBasis(): the work limit "
                "was reached");
    }
    std::vector<Poly> ans;
    for (size_t k : B.reducers)
        ans.push_back(std::move(G[k]));
    return ans;
}

/**
 * Turns a strong Gröbner basis into the reduced one.
 */
std::vector<Poly> reduceBasis(std::vector<Poly> G, const Order& ord) {
    size_t n = ord.n();
    for (auto& g : G)
        makeLeadPositive(g);
    // Sort by increasing leading monomial, then increasing lc.
    std::sort(G.begin(), G.end(), [&ord](const Poly& x, const Poly& y) {
        int r = ord.cmp(x.lead(), y.lead());
        if (r)
            return r < 0;
        return x.lc() < y.lc();
    });
    // Minimalise: drop g if an earlier kept element strongly divides it.
    // A later element can strongly divide an earlier one only if they
    // have the same leading monomial, and the sort by lc handles that.
    std::vector<Poly> M;
    for (auto& g : G) {
        bool redundant = false;
        for (const auto& h : M)
            if (divides(h.lead(), g.lead(), n) &&
                    dividesCoeff(h.lc(), g.lc())) {
                redundant = true;
                break;
            }
        if (! redundant)
            M.push_back(std::move(g));
    }
    std::vector<size_t> all(M.size());
    for (size_t k = 0; k < M.size(); ++k)
        all[k] = k;
    // Reduce the tails.
    std::vector<Poly> ans;
    ans.reserve(M.size());
    static thread_local Exp zero;
    zero.assign(n, 0);
    for (size_t k = 0; k < M.size(); ++k) {
        Poly tail;
        // M[k] is still needed as a reducer, so it must not be consumed.
        combine(tail, Integer(1), zero, std::as_const(M[k]), 1, Integer(0), zero,
            M[k], ord);
        Poly red = fullReduce(std::move(tail), M, all, ord);
        Poly g;
        g.push(M[k].lead(), n, M[k].lc());
        g.e.insert(g.e.end(), red.e.begin(), red.e.end());
        for (auto& x : red.c)
            g.c.push_back(std::move(x));
        ans.push_back(std::move(g));
    }
    return ans;
}

size_t commonVariables(const std::vector<LaurentMV>& gens) {
    if (gens.empty())
        return 0;
    size_t n = gens.front().countVariables();
    for (const auto& g : gens)
        if (g.countVariables() != n)
            throw InvalidArgument("strongGroebnerBasis(): the generators "
                "have different numbers of variables");
    return n;
}

} // anonymous namespace

std::vector<LaurentMV> strongGroebnerBasis(
        const std::vector<LaurentMV>& generators, size_t eliminate,
        const GroebnerOptions& options) {
    size_t n = commonVariables(generators);
    Order ord(n, std::min(eliminate, n));
    std::vector<Poly> input;
    for (const auto& g : generators)
        if (! g.isZero())
            input.push_back(toPoly(g, ord));
    std::vector<Poly> G = reduceBasis(buchberger(std::move(input), ord,
        options), ord);
    std::vector<LaurentMV> ans;
    ans.reserve(G.size());
    for (const auto& g : G)
        ans.push_back(fromPoly(g, n));
    return ans;
}

LaurentMV strongNormalForm(const LaurentMV& f,
        const std::vector<LaurentMV>& basis, size_t eliminate) {
    size_t n = f.countVariables();
    Order ord(n, std::min(eliminate, n));
    std::vector<Poly> G;
    for (const auto& g : basis) {
        if (g.countVariables() != n)
            throw InvalidArgument("strongNormalForm(): the polynomial and "
                "the basis have different numbers of variables");
        if (! g.isZero()) {
            G.push_back(toPoly(g, ord));
            makeLeadPositive(G.back());
        }
    }
    std::vector<size_t> all(G.size());
    for (size_t k = 0; k < G.size(); ++k)
        all[k] = k;
    return fromPoly(fullReduce(toPoly(f, ord), G, all, ord), n);
}

bool isStrongGroebnerBasis(const std::vector<LaurentMV>& basis,
        size_t eliminate) {
    size_t n = commonVariables(basis);
    Order ord(n, std::min(eliminate, n));
    Basis B;
    for (const auto& g : basis)
        if (! g.isZero()) {
            B.G.push_back(toPoly(g, ord));
            makeLeadPositive(B.G.back());
            B.reducers.push_back(B.G.size() - 1);
        }
    Poly scratch;
    for (size_t j = 0; j < B.G.size(); ++j)
        for (size_t i = 0; i < j; ++i) {
            Poly s = sPoly(B.G[i], B.G[j], ord);
            topReduce(s, B, ord, scratch);
            if (! s.empty())
                return false;
            Poly h = gPoly(B.G[i], B.G[j], ord);
            topReduce(h, B, ord, scratch);
            if (! h.empty())
                return false;
        }
    return true;
}

// ---------------------------------------------------------------------
// Laurent ideals
// ---------------------------------------------------------------------

namespace {

/**
 * Multiplies f by a monomial so that every exponent is non-negative and
 * the minimum exponent of each variable is zero.
 */
LaurentMV shiftToPolynomial(const LaurentMV& f) {
    if (f.isZero())
        return f;
    size_t n = f.countVariables();
    LaurentMV::Exponent m(n, 0);
    bool first = true;
    for (const auto& [e, c] : f.terms()) {
        for (size_t i = 0; i < n; ++i)
            if (first || e[i] < m[i])
                m[i] = e[i];
        first = false;
    }
    for (auto& x : m)
        x = -x;
    LaurentMV ans(f);
    ans.shift(m);
    return ans;
}

/**
 * Prepends a new variable (with exponent zero) to each term.
 */
LaurentMV addVariable(const LaurentMV& f) {
    LaurentMV ans(f.countVariables() + 1);
    for (const auto& [e, c] : f.terms()) {
        LaurentMV::Exponent x(e.size() + 1, 0);
        std::copy(e.begin(), e.end(), x.begin() + 1);
        ans.addTerm(x, c);
    }
    return ans;
}

/**
 * Saturates the ideal I of Z[t_1, ..., t_n] generated by the given
 * polynomials by the product of the variables t_i for i in \a vars (counted
 * from 0).  This adds a variable s, eliminates it from
 * I + (s prod t_i - 1), and returns the s-free part of the elimination
 * basis with s removed: a strong Gröbner basis of the saturation for
 * grevlex on t_1, ..., t_n.
 */
std::vector<LaurentMV> saturate(const std::vector<LaurentMV>& polys,
        size_t nVars, const std::vector<size_t>& vars,
        const GroebnerOptions& options) {
    std::vector<LaurentMV> gens;
    gens.reserve(polys.size() + 1);
    for (const auto& g : polys)
        gens.push_back(addVariable(g));
    LaurentMV::Exponent e(nVars + 1, 0);
    e[0] = 1;
    for (size_t i : vars)
        e[i + 1] = 1;
    LaurentMV sat(e, Integer(1));
    sat.addTerm(LaurentMV::Exponent(nVars + 1, 0), Integer(-1));
    gens.push_back(std::move(sat));

    std::vector<LaurentMV> elim = strongGroebnerBasis(gens, 1, options);
    std::vector<LaurentMV> ans;
    for (const auto& g : elim) {
        bool hasS = false;
        for (const auto& [ex, c] : g.terms())
            if (ex[0] != 0) {
                hasS = true;
                break;
            }
        if (hasS)
            continue;
        LaurentMV h(nVars);
        for (const auto& [ex, c] : g.terms())
            h.addTerm(LaurentMV::Exponent(ex.begin() + 1, ex.end()), c);
        ans.push_back(std::move(h));
    }
    return ans;
}

/**
 * Saturates by t_1 ... t_n all at once.
 */
std::vector<LaurentMV> saturateProduct(const std::vector<LaurentMV>& polys,
        size_t nVars, const GroebnerOptions& options) {
    std::vector<size_t> all(nVars);
    for (size_t i = 0; i < nVars; ++i)
        all[i] = i;
    return saturate(polys, nVars, all, options);
}

/**
 * Saturates by t_1, then by t_2, and so on.  Saturating by each variable
 * in turn gives the saturation by their product.
 */
std::vector<LaurentMV> saturateEachVariable(
        const std::vector<LaurentMV>& polys, size_t nVars,
        const GroebnerOptions& options) {
    std::vector<LaurentMV> cur(polys);
    for (size_t i = 0; i < nVars; ++i)
        cur = saturate(cur, nVars, { i }, options);
    return cur;
}

} // anonymous namespace

LaurentIdealMV::LaurentIdealMV(size_t nVars,
        const std::vector<LaurentMV>& generators,
        const GroebnerOptions& options) : nVars_(nVars) {
    std::vector<LaurentMV> gens;
    for (const auto& g : generators) {
        if (g.countVariables() != nVars)
            throw InvalidArgument("LaurentIdealMV: a generator has the "
                "wrong number of variables");
        if (g.isZero())
            continue;
        if (g.isUnit()) {
            basis_.clear();
            basis_.emplace_back(LaurentMV::Exponent(nVars, 0), Integer(1));
            return;
        }
        gens.push_back(shiftToPolynomial(g));
    }
    if (gens.empty())
        return;

    // Saturate by t_1 ... t_n.  With one variable the two methods are
    // the same.
    using Saturation = GroebnerOptions::Saturation;
    std::vector<LaurentMV> saturated;
    if (options.saturation == Saturation::EachVariable)
        saturated = saturateEachVariable(gens, nVars, options);
    else if (options.saturation == Saturation::Product || nVars <= 1 ||
            options.saturationWorkLimit == 0)
        saturated = saturateProduct(gens, nVars, options);
    else {
        // On most Alexander ideals Product is the faster method, but on
        // some it is far slower: for E_2 of T(2,4)#T(2,4)#T(2,4)#T(2,4)#
        // T(2,4), in six variables, Product writes 3.6 billion terms
        // (about a minute) and EachVariable 460 million (8 s).  The
        // default limit is about ten times the most that Product needed
        // on the other 83 ideals E_1 and E_2 of a set of 42 link
        // complements.
        GroebnerOptions limited(options);
        if (limited.maxWork == 0 ||
                limited.maxWork > options.saturationWorkLimit)
            limited.maxWork = options.saturationWorkLimit;
        try {
            saturated = saturateProduct(gens, nVars, limited);
        } catch (const UnsolvedCase&) {
            saturated = saturateEachVariable(gens, nVars, options);
        }
    }
    // This is already a strong Gröbner basis for grevlex on t_1, ..., t_n;
    // recomputing makes it reduced and is cheap.
    basis_ = strongGroebnerBasis(saturated, 0, options);
}

bool LaurentIdealMV::isUnit() const {
    return basis_.size() == 1 && basis_.front().isUnit();
}

bool LaurentIdealMV::contains(const LaurentMV& f) const {
    if (f.countVariables() != nVars_)
        throw InvalidArgument("LaurentIdealMV::contains(): wrong number "
            "of variables");
    if (f.isZero())
        return true;
    if (basis_.empty())
        return false;
    return strongNormalForm(shiftToPolynomial(f), basis_).isZero();
}

bool LaurentIdealMV::contains(const LaurentIdealMV& other) const {
    for (const auto& g : other.basis_)
        if (! contains(g))
            return false;
    return true;
}

LaurentIdealMV LaurentIdealMV::operator + (const LaurentMV& f) const {
    std::vector<LaurentMV> gens(basis_);
    gens.push_back(f);
    return LaurentIdealMV(nVars_, gens);
}

LaurentIdealMV LaurentIdealMV::inverted() const {
    std::vector<LaurentMV> gens;
    for (const auto& g : basis_)
        gens.push_back(g.inverted());
    return LaurentIdealMV(nVars_, gens);
}

std::string LaurentIdealMV::str() const {
    if (basis_.empty())
        return "(0)";
    std::ostringstream out;
    out << '(';
    for (size_t i = 0; i < basis_.size(); ++i) {
        if (i)
            out << ", ";
        out << basis_[i].str();
    }
    out << ')';
    return out.str();
}

std::ostream& operator << (std::ostream& out, const LaurentIdealMV& I) {
    return out << I.str();
}

} // namespace regina
