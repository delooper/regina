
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

#include <algorithm>
#include <sstream>
#include "algebra/groebner.h"
#include "utilities/exception.h"

namespace regina {

namespace {

using Exp = std::vector<long>;

struct Term {
    Exp e;
    Integer c;
};

// A polynomial: its non-zero terms, sorted by decreasing monomial.
using Poly = std::vector<Term>;

/**
 * The monomial order: grevlex on the first `elim` variables, ties broken by
 * grevlex on the rest.  With elim == 0 this is plain grevlex.
 */
class Order {
    private:
        size_t n_;
        size_t elim_;

        static int grevlex(const Exp& a, const Exp& b, size_t lo, size_t hi) {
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
        int cmp(const Exp& a, const Exp& b) const {
            if (elim_ > 0) {
                int r = grevlex(a, b, 0, elim_);
                if (r)
                    return r;
            }
            return grevlex(a, b, elim_, n_);
        }
};

bool divides(const Exp& a, const Exp& b) {
    for (size_t i = 0; i < a.size(); ++i)
        if (a[i] > b[i])
            return false;
    return true;
}

bool coprime(const Exp& a, const Exp& b) {
    for (size_t i = 0; i < a.size(); ++i)
        if (a[i] > 0 && b[i] > 0)
            return false;
    return true;
}

Exp lcmExp(const Exp& a, const Exp& b) {
    Exp ans(a);
    for (size_t i = 0; i < a.size(); ++i)
        if (b[i] > ans[i])
            ans[i] = b[i];
    return ans;
}

Exp diffExp(const Exp& a, const Exp& b) {
    Exp ans(a);
    for (size_t i = 0; i < a.size(); ++i)
        ans[i] -= b[i];
    return ans;
}

Poly toPoly(const LaurentMV& f, const Order& ord) {
    Poly ans;
    ans.reserve(f.countTerms());
    for (const auto& [e, c] : f.terms()) {
        for (long x : e)
            if (x < 0)
                throw InvalidArgument("strongGroebnerBasis(): "
                    "a generator has a negative exponent");
        ans.push_back({ e, c });
    }
    std::sort(ans.begin(), ans.end(), [&ord](const Term& a, const Term& b) {
        return ord.cmp(a.e, b.e) > 0;
    });
    return ans;
}

LaurentMV fromPoly(const Poly& p, size_t n) {
    LaurentMV ans(n);
    for (const auto& t : p)
        ans.addTerm(t.e, t.c);
    return ans;
}

/**
 * Returns a*f*t^sf + b*g*t^sg.  Any of a, b may be zero.
 */
Poly combine(const Integer& a, const Exp& sf, const Poly& f,
        const Integer& b, const Exp& sg, const Poly& g, const Order& ord) {
    Poly ans;
    ans.reserve(f.size() + g.size());
    auto shifted = [](const Exp& e, const Exp& s) {
        Exp r(e);
        for (size_t i = 0; i < r.size(); ++i)
            r[i] += s[i];
        return r;
    };
    size_t i = 0, j = 0;
    bool useF = ! a.isZero(), useG = ! b.isZero();
    // The common case f - q t^s g: copy the terms of f unchanged.
    bool fIsCopy = (a == 1 &&
        std::all_of(sf.begin(), sf.end(), [](long x) { return x == 0; }));
    size_t nf = (useF ? f.size() : 0), ng = (useG ? g.size() : 0);
    while (i < nf || j < ng) {
        if (j >= ng) {
            if (fIsCopy)
                ans.push_back(f[i]);
            else
                ans.push_back({ shifted(f[i].e, sf), a * f[i].c });
            ++i;
        } else if (i >= nf) {
            ans.push_back({ shifted(g[j].e, sg), b * g[j].c });
            ++j;
        } else {
            Exp ef = shifted(f[i].e, sf), eg = shifted(g[j].e, sg);
            int r = ord.cmp(ef, eg);
            if (r > 0) {
                if (fIsCopy)
                    ans.push_back(f[i]);
                else
                    ans.push_back({ std::move(ef), a * f[i].c });
                ++i;
            } else if (r < 0) {
                ans.push_back({ std::move(eg), b * g[j].c });
                ++j;
            } else {
                Integer c = a * f[i].c + b * g[j].c;
                if (! c.isZero())
                    ans.push_back({ std::move(ef), std::move(c) });
                ++i;
                ++j;
            }
        }
    }
    return ans;
}

/**
 * f -= q * t^s * g.
 */
void subtractMultiple(Poly& f, const Integer& q, const Exp& s, const Poly& g,
        const Order& ord) {
    Exp zero(ord.n(), 0);
    Integer minusQ = -q;
    f = combine(Integer(1), zero, f, minusQ, s, g, ord);
}

/**
 * Strong top-reduction: while some basis element g has lm(g) | lm(f) and
 * lc(g) | lc(f), cancel the leading term of f.
 */
void topReduce(Poly& f, const std::vector<Poly>& G, const Order& ord) {
    while (! f.empty()) {
        bool reduced = false;
        for (const Poly& g : G) {
            if (divides(g.front().e, f.front().e) &&
                    (f.front().c % g.front().c).isZero()) {
                Integer q = f.front().c;
                q.divByExact(g.front().c);
                Exp s = diffExp(f.front().e, g.front().e);
                subtractMultiple(f, q, s, g, ord);
                reduced = true;
                break;
            }
        }
        if (! reduced)
            return;
    }
}

/**
 * The canonical reduction of every term of f, as described for
 * strongNormalForm().  Elements of G whose index is `skip` are ignored.
 */
Poly fullReduce(Poly f, const std::vector<Poly>& G, const Order& ord,
        size_t skip = static_cast<size_t>(-1)) {
    Poly done;
    while (! f.empty()) {
        // Find the basis element with smallest |lc| whose lm divides lm(f).
        const Poly* best = nullptr;
        for (size_t k = 0; k < G.size(); ++k) {
            if (k == skip)
                continue;
            if (divides(G[k].front().e, f.front().e) &&
                    (! best || G[k].front().c.abs() < best->front().c.abs()))
                best = &G[k];
        }
        if (best) {
            Integer d = best->front().c; // positive for basis elements
            Integer q = f.front().c.divisionAlg(d).first;
            if (! q.isZero()) {
                Exp s = diffExp(f.front().e, best->front().e);
                subtractMultiple(f, q, s, *best, ord);
                continue;
            }
        }
        done.push_back(std::move(f.front()));
        f.erase(f.begin());
    }
    return done;
}

void makeLeadPositive(Poly& f) {
    if (! f.empty() && f.front().c.sign() < 0)
        for (auto& t : f)
            t.c.negate();
}

Poly sPoly(const Poly& f, const Poly& g, const Order& ord) {
    const Integer& a = f.front().c;
    const Integer& b = g.front().c;
    Exp l = lcmExp(f.front().e, g.front().e);
    Integer m = a.lcm(b);
    Integer cf = m;
    cf.divByExact(a);
    Integer cg = m;
    cg.divByExact(b);
    return combine(cf, diffExp(l, f.front().e), f,
        -cg, diffExp(l, g.front().e), g, ord);
}

Poly gPoly(const Poly& f, const Poly& g, const Order& ord) {
    Integer u, v;
    f.front().c.gcdWithCoeffs(g.front().c, u, v);
    Exp l = lcmExp(f.front().e, g.front().e);
    return combine(u, diffExp(l, f.front().e), f,
        v, diffExp(l, g.front().e), g, ord);
}

bool dividesCoeff(const Integer& a, const Integer& b) {
    return (b % a).isZero();
}

/**
 * Strong Buchberger.  Returns a (not necessarily reduced) strong Gröbner
 * basis, with positive leading coefficients.
 */
std::vector<Poly> buchberger(std::vector<Poly> input, const Order& ord,
        const GroebnerOptions& opt) {
    std::vector<Poly> G;
    struct Pair {
        size_t i, j;
        Exp lcm;
    };
    // A heap of pairs, smallest lcm on top (the normal strategy); ties
    // are broken by index so that the computation is deterministic.
    std::vector<Pair> pairs;
    auto later = [&ord](const Pair& x, const Pair& y) {
        int r = ord.cmp(x.lcm, y.lcm);
        if (r)
            return r > 0;
        if (x.j != y.j)
            return x.j > y.j;
        return x.i > y.i;
    };

    auto addElement = [&](Poly h) {
        makeLeadPositive(h);
        size_t k = G.size();
        for (size_t i = 0; i < k; ++i) {
            pairs.push_back({ i, k, lcmExp(G[i].front().e, h.front().e) });
            std::push_heap(pairs.begin(), pairs.end(), later);
        }
        G.push_back(std::move(h));
    };

    for (auto& f : input) {
        topReduce(f, G, ord);
        if (! f.empty())
            addElement(std::move(f));
    }

    size_t processed = 0;
    while (! pairs.empty()) {
        std::pop_heap(pairs.begin(), pairs.end(), later);
        Pair p = std::move(pairs.back());
        pairs.pop_back();

        if (opt.maxPairs && ++processed > opt.maxPairs)
            throw UnsolvedCase("strongGroebnerBasis(): the pair limit "
                "was reached");

        const Integer& a = G[p.i].front().c;
        const Integer& b = G[p.j].front().c;
        std::vector<Poly> todo;
        if (opt.prune) {
            if (coprime(G[p.i].front().e, G[p.j].front().e) &&
                    (a.abs() == 1 || b.abs() == 1))
                continue; // Aichinger, Thm 5.5
            if (dividesCoeff(a, b) || dividesCoeff(b, a))
                todo.push_back(sPoly(G[p.i], G[p.j], ord));
            else
                todo.push_back(gPoly(G[p.i], G[p.j], ord));
        } else {
            todo.push_back(sPoly(G[p.i], G[p.j], ord));
            todo.push_back(gPoly(G[p.i], G[p.j], ord));
        }
        for (Poly& h : todo) {
            topReduce(h, G, ord);
            if (! h.empty()) {
                // Reducing the tail keeps coefficients small; it does not
                // change the leading term.
                makeLeadPositive(h);
                Poly tail(h.begin() + 1, h.end());
                tail = fullReduce(std::move(tail), G, ord);
                h.resize(1);
                for (auto& t : tail)
                    h.push_back(std::move(t));
                addElement(std::move(h));
            }
        }
    }
    return G;
}

/**
 * Turns a strong Gröbner basis into the reduced one.
 */
std::vector<Poly> reduceBasis(std::vector<Poly> G, const Order& ord) {
    for (auto& g : G)
        makeLeadPositive(g);
    // Sort by increasing leading monomial, then increasing lc.
    std::sort(G.begin(), G.end(), [&ord](const Poly& x, const Poly& y) {
        int r = ord.cmp(x.front().e, y.front().e);
        if (r)
            return r < 0;
        return x.front().c < y.front().c;
    });
    // Minimalise: drop g if an earlier kept element strongly divides it.
    std::vector<Poly> M;
    for (auto& g : G) {
        bool redundant = false;
        for (const auto& h : M)
            if (divides(h.front().e, g.front().e) &&
                    dividesCoeff(h.front().c, g.front().c)) {
                redundant = true;
                break;
            }
        if (! redundant)
            M.push_back(std::move(g));
    }
    // A later element can strongly divide an earlier one only if they
    // have the same leading monomial; the sort by lc already handles
    // that.  Now reduce the tails.
    std::vector<Poly> ans;
    ans.reserve(M.size());
    for (size_t k = 0; k < M.size(); ++k) {
        Poly tail(M[k].begin() + 1, M[k].end());
        Poly red = fullReduce(std::move(tail), M, ord);
        Poly g;
        g.reserve(red.size() + 1);
        g.push_back(M[k].front());
        for (auto& t : red)
            g.push_back(std::move(t));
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
    return fromPoly(fullReduce(toPoly(f, ord), G, ord), n);
}

bool isStrongGroebnerBasis(const std::vector<LaurentMV>& basis,
        size_t eliminate) {
    size_t n = commonVariables(basis);
    Order ord(n, std::min(eliminate, n));
    std::vector<Poly> G;
    for (const auto& g : basis)
        if (! g.isZero()) {
            G.push_back(toPoly(g, ord));
            makeLeadPositive(G.back());
        }
    for (size_t j = 0; j < G.size(); ++j)
        for (size_t i = 0; i < j; ++i) {
            Poly s = sPoly(G[i], G[j], ord);
            topReduce(s, G, ord);
            if (! s.empty())
                return false;
            Poly h = gPoly(G[i], G[j], ord);
            topReduce(h, G, ord);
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
        gens.push_back(addVariable(shiftToPolynomial(g)));
    }
    if (gens.empty())
        return;

    // Saturate by t_1 ... t_n: add s t_1 ... t_n - 1 and eliminate s.
    LaurentMV sat(LaurentMV::Exponent(nVars + 1, 1), Integer(1));
    sat.addTerm(LaurentMV::Exponent(nVars + 1, 0), Integer(-1));
    gens.push_back(std::move(sat));

    std::vector<LaurentMV> elim = strongGroebnerBasis(gens, 1, options);
    std::vector<LaurentMV> contracted;
    for (const auto& g : elim) {
        bool hasS = false;
        for (const auto& [e, c] : g.terms())
            if (e[0] != 0) {
                hasS = true;
                break;
            }
        if (hasS)
            continue;
        LaurentMV h(nVars);
        for (const auto& [e, c] : g.terms())
            h.addTerm(LaurentMV::Exponent(e.begin() + 1, e.end()), c);
        contracted.push_back(std::move(h));
    }
    // The s-free part is already a strong Gröbner basis for grevlex on
    // t_1, ..., t_n; recomputing makes it reduced and is cheap.
    basis_ = strongGroebnerBasis(contracted, 0, options);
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
