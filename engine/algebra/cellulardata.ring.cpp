
/**************************************************************************
 *                                                                        *
 *  Regina - A Normal Surface Theory Calculator                           *
 *  Computational Engine                                                  *
 *                                                                        *
 *  Copyright (c) 1999-2025, Ben Burton                                   *
 *  For further details contact Ben Burton (bab@debian.org).              *
 *                                                                        *
 *  This program is free software; you can redistribute it and/or         *
 *  modify it under the terms of the GNU General Public License as        *
 *  published by the Free Software Foundation; either version 2 of the    *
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

/*
 * A presentation of the integral cohomology ring; see
 * CellularData::cohomologyRing() for the method.
 */

#include <map>
#include <sstream>

#include "algebra/cellulardata.h"
#include "algebra/bilinearform.h"
#include "algebra/markedabeliangroup.h"
#include "maths/matrix.h"
#include "maths/vector.h"

namespace regina {

namespace {

using Vec = Vector<Integer>;
using Mono = std::vector<unsigned long>;

/**
 * An echelon basis of a lattice in Z^n: rows with positive leading entries
 * in strictly increasing positions.  Rows are only ever combined by
 * unimodular operations.
 */
class Echelon {
    private:
        size_t n_;
        std::vector<Vec> rows_;

    public:
        explicit Echelon(size_t n) : n_(n) {}

        const std::vector<Vec>& rows() const { return rows_; }

        size_t lead(const Vec& v) const {
            for (size_t i = 0; i < n_; ++i)
                if (! v[i].isZero())
                    return i;
            return n_;
        }

        /**
         * Adds v.  Returns what is left of v once it is reduced to zero in
         * the first n coordinates (v may be longer than n: the remaining
         * coordinates are carried along, which is how kernels are found).
         */
        Vec add(Vec v) {
            size_t r = 0;
            for (size_t p = 0; p < n_; ++p) {
                if (v[p].isZero())
                    continue;
                while (r < rows_.size() && lead(rows_[r]) < p)
                    ++r;
                if (r == rows_.size() || lead(rows_[r]) > p) {
                    if (v[p].sign() < 0)
                        v.negate();
                    rows_.insert(rows_.begin() + r, std::move(v));
                    return Vec(0);
                }
                Vec& b = rows_[r];
                Integer x, y;
                Integer g = b[p].gcdWithCoeffs(v[p], x, y);
                Integer bp = b[p].divExact(g), vp = v[p].divExact(g);
                Vec nb = b * x + v * y;
                Vec nv = v * bp - b * vp;
                b = std::move(nb);
                v = std::move(nv);
            }
            return v;
        }

        /**
         * The coordinates of v in this basis; v must lie in the lattice.
         */
        Vec coords(Vec v) const {
            Vec ans(rows_.size());
            for (size_t r = 0; r < rows_.size(); ++r) {
                size_t p = lead(rows_[r]);
                if (v[p].isZero())
                    continue;
                ans[r] = v[p].divExact(rows_[r][p]);
                v -= rows_[r] * ans[r];
            }
            return ans;
        }

        /**
         * Reduces v modulo the lattice, making each entry at a leading
         * position lie in (-lead/2, lead/2].
         */
        void reduce(Vec& v) const {
            for (const auto& b : rows_) {
                size_t p = lead(b);
                // q is the nearest integer to v[p] / b[p] (with b[p] > 0).
                Integer twice = v[p] * 2 + b[p];
                Integer d = b[p] * 2;
                Integer q = twice / d;
                if (twice.sign() < 0 && ! (twice % d).isZero())
                    q -= 1;
                if (! q.isZero())
                    v -= b * q;
            }
        }
};

/**
 * The quotient Z^n / (span of rels): lifts of a basis that has one element
 * per non-trivial invariant factor, each with its order (0 for infinite).
 */
std::vector<std::pair<Vec, Integer>> quotientBasis(size_t n,
        const std::vector<Vec>& rels) {
    std::vector<std::pair<Vec, Integer>> ans;
    if (n == 0)
        return ans;
    size_t r = rels.size();
    MatrixInt m(std::max<size_t>(r, 1), n);
    for (size_t i = 0; i < r; ++i)
        for (size_t j = 0; j < n; ++j)
            m(i, j) = rels[i][j];
    auto cob = m.makeSmithCoB();
    const MatrixInt& rowBasisInv = cob[1];
    for (size_t i = 0; i < n; ++i) {
        Integer s = (i < m.rows() ? m(i, i) : Integer(0));
        if (s == 1)
            continue;
        Vec lift(n);
        for (size_t j = 0; j < n; ++j)
            lift[j] = rowBasisInv(i, j);
        ans.emplace_back(std::move(lift), s);
    }
    return ans;
}

/** All monomials of degree d in generators of the given degrees. */
void monomials(const std::vector<int>& deg, int d, size_t from, Mono& cur,
        std::vector<Mono>& out) {
    if (d == 0) {
        out.push_back(cur);
        return;
    }
    for (size_t g = from; g < deg.size(); ++g) {
        if (deg[g] > d)
            continue;
        if (deg[g] % 2 == 1 && cur[g] > 0)
            continue;
        ++cur[g];
        monomials(deg, d - deg[g], (deg[g] % 2 ? g + 1 : g), cur, out);
        --cur[g];
    }
}

/**
 * Generator g times the monomial m, both in the ordered-product
 * convention: returns the sign (0 if the product vanishes) and the
 * resulting monomial.
 */
int timesGenerator(const std::vector<int>& deg, size_t g, const Mono& m,
        Mono& out) {
    if (deg[g] % 2 == 1 && m[g] > 0)
        return 0;
    out = m;
    ++out[g];
    if (deg[g] % 2 == 0)
        return 1;
    long passed = 0; // odd generators before g in m
    for (size_t h = 0; h < g; ++h)
        if (deg[h] % 2 == 1)
            passed += long(m[h]);
    return (passed % 2 ? -1 : 1);
}

} // anonymous namespace

const CohomologyRingPresentation* CellularData::cohomologyRing() const {
    if (cohomologyRingCache)
        return (*cohomologyRingCache ? &**cohomologyRingCache : nullptr);
    auto fail = [&]() -> const CohomologyRingPresentation* {
        cohomologyRingCache.emplace(std::nullopt);
        return nullptr;
    };
    bool empty = (tri3 ? tri3->isEmpty() : tri4->isEmpty());
    bool connected = (tri3 ? tri3->isConnected() : tri4->isConnected());
    if (empty || ! connected)
        return fail();

    int n = dimension();
    std::vector<const MarkedAbelianGroup*> h(n + 1, nullptr);
    auto locator = [](int d) {
        return GroupLocator(d, contraVariant, MIX_coord, 0);
    };
    int top = 0;
    for (int d = 1; d <= n; ++d) {
        h[d] = markedGroup(locator(d));
        if (! h[d])
            return fail();
        if (h[d]->snfRank() > 0)
            top = d;
    }
    auto rank = [&](int d) -> size_t {
        return (d >= 1 && d <= top) ? h[d]->snfRank() : 0;
    };
    // The relations of H^d in SNF coordinates: d_i e_i for the torsion.
    auto torsionRels = [&](int d) {
        std::vector<Vec> ans;
        for (size_t i = 0; i < h[d]->countInvariantFactors(); ++i) {
            Vec v(rank(d));
            v[i] = h[d]->invariantFactor(i);
            ans.push_back(std::move(v));
        }
        return ans;
    };

    // Structure constants, fetched as needed: c[{a,b}][i * rank(b) + j]
    // is g_i u g_j in the SNF coordinates of H^(a+b).
    std::map<std::pair<int, int>, std::vector<Vec>> consts;
    bool missing = false;
    auto cup = [&](int a, const Vec& u, int b, const Vec& v) -> Vec {
        int c = a + b;
        if (c > top || rank(a) == 0 || rank(b) == 0)
            return Vec(rank(c));
        auto it = consts.find({a, b});
        if (it == consts.end()) {
            std::vector<Vec> k(rank(a) * rank(b), Vec(rank(c)));
            const BilinearForm* form = bilinearForm(FormLocator(
                cupproductForm, locator(a), locator(b)));
            if (! form)
                missing = true;
            else
                for (const auto& [idx, val] : form->reducedMap())
                    k[idx[0] * rank(b) + idx[1]][idx[2]] = val;
            it = consts.emplace(std::make_pair(a, b), std::move(k)).first;
        }
        Vec ans(rank(c));
        for (size_t i = 0; i < rank(a); ++i) {
            if (u[i].isZero())
                continue;
            for (size_t j = 0; j < rank(b); ++j)
                if (! v[j].isZero())
                    ans += it->second[i * rank(b) + j] * (u[i] * v[j]);
        }
        return ans;
    };
    auto unit = [](size_t len, size_t i) {
        Vec v(len);
        v[i] = 1;
        return v;
    };

    // Generators.
    std::vector<CohomologyRingPresentation::Generator> gens;
    std::vector<int> deg;
    for (int d = 1; d <= top; ++d) {
        std::vector<Vec> rels = torsionRels(d);
        for (int a = 1; a < d; ++a)
            for (size_t i = 0; i < rank(a); ++i)
                for (size_t j = 0; j < rank(d - a); ++j)
                    rels.push_back(cup(a, unit(rank(a), i),
                        d - a, unit(rank(d - a), j)));
        auto basis = quotientBasis(rank(d), rels);
        size_t idx = 0;
        for (auto& [lift, order] : basis) {
            gens.push_back({ d, ++idx, basis.size(), order, lift });
            deg.push_back(d);
        }
    }
    if (missing)
        return fail();

    // Relations, degree by degree.
    int m = (deg.empty() ? 0 : deg.back());
    std::vector<CohomologyRingPresentation::Relation> relations;
    // Kernel generators so far, by degree, as polynomials.
    std::vector<std::vector<std::map<Mono, Integer>>> kernel(top + m + 1);
    std::map<Mono, Vec> value; // monomial -> class in H^(its degree)
    for (int d = 1; d <= top + m; ++d) {
        std::vector<Mono> monos;
        Mono cur(deg.size(), 0);
        monomials(deg, d, 0, cur, monos);
        if (monos.empty())
            continue;
        std::map<Mono, size_t> pos;
        for (size_t i = 0; i < monos.size(); ++i)
            pos[monos[i]] = i;
        size_t M = monos.size(), r = rank(d);

        // The values of the monomials, built from shorter ones.
        if (d <= top)
            for (const Mono& mo : monos) {
                size_t last = deg.size();
                while (last-- > 0)
                    if (mo[last])
                        break;
                Mono rest = mo;
                --rest[last];
                int e = deg[last];
                const Vec& g = gens[last].snf;
                bool restEmpty = (d == e);
                value.insert_or_assign(mo, restEmpty ? g :
                    cup(d - e, value.at(rest), e, g));
            }
        if (missing)
            return fail();

        // K^d: the kernel of Lambda^d -> H^d.
        Echelon ech(r);
        std::vector<Vec> ker;
        for (size_t i = 0; i < M; ++i) {
            Vec v(r + M);
            if (d <= top)
                for (size_t j = 0; j < r; ++j)
                    v[j] = value.at(monos[i])[j];
            v[r + i] = 1;
            Vec left = ech.add(std::move(v));
            if (left.size())
                ker.push_back(std::move(left));
        }
        if (d <= top)
            for (const Vec& t : torsionRels(d)) {
                Vec v(r + M);
                for (size_t j = 0; j < r; ++j)
                    v[j] = t[j];
                Vec left = ech.add(std::move(v));
                if (left.size())
                    ker.push_back(std::move(left));
            }
        Echelon kBasis(M);
        for (const Vec& k : ker) {
            Vec p(M);
            for (size_t i = 0; i < M; ++i)
                p[i] = k[r + i];
            kBasis.add(std::move(p));
        }
        if (kBasis.rows().empty())
            continue;

        // I^d: generators times kernel elements of lower degree.
        Echelon iBasis(M);
        for (size_t g = 0; g < deg.size(); ++g) {
            int e = d - deg[g];
            if (e < 1)
                continue;
            for (const auto& poly : kernel[e]) {
                Vec v(M);
                Mono out;
                for (const auto& [mo, c] : poly) {
                    int sign = timesGenerator(deg, g, mo, out);
                    if (sign)
                        v[pos.at(out)] += (sign > 0 ? c : -c);
                }
                iBasis.add(std::move(v));
            }
        }

        // New relations: lifts of a basis of K^d / I^d.
        std::vector<Vec> iCoords;
        for (const Vec& v : iBasis.rows())
            iCoords.push_back(kBasis.coords(v));
        auto fresh = quotientBasis(kBasis.rows().size(), iCoords);
        Echelon iAndNew = iBasis;
        for (auto& [lift, order] : fresh) {
            Vec poly(M);
            for (size_t k = 0; k < lift.size(); ++k)
                if (! lift[k].isZero())
                    poly += kBasis.rows()[k] * lift[k];
            iAndNew.reduce(poly);
            // Make the first non-zero coefficient positive.
            for (size_t i = 0; i < M; ++i)
                if (! poly[i].isZero()) {
                    if (poly[i].sign() < 0)
                        poly.negate();
                    break;
                }
            CohomologyRingPresentation::Relation rel{ d, {} };
            for (size_t i = 0; i < M; ++i)
                if (! poly[i].isZero())
                    rel.terms.emplace_back(monos[i], poly[i]);
            relations.push_back(std::move(rel));
            iAndNew.add(poly);
        }

        // Everything in K^d generates the next degrees' I.
        for (const Vec& k : kBasis.rows()) {
            std::map<Mono, Integer> poly;
            for (size_t i = 0; i < M; ++i)
                if (! k[i].isZero())
                    poly[monos[i]] = k[i];
            kernel[d].push_back(std::move(poly));
        }
    }

    cohomologyRingCache.emplace(CohomologyRingPresentation(
        std::move(gens), std::move(relations)));
    return &**cohomologyRingCache;
}

namespace {
    enum class Style { TeX, HTML, Plain };

    // Letters for the generators of one degree, in order: x, y, z, then
    // the rest of the alphabet.
    constexpr const char* genLetters = "xyzabcdefghijklmnopqrstuvw";

    std::string genName(const CohomologyRingPresentation::Generator& g,
            Style s) {
        // Generators of degree d are x_d, y_d, z_d, a_d, ...; a degree
        // with more than 26 generators uses x_{d,1}, x_{d,2}, ... instead.
        bool letters = (g.ofDegree <= 26);
        char letter = (letters ? genLetters[g.index - 1] : 'x');
        std::string sub = std::to_string(g.degree);
        if (! letters)
            sub += "," + std::to_string(g.index);
        std::ostringstream out;
        switch (s) {
            case Style::TeX: out << letter << "_{" << sub << "}"; break;
            case Style::HTML: out << letter << "<sub>" << sub << "</sub>";
                break;
            case Style::Plain:
                out << letter << g.degree;
                if (! letters)
                    out << "_" << g.index;
                break;
        }
        return out.str();
    }

    std::string power(unsigned long e, Style s) {
        if (e == 1)
            return "";
        switch (s) {
            case Style::TeX: return "^{" + std::to_string(e) + "}";
            case Style::HTML: return "<sup>" + std::to_string(e) + "</sup>";
            default: return "^" + std::to_string(e);
        }
    }

    std::string render(const CohomologyRingPresentation& p, Style s) {
        const auto& gens = p.generators();
        std::string Z = (s == Style::TeX ? "\\mathbb{Z}" :
            s == Style::HTML ? "&#8484;" : "Z");
        std::string sep = (s == Style::TeX ? ",\\ " : ", ");
        std::ostringstream out;
        if (gens.empty())
            return Z;

        // The free graded-commutative ring: a polynomial ring on the
        // even generators, tensored with an exterior algebra on the odd
        // ones (which anticommute and square to zero).
        std::string evens, odds;
        for (const auto& g : gens) {
            std::string& list = (g.degree % 2 ? odds : evens);
            if (! list.empty())
                list += sep;
            list += genName(g, s);
        }
        std::string lambda = (s == Style::TeX ? "\\Lambda_{\\mathbb{Z}}" :
            s == Style::HTML ? "&Lambda;<sub>&#8484;</sub>" : "Lambda_Z");
        std::string tensor = (s == Style::TeX ? " \\otimes " :
            s == Style::HTML ? " &otimes; " : " (x) ");
        std::string base;
        if (! evens.empty())
            base = Z + "[" + evens + "]";
        if (! odds.empty())
            base += (evens.empty() ? "" : tensor) + lambda + "[" + odds + "]";
        bool both = ! (evens.empty() || odds.empty());
        if (both && ! p.relations().empty())
            out << "(" << base << ")";
        else
            out << base;

        if (! p.relations().empty()) {
            out << "/(";
            bool firstRel = true;
            for (const auto& rel : p.relations()) {
                if (! firstRel)
                    out << sep;
                firstRel = false;
                bool firstTerm = true;
                for (const auto& [mono, c] : rel.terms) {
                    Integer a = c.abs();
                    if (! firstTerm)
                        out << (c.sign() < 0 ? " - " : " + ");
                    else if (c.sign() < 0)
                        out << (s == Style::HTML ? "&minus;" : "-");
                    firstTerm = false;
                    if (a != 1)
                        out << a.str();
                    for (size_t g = 0; g < mono.size(); ++g)
                        if (mono[g])
                            out << genName(gens[g], s) << power(mono[g], s);
                }
            }
            out << ")";
        }
        // Degrees.
        out << (s == Style::TeX ? ",\\quad " : s == Style::HTML ?
            ", &nbsp; " : ", ");
        // Group generators by degree: |x_{2}| = 2, |x_{3,1}| = |x_{3,2}| = 3.
        for (size_t i = 0; i < gens.size(); ) {
            size_t j = i;
            while (j < gens.size() && gens[j].degree == gens[i].degree)
                ++j;
            if (i)
                out << sep;
            for (size_t k = i; k < j; ++k)
                out << "|" << genName(gens[k], s) <<
                    (s == Style::HTML ? "|&nbsp;=&nbsp;" : "| = ");
            out << gens[i].degree;
            i = j;
        }
        std::string ans = out.str();
        if (s == Style::HTML) {
            // Use a real minus sign inside relations.
            std::string fixed;
            for (size_t k = 0; k < ans.size(); ++k) {
                if (ans.compare(k, 3, " - ") == 0) {
                    fixed += " &minus; ";
                    k += 2;
                } else
                    fixed += ans[k];
            }
            ans = fixed;
        }
        return ans;
    }
}

std::string CohomologyRingPresentation::tex() const {
    return render(*this, Style::TeX);
}

std::string CohomologyRingPresentation::html() const {
    return render(*this, Style::HTML);
}

std::string CohomologyRingPresentation::str() const {
    return render(*this, Style::Plain);
}

} // namespace regina
