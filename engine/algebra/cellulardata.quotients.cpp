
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

/*! \file algebra/cellulardata.quotients.cpp
 *  \brief Homomorphisms from the fundamental group onto small finite
 *  groups (dihedral, symmetric, alternating and 2x2 linear groups), for
 *  building covering spaces.  See CellularData::finiteQuotients().
 *
 *  Each group G is stored as the list of its elements, as permutations
 *  of the points of its natural action, composed left to right (p then
 *  q sends i to q[p[i]]), as the representations of CellularData are.
 *  The search fixes the image of the first generator to one element of
 *  each conjugacy class, runs through the images of the others with the
 *  relations checked as soon as their generators are all assigned, keeps
 *  the homomorphisms that are onto, and removes conjugates by a
 *  canonical form (the least conjugate tuple of element indices).
 */

#include <algorithm>
#include <map>
#include <numeric>
#include <optional>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>

#include "algebra/cellulardata.h"
#include "algebra/grouppresentation.h"
#include "algebra/homgrouppresentation.h"
#include "utilities/exception.h"

namespace regina {

namespace {
    using SmallPerm = std::vector<unsigned short>;

    constexpr size_t maxGroupOrder = 50000;

    SmallPerm compose(const SmallPerm& p, const SmallPerm& q) {
        SmallPerm ans(p.size());
        for (size_t i = 0; i < p.size(); ++i)
            ans[i] = q[p[i]];
        return ans;
    }

    SmallPerm inverse(const SmallPerm& p) {
        SmallPerm ans(p.size());
        for (size_t i = 0; i < p.size(); ++i)
            ans[p[i]] = static_cast<unsigned short>(i);
        return ans;
    }

    struct PermHash {
        size_t operator()(const SmallPerm& p) const {
            size_t h = 1469598103934665603ULL;
            for (auto x : p)
                h = (h ^ x) * 1099511628211ULL;
            return h;
        }
    };

    /**
     * A finite group of permutations, with its elements listed.
     */
    class PermGroup {
        public:
            std::string name;
            size_t degree = 0;
            std::vector<SmallPerm> elts;
            std::unordered_map<SmallPerm, size_t, PermHash> index;
            std::vector<size_t> gens; // a generating set (element indices)
            size_t identity = 0;

            size_t add(SmallPerm p) {
                auto [it, inserted] = index.try_emplace(p, elts.size());
                if (inserted) {
                    if (elts.size() >= maxGroupOrder)
                        throw InvalidArgument("finiteQuotients(): the "
                            "group has more than 50000 elements");
                    elts.push_back(std::move(p));
                }
                return it->second;
            }
            size_t mult(size_t a, size_t b) const {
                return index.at(compose(elts[a], elts[b]));
            }

            // Fills elts with the group generated by g.
            void generate(const std::vector<SmallPerm>& g) {
                SmallPerm id(degree);
                std::iota(id.begin(), id.end(), 0);
                identity = add(id);
                for (const auto& x : g)
                    gens.push_back(add(x));
                for (size_t i = 0; i < elts.size(); ++i)
                    for (size_t j : gens) {
                        SmallPerm p = compose(elts[i], elts[j]);
                        add(std::move(p));
                    }
            }

            // Fills elts with the given elements (a whole group), and
            // finds a small generating set.
            void fromElements(const std::vector<SmallPerm>& all) {
                SmallPerm id(degree);
                std::iota(id.begin(), id.end(), 0);
                identity = add(id);
                for (const auto& p : all)
                    add(p);
                // Greedy generating set: add an element outside the
                // subgroup generated so far, until it is everything.
                std::vector<char> in(elts.size(), 0);
                in[identity] = 1;
                size_t count = 1;
                for (size_t c = 0; c < elts.size() && count < elts.size();
                        ++c) {
                    if (in[c])
                        continue;
                    gens.push_back(c);
                    std::vector<size_t> sub;
                    for (size_t i = 0; i < elts.size(); ++i)
                        if (in[i])
                            sub.push_back(i);
                    for (size_t q = 0; q < sub.size(); ++q)
                        for (size_t j : gens) {
                            size_t x = mult(sub[q], j);
                            if (! in[x]) {
                                in[x] = 1;
                                sub.push_back(x);
                            }
                        }
                    count = sub.size();
                }
            }

            // Does the subgroup generated by these elements have order
            // |G|?
            bool generates(const std::vector<size_t>& g) const {
                std::vector<char> in(elts.size(), 0);
                in[identity] = 1;
                std::vector<size_t> sub { identity };
                for (size_t q = 0; q < sub.size(); ++q)
                    for (size_t j : g) {
                        size_t x = mult(sub[q], j);
                        if (! in[x]) {
                            in[x] = 1;
                            sub.push_back(x);
                        }
                    }
                return sub.size() == elts.size();
            }

            // One element from each conjugacy class.
            std::vector<size_t> classReps() const {
                std::vector<char> seen(elts.size(), 0);
                std::vector<size_t> ans;
                std::vector<SmallPerm> ginv;
                for (size_t j : gens)
                    ginv.push_back(inverse(elts[j]));
                for (size_t x = 0; x < elts.size(); ++x) {
                    if (seen[x])
                        continue;
                    ans.push_back(x);
                    seen[x] = 1;
                    std::vector<size_t> orbit { x };
                    for (size_t q = 0; q < orbit.size(); ++q)
                        for (size_t k = 0; k < gens.size(); ++k) {
                            size_t y = index.at(compose(compose(ginv[k],
                                elts[orbit[q]]), elts[gens[k]]));
                            if (! seen[y]) {
                                seen[y] = 1;
                                orbit.push_back(y);
                            }
                        }
                }
                return ans;
            }
    };

    // ------------------------------------------------------------------
    // Finite fields and the 2x2 linear groups
    // ------------------------------------------------------------------

    /**
     * The field F_q, q = p^k, with elements 0, ..., q-1 read as
     * polynomials in base p (digit i is the coefficient of x^i).
     */
    struct Field {
        unsigned long q = 0, p = 0, k = 0;
        std::vector<std::vector<unsigned>> addT, mulT;

        explicit Field(unsigned long order) {
            q = order;
            for (p = 2; p <= q; ++p)
                if (q % p == 0)
                    break;
            unsigned long r = q;
            k = 0;
            while (r % p == 0) {
                r /= p;
                ++k;
            }
            if (r != 1)
                throw InvalidArgument("finiteQuotients(): q must be a "
                    "prime power");
            addT.assign(q, std::vector<unsigned>(q));
            for (unsigned long a = 0; a < q; ++a)
                for (unsigned long b = 0; b < q; ++b) {
                    unsigned long x = a, y = b, ans = 0, place = 1;
                    for (unsigned long i = 0; i < k; ++i) {
                        ans += ((x % p + y % p) % p) * place;
                        x /= p;
                        y /= p;
                        place *= p;
                    }
                    addT[a][b] = unsigned(ans);
                }
            // Try monic polynomials f of degree k until multiplication
            // mod f has no zero divisors.
            for (unsigned long low = 0; low < q; ++low) {
                if (buildMult(low))
                    return;
            }
            throw ImpossibleScenario("finiteQuotients(): no irreducible "
                "polynomial found");
        }

        // Multiplication modulo x^k + (the polynomial with digits low);
        // returns false if this has zero divisors.
        bool buildMult(unsigned long low) {
            std::vector<unsigned long> f(k);
            for (unsigned long i = 0, x = low; i < k; ++i, x /= p)
                f[i] = x % p;
            mulT.assign(q, std::vector<unsigned>(q));
            for (unsigned long a = 0; a < q; ++a)
                for (unsigned long b = 0; b < q; ++b) {
                    std::vector<unsigned long> A(k), B(k), C(2 * k, 0);
                    for (unsigned long i = 0, x = a, y = b; i < k;
                            ++i, x /= p, y /= p) {
                        A[i] = x % p;
                        B[i] = y % p;
                    }
                    for (unsigned long i = 0; i < k; ++i)
                        for (unsigned long j = 0; j < k; ++j)
                            C[i + j] = (C[i + j] + A[i] * B[j]) % p;
                    // Reduce: x^k = -f.
                    for (unsigned long d = 2 * k - 1; d >= k; --d) {
                        unsigned long c = C[d];
                        C[d] = 0;
                        for (unsigned long i = 0; i < k; ++i)
                            C[d - k + i] = (C[d - k + i] + (p - f[i]) * c)
                                % p;
                        if (d == k)
                            break;
                    }
                    unsigned long ans = 0;
                    for (unsigned long i = k; i-- > 0; )
                        ans = ans * p + C[i];
                    if (a && b && ! ans)
                        return false;
                    mulT[a][b] = unsigned(ans);
                }
            return true;
        }

        unsigned add(unsigned a, unsigned b) const { return addT[a][b]; }
        unsigned mul(unsigned a, unsigned b) const { return mulT[a][b]; }
        unsigned neg(unsigned a) const {
            for (unsigned b = 0; b < q; ++b)
                if (addT[a][b] == 0)
                    return b;
            return 0;
        }
        unsigned inv(unsigned a) const {
            for (unsigned b = 1; b < q; ++b)
                if (mulT[a][b] == 1)
                    return b;
            return 0;
        }
    };

    enum class Linear { PSL, SL, PGL, GL };

    PermGroup linearGroup(Linear type, unsigned long q) {
        if (q < 2)
            throw InvalidArgument("finiteQuotients(): q must be at least 2");
        // |GL(2,q)| = (q^2-1)(q^2-q); refuse large groups before
        // listing them.
        unsigned long glOrder = (q * q - 1) * (q * q - q);
        unsigned long order = glOrder;
        if (type == Linear::SL || type == Linear::PGL)
            order = glOrder / (q - 1);
        if (type == Linear::PSL)
            order = glOrder / (q - 1) / (q % 2 ? 2 : 1);
        if (q > 256 || order > maxGroupOrder)
            throw InvalidArgument("finiteQuotients(): the group has more "
                "than 50000 elements");
        Field F(q);
        bool projective = (type == Linear::PSL || type == Linear::PGL);
        bool special = (type == Linear::PSL || type == Linear::SL);

        // The points: non-zero vectors (x, y), as x + q y - 1, or the
        // projective line: [x : 1] as x, and [1 : 0] as q.
        auto vecIndex = [&](unsigned x, unsigned y) -> unsigned short {
            if (! projective)
                return static_cast<unsigned short>(x + q * y - 1);
            if (y == 0)
                return static_cast<unsigned short>(q);
            return static_cast<unsigned short>(F.mul(x, F.inv(y)));
        };
        std::vector<std::pair<unsigned, unsigned>> pts;
        if (projective) {
            for (unsigned x = 0; x < q; ++x)
                pts.push_back({ x, 1 });
            pts.push_back({ 1, 0 });
        } else {
            for (unsigned long v = 1; v < q * q; ++v)
                pts.push_back({ unsigned(v % q), unsigned(v / q) });
        }

        PermGroup G;
        G.degree = pts.size();
        const char* names[] = { "PSL", "SL", "PGL", "GL" };
        G.name = std::string(names[int(type)]) + "(2," +
            std::to_string(q) + ")";
        std::vector<SmallPerm> all;
        for (unsigned a = 0; a < q; ++a)
            for (unsigned b = 0; b < q; ++b)
                for (unsigned c = 0; c < q; ++c)
                    for (unsigned d = 0; d < q; ++d) {
                        unsigned det = F.add(F.mul(a, d),
                            F.neg(F.mul(b, c)));
                        if (det == 0 || (special && det != 1))
                            continue;
                        // Row vectors: (x, y) -> (x a + y c, x b + y d).
                        SmallPerm perm(pts.size());
                        for (size_t i = 0; i < pts.size(); ++i) {
                            auto [x, y] = pts[i];
                            perm[i] = vecIndex(
                                F.add(F.mul(x, a), F.mul(y, c)),
                                F.add(F.mul(x, b), F.mul(y, d)));
                        }
                        all.push_back(std::move(perm));
                    }
        G.fromElements(all);
        return G;
    }

    PermGroup finiteGroup(CellularData::finite_group_type type,
            unsigned long n) {
        PermGroup G;
        switch (type) {
            case CellularData::dihedral_group: {
                if (n < 3 || 2 * n > maxGroupOrder)
                    throw InvalidArgument("finiteQuotients(): the dihedral "
                        "group needs 3 <= n <= 25000");
                G.degree = n;
                G.name = "D" + std::to_string(n) + " (order " +
                    std::to_string(2 * n) + ")";
                SmallPerm r(n), s(n);
                for (unsigned long i = 0; i < n; ++i) {
                    r[i] = static_cast<unsigned short>((i + 1) % n);
                    s[i] = static_cast<unsigned short>((n - i) % n);
                }
                G.generate({ r, s });
                return G;
            }
            case CellularData::symmetric_group:
            case CellularData::alternating_group: {
                bool alt = (type == CellularData::alternating_group);
                if (n < (alt ? 3 : 2) || n > 8)
                    throw InvalidArgument(alt ?
                        "finiteQuotients(): A_n needs 3 <= n <= 8" :
                        "finiteQuotients(): S_n needs 2 <= n <= 8");
                G.degree = n;
                G.name = std::string(alt ? "A" : "S") + std::to_string(n);
                std::vector<SmallPerm> gens;
                if (alt) {
                    for (unsigned long i = 2; i < n; ++i) {
                        SmallPerm c(n);
                        std::iota(c.begin(), c.end(), 0);
                        c[0] = 1;
                        c[1] = static_cast<unsigned short>(i);
                        c[i] = 0;
                        gens.push_back(std::move(c));
                    }
                } else {
                    SmallPerm t(n), c(n);
                    std::iota(t.begin(), t.end(), 0);
                    std::swap(t[0], t[1]);
                    for (unsigned long i = 0; i < n; ++i)
                        c[i] = static_cast<unsigned short>((i + 1) % n);
                    gens = { t, c };
                }
                G.generate(gens);
                return G;
            }
            case CellularData::PSL2_group:
                return linearGroup(Linear::PSL, n);
            case CellularData::SL2_group:
                return linearGroup(Linear::SL, n);
            case CellularData::PGL2_group:
                return linearGroup(Linear::PGL, n);
            case CellularData::GL2_group:
                return linearGroup(Linear::GL, n);
        }
        throw InvalidArgument("finiteQuotients(): unknown group type");
    }
} // anonymous namespace

std::vector<CellularData::FiniteQuotient> CellularData::finiteQuotients(
        const GroupPresLocator& g, finite_group_type type,
        unsigned long n) const {
    if (g.sub_man != whole_manifold || (g.hcs != STD_coord &&
            g.hcs != DUAL_coord && g.hcs != MIX_coord))
        throw InvalidArgument("finiteQuotients(): the locator must "
            "describe the fundamental group of the whole manifold in "
            "STD_coord, DUAL_coord or MIX_coord");
    const GroupPresentation* P = groupPresentation(g);
    if (! P)
        throw InvalidArgument("finiteQuotients(): the manifold must be "
            "non-empty and connected, and the corner valid");
    PermGroup G = finiteGroup(type, n);
    size_t order = G.elts.size();

    // Search on a simplified copy; iso maps P's generators to words in Q.
    GroupPresentation Q(*P);
    std::optional<HomGroupPresentation> iso = Q.simplify();
    size_t k = Q.countGenerators();
    std::vector<FiniteQuotient> ans;
    if (k == 0)
        return ans; // Only the trivial group is a quotient.

    // Each relation is checked once its largest generator is assigned.
    std::vector<std::vector<const GroupExpression*>> relsAt(k);
    for (const auto& r : Q.relations()) {
        if (r.terms().empty())
            continue;
        size_t top = 0;
        for (const auto& t : r.terms())
            top = std::max<size_t>(top, t.generator);
        relsAt[top].push_back(&r);
    }
    std::vector<size_t> invIdx(order);
    for (size_t i = 0; i < order; ++i)
        invIdx[i] = G.index.at(inverse(G.elts[i]));
    auto holds = [&](const GroupExpression& r,
            const std::vector<size_t>& img) {
        size_t x = G.identity;
        for (const auto& t : r.terms()) {
            size_t y = (t.exponent > 0 ? img[t.generator] :
                invIdx[img[t.generator]]);
            long e = (t.exponent > 0 ? t.exponent : -t.exponent);
            for (long i = 0; i < e; ++i)
                x = G.mult(x, y);
        }
        return x == G.identity;
    };

    std::vector<size_t> reps = G.classReps();
    std::set<std::vector<size_t>> found;
    std::vector<std::vector<size_t>> homs;
    std::vector<size_t> img(k, 0);
    // Iterative backtracking over the images of generators 1, ..., k-1.
    for (size_t first : reps) {
        img[0] = first;
        bool ok = true;
        for (const auto* r : relsAt[0])
            if (! holds(*r, img)) {
                ok = false;
                break;
            }
        if (! ok)
            continue;
        std::vector<size_t> next(k, 0);
        size_t level = 1;
        if (k == 1)
            level = 1;
        while (true) {
            if (level == k) {
                // A homomorphism; keep it if onto and new.
                if (G.generates(img)) {
                    std::vector<size_t> best = img;
                    for (size_t h = 0; h < order; ++h) {
                        std::vector<size_t> c(k);
                        for (size_t i = 0; i < k; ++i)
                            c[i] = G.mult(G.mult(invIdx[h], img[i]), h);
                        if (c < best)
                            best = std::move(c);
                    }
                    if (found.insert(best).second)
                        homs.push_back(img);
                }
                --level;
                if (level == 0)
                    break;
                continue;
            }
            if (next[level] == order) {
                next[level] = 0;
                --level;
                if (level == 0)
                    break;
                continue;
            }
            img[level] = next[level]++;
            bool good = true;
            for (const auto* r : relsAt[level])
                if (! holds(*r, img)) {
                    good = false;
                    break;
                }
            if (good)
                ++level;
        }
    }

    // Pull back to P and write out the representations.
    for (const auto& h : homs) {
        FiniteQuotient fq;
        fq.group = G.name;
        fq.order = order;
        for (size_t x = 0; x < P->countGenerators(); ++x) {
            GroupExpression w;
            if (iso)
                w = iso->evaluate(x);
            else
                w.addTermLast(x, 1);
            size_t e = G.identity;
            for (const auto& t : w.terms()) {
                size_t y = (t.exponent > 0 ? h[t.generator] :
                    invIdx[h[t.generator]]);
                long m = (t.exponent > 0 ? t.exponent : -t.exponent);
                for (long i = 0; i < m; ++i)
                    e = G.mult(e, y);
            }
            const SmallPerm& p = G.elts[e];
            fq.representation.emplace_back(p.begin(), p.end());
            std::vector<unsigned long> reg(order);
            for (size_t a = 0; a < order; ++a)
                reg[a] = G.mult(a, e);
            fq.regularRepresentation.push_back(std::move(reg));
        }
        ans.push_back(std::move(fq));
    }
    return ans;
}

} // namespace regina
