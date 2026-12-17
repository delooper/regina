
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
 * Wordles for DUAL_coord, and the homology of covering spaces.
 *
 * We use the maximal tree in the dual 1-skeleton and the generators of
 * groupPresentation(GroupPresLocator(whole_manifold, 0)): every interior
 * facet F not in the tree is the generator pi1Lookup(F), oriented from
 * F->embedding(0) to F->embedding(1).  That presentation is
 * coverPresentation().
 *
 * Lift every top simplex s to the universal cover along the tree, giving
 * s~.  For a dual cell D(sigma), which is the union of the cubes
 * C(sigma, s) over the embeddings of sigma in top simplices s, we choose
 * the lift that contains the cube over the first embedding inside s~;
 * walking around the link of sigma then puts the cube over the embedding
 * e in the translate h_e . s~ for a word h_e (a path in the dual
 * 1-skeleton).  In the boundary of this lift, each appearance of a face
 * D(sigma') is the translate (h_e h'_e'^-1) . D(sigma')~, where e' is the
 * embedding of sigma' that shares the simplex of e.  Appearances are told
 * apart geometrically (two face cubes belong to the same appearance if
 * they are glued along a facet), so no word problem needs to be solved.
 *
 * These translates, read backwards to match the convention of
 * groupPresentation() (which prepends each generator as it walks), are
 * stored as the "trans" field (the wordle) of the
 * DUAL_coord chain complex in genCC, which therefore describes the
 * cellular chain complex of the universal cover as a complex of free
 * Z[pi1]-modules.  For a permutation representation of pi1, the chain
 * complex of the corresponding cover replaces each wordle by its
 * permutation matrix.
 */

#include <algorithm>
#include <map>
#include <memory>
#include <numeric>
#include <vector>

#include "algebra/abeliangroup.h"
#include "algebra/cellulardata.h"
#include "algebra/cellulardata-cubes.h"
#include "triangulation/dim3.h"
#include "triangulation/dim4.h"
#include "utilities/exception.h"

namespace regina {

namespace {

using namespace cubes;

long posInSorted(const std::vector<unsigned long>& v, unsigned long x) {
    auto it = std::lower_bound(v.begin(), v.end(), x);
    return (it != v.end() && *it == x) ? long(it - v.begin()) : -1;
}

[[noreturn]] void fail(const char* msg) {
    throw ImpossibleScenario(std::string("CellularData wordles: ") + msg);
}

/**
 * Applies a permutation (given by its images) to a bitmask.
 */
template <int n>
unsigned applyToMask(const Perm<n + 1>& g, unsigned mask) {
    unsigned ans = 0;
    for (int i = 0; i <= n; ++i)
        if (mask & (1u << i))
            ans |= (1u << g[i]);
    return ans;
}

/**
 * The word read backwards.  Paths are built here in the order they are
 * walked, whereas groupPresentation() and the original DUAL_coord wordles
 * prepend each new generator; reversing converts between the two.
 */
GroupExpression reversed(const GroupExpression& w) {
    GroupExpression ans;
    for (const auto& t : w.terms())
        ans.addTermFirst(t.generator, t.exponent);
    return ans;
}

struct UnionFind {
    std::vector<size_t> parent;
    explicit UnionFind(size_t k) : parent(k) {
        std::iota(parent.begin(), parent.end(), 0);
    }
    size_t find(size_t x) {
        while (parent[x] != x)
            x = parent[x] = parent[parent[x]];
        return x;
    }
    void join(size_t a, size_t b) {
        parent[find(a)] = find(b);
    }
};

/**
 * The embeddings of an interior face sigma in the top simplices, with the
 * words h_e placing each cube in the lift of D(sigma).
 */
template <int n>
struct DualLift {
    std::vector<const Simplex<n>*> simp;
    std::vector<unsigned> mask;
    std::vector<GroupExpression> h;
    std::map<std::pair<size_t, unsigned>, size_t> lookup;

    long find(const Simplex<n>* s, unsigned T) const {
        auto it = lookup.find({ s->index(), T });
        return (it == lookup.end() ? -1 : long(it->second));
    }
};

} // anonymous namespace

template <int n>
void CellularData::fillDualWordles(const Triangulation<n>& tri) {
    MixCubes<n> mc(nicIx);
    const unsigned ALL = (1u << (n + 1)) - 1;

    // The word for crossing facet a of simplex s, using the maximal tree
    // and the generators of groupPresentation(whole_manifold): a facet not
    // in the tree is a generator, oriented from embedding(0) to
    // embedding(1).
    auto cross = [&](const Simplex<n>* s, int a) {
        GroupExpression w;
        auto F = s->template face<n - 1>(a);
        if (! F->isBoundary() && ! inMaximalTree(F)) {
            const auto& e0 = F->embedding(0);
            bool forward = (e0.simplex() == s && e0.face() == a);
            w.addTermLast(pi1Lookup(F), forward ? 1 : -1);
        }
        return w;
    };

    // --- Lifts of the interior dual cells. ---
    // lift[k][J] for the dual k-cell J, i.e., the face dcIx[k][J].
    std::vector<std::vector<DualLift<n>>> lift(n + 1);
    for (int k = 0; k <= n; ++k) {
        int d = n - k;
        lift[k].resize(dcIx[k].size());
        for (size_t J = 0; J < dcIx[k].size(); ++J) {
            DualLift<n>& L = lift[k][J];
            auto add = [&](const Simplex<n>* s, unsigned T) {
                L.lookup[{ s->index(), T }] = L.simp.size();
                L.simp.push_back(s);
                L.mask.push_back(T);
            };
            dispatch<n>(d, [&](auto dc) {
                constexpr int dd = decltype(dc)::value;
                if constexpr (dd == n) {
                    add(tri.simplex(dcIx[k][J]), ALL);
                } else {
                    for (const auto& emb :
                            *tri.template face<dd>(dcIx[k][J])) {
                        unsigned T = 0;
                        for (int j = 0; j <= dd; ++j)
                            T |= (1u << emb.vertices()[j]);
                        add(emb.simplex(), T);
                    }
                }
            });
            // breadth-first search around the link of sigma
            L.h.assign(L.simp.size(), GroupExpression());
            std::vector<char> done(L.simp.size(), 0);
            std::vector<size_t> queue{ 0 };
            done[0] = 1;
            for (size_t head = 0; head < queue.size(); ++head) {
                size_t e = queue[head];
                for (int a = 0; a <= n; ++a) {
                    if (L.mask[e] & (1u << a))
                        continue;
                    const Simplex<n>* t = L.simp[e]->adjacentSimplex(a);
                    if (! t)
                        fail("an interior dual cell meets the boundary");
                    long e2 = L.find(t, applyToMask<n>(
                        L.simp[e]->adjacentGluing(a), L.mask[e]));
                    if (e2 < 0)
                        fail("a neighbouring embedding is missing");
                    if (done[e2])
                        continue;
                    done[e2] = 1;
                    L.h[e2] = L.h[e];
                    L.h[e2].addTermsLast(cross(L.simp[e], a));
                    L.h[e2].simplify();
                    queue.push_back(e2);
                }
            }
            if (queue.size() != L.simp.size())
                fail("the link of an interior face is disconnected");
        }
    }

    // --- The wordled boundary maps. ---
    for (int k = 1; k <= n; ++k) {
        const MatrixInt& B = *integerChainComplex(
            ChainComplexLocator(k, MIX_coord));
        const MatrixInt& dm = *dmCM[k];
        const MatrixInt& dmLow = *dmCM[k - 1];
        const MatrixInt& oldD = *integerChainComplex(
            ChainComplexLocator(k, DUAL_coord));
        auto cc = std::make_unique<ccMapType>(2);
        MatrixInt check(oldD.rows(), oldD.columns());

        for (size_t J = 0; J < dcIx[k].size(); ++J) {
            const DualLift<n>& L = lift[k][J];
            size_t E = L.simp.size();
            // contributions are indexed by (embedding e, vertex x)
            auto id = [&](size_t e, int x) { return e * (n + 1) + x; };
            UnionFind uf(E * (n + 1));
            for (size_t e = 0; e < E; ++e)
                for (int a = 0; a <= n; ++a) {
                    if (L.mask[e] & (1u << a))
                        continue;
                    Perm<n + 1> g = L.simp[e]->adjacentGluing(a);
                    long e2 = L.find(L.simp[e]->adjacentSimplex(a),
                        applyToMask<n>(g, L.mask[e]));
                    for (int x = 0; x <= n; ++x)
                        if (! (L.mask[e] & (1u << x)) && x != a)
                            uf.join(id(e, x), id(e2, g[x]));
                }

            struct Appearance {
                long target { -1 };
                long kappa { 0 };
                GroupExpression trans;
                size_t size { 0 };
            };
            std::map<size_t, Appearance> classes;
            for (size_t e = 0; e < E; ++e) {
                unsigned long ce;
                int fs;
                mc.cell(L.simp[e], L.mask[e], ALL, ce, fs);
                long xe = dm(ce, J).safeValue<long>();
                if (xe != 1 && xe != -1)
                    fail("a dual cell does not match DUAL_coord");
                for (int x = 0; x <= n; ++x) {
                    if (L.mask[e] & (1u << x))
                        continue;
                    unsigned T2 = L.mask[e] | (1u << x);
                    unsigned long r;
                    mc.cell(L.simp[e], T2, ALL, r, fs);
                    size_t fidx;
                    MixCubes<n>::faceOf(L.simp[e], T2, fidx);
                    long J2 = posInSorted(dcIx[k - 1], fidx);
                    if (J2 < 0)
                        fail("a face of an interior dual cell is not "
                            "interior");
                    const DualLift<n>& L2 = lift[k - 1][J2];
                    long e2 = L2.find(L.simp[e], T2);
                    long y = dmLow(r, J2).safeValue<long>();
                    long kap = B(r, ce).safeValue<long>() * xe * y;
                    if (e2 < 0 || (kap != 1 && kap != -1))
                        fail("unexpected incidence in a dual cell");
                    Appearance& app = classes[uf.find(id(e, x))];
                    if (app.size == 0) {
                        app.target = J2;
                        app.kappa = kap;
                        GroupExpression path = L.h[e];
                        path.addTermsLast(L2.h[e2].inverse());
                        path.simplify();
                        app.trans = reversed(path);
                    } else if (app.target != J2 || app.kappa != kap)
                        fail("inconsistent appearance of a face");
                    ++app.size;
                }
            }
            unsigned long slot = 0;
            for (auto& [root, app] : classes) {
                if (app.size != lift[k - 1][app.target].simp.size())
                    fail("an appearance of a face is incomplete");
                check(app.target, J) += app.kappa;
                cc->setEntry(MultiIndex<unsigned long>(J, slot++),
                    coverFacetData(app.target, app.kappa, app.trans));
            }
        }
        if (check != oldD)
            fail("the wordled complex does not match DUAL_coord");
        genCC[ChainComplexLocator(k, DUAL_coord)] = std::move(cc);
    }
}

void CellularData::fillDualWordles() {
    if (tri3)
        fillDualWordles<3>(*tri3);
    else
        fillDualWordles<4>(*tri4);
}

const GroupPresentation& CellularData::coverPresentation() const {
    return *groupPresentation(GroupPresLocator(whole_manifold, 0));
}

long CellularData::coverGenerator(unsigned long facet) const {
    if (tri3) {
        if (facet >= tri3->countTriangles())
            throw InvalidArgument("coverGenerator(): no such triangle");
        const Face<3, 2>* F = tri3->triangle(facet);
        return (F->isBoundary() || inMaximalTree(F)) ? -1 :
            long(pi1Lookup(F));
    } else {
        if (facet >= tri4->countTetrahedra())
            throw InvalidArgument("coverGenerator(): no such tetrahedron");
        const Face<4, 3>* F = tri4->tetrahedron(facet);
        return (F->isBoundary() || inMaximalTree(F)) ? -1 :
            long(pi1Lookup(F));
    }
}

std::vector<AbelianGroup> CellularData::coverHomology(
        const std::vector<std::vector<unsigned long>>& rep) const {
    const GroupPresentation& pres = coverPresentation();
    if (rep.size() != pres.countGenerators())
        throw InvalidArgument("coverHomology(): one permutation is needed "
            "for each generator of coverPresentation()");
    size_t deg = (rep.empty() ? 1 : rep[0].size());
    for (const auto& p : rep) {
        if (p.size() != deg)
            throw InvalidArgument("coverHomology(): the permutations "
                "must all have the same degree");
        std::vector<char> hit(deg, 0);
        for (auto i : p) {
            if (i >= deg || hit[i])
                throw InvalidArgument("coverHomology(): not a permutation");
            hit[i] = 1;
        }
    }
    // the action of a word: follow the path, applying each generator
    auto act = [&](const GroupExpression& w) {
        std::vector<unsigned long> img(deg);
        std::iota(img.begin(), img.end(), 0);
        for (const auto& term : w.terms()) {
            const auto& p = rep[term.generator];
            std::vector<unsigned long> inv(deg);
            for (size_t i = 0; i < deg; ++i)
                inv[p[i]] = i;
            long times = (term.exponent < 0 ? -term.exponent : term.exponent);
            for (long t = 0; t < times; ++t)
                for (auto& x : img)
                    x = (term.exponent > 0 ? p[x] : inv[x]);
        }
        return img;
    };
    for (const auto& rel : pres.relations()) {
        auto img = act(rel);
        for (size_t i = 0; i < deg; ++i)
            if (img[i] != i)
                throw InvalidArgument("coverHomology(): the permutations "
                    "do not satisfy the relations of coverPresentation()");
    }

    unsigned long aDim = (tri3 ? 3 : 4);
    std::vector<MatrixInt> bd(aDim + 2);
    bd[0] = MatrixInt(0, numDualCells[0] * deg);
    bd[aDim + 1] = MatrixInt(numDualCells[aDim] * deg, 0);
    for (unsigned long k = 1; k <= aDim; ++k) {
        MatrixInt m(numDualCells[k - 1] * deg, numDualCells[k] * deg);
        const ccMapType& cc = *genCC.at(ChainComplexLocator(k, DUAL_coord));
        for (const auto& [idx, data] : cc.grid()) {
            // Sheet i of the face appears in sheet img[i] of the cell,
            // where img is the action of the wordle.
            auto img = act(data.trans);
            for (size_t i = 0; i < deg; ++i)
                m(data.cellNo * deg + i, idx[0] * deg + img[i]) +=
                    data.sig;
        }
        bd[k] = std::move(m);
    }
    std::vector<AbelianGroup> ans;
    for (unsigned long k = 0; k <= aDim; ++k)
        ans.emplace_back(bd[k], bd[k + 1]);
    return ans;
}

} // namespace regina
