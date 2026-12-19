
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
 * Lifts of cells to the universal cover, and the homology of covering
 * spaces.
 *
 * DUAL_coord: let P be the DUAL_coord presentation of the fundamental
 * group (see groupPresentation()); its generators are the interior dual
 * 1-cells, that is the interior facets F, not in its maximal tree,
 * oriented from F->embedding(0) to F->embedding(1).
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
 * dualWordles() returns these translates read backwards, in the "trans"
 * fields of a copy of the DUAL_coord chain complex; lifts() turns them
 * round.  This makes the cellular chain complex of the universal cover a
 * complex of free Z[pi1]-modules.  For a permutation representation of
 * pi1, the chain complex of the corresponding cover replaces each word by
 * its permutation matrix.
 *
 * STD_coord and MIX_coord: see buildLifts() in cellulardata.pi1.cpp.
 */

#include <algorithm>
#include <map>
#include <memory>
#include <numeric>
#include <tuple>
#include <type_traits>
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
 * walked, whereas the "trans" fields that dualWordles() returns keep the
 * convention of the original DUAL_coord wordles, which prepended each new
 * generator; reversing converts between the two.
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

template <int n, typename Cross>
std::vector<std::unique_ptr<CellularData::ccMapType>>
        CellularData::dualWordles(const Triangulation<n>& tri,
        const Cross& cross) const {
    MixCubes<n> mc(nicIx);
    const unsigned ALL = (1u << (n + 1)) - 1;
    std::vector<std::unique_ptr<ccMapType>> ans;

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
        ans.push_back(std::move(cc));
    }
    return ans;
}

namespace {
    // The action of a word on the sheets {0, ..., deg-1}: follow the word,
    // applying the permutation of each generator in turn (rep[g] sends i to
    // rep[g][i]).
    std::vector<unsigned long> actOn(const GroupExpression& w,
            const std::vector<std::vector<unsigned long>>& rep, size_t deg) {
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
    }

    // Checks that rep has one permutation of a common degree for each
    // generator of pres, and that the relations act trivially; returns the
    // degree.
    size_t checkRep(const GroupPresentation& pres,
            const std::vector<std::vector<unsigned long>>& rep,
            const char* which, const std::string& routine = "coverHomology") {
        if (rep.size() != pres.countGenerators())
            throw InvalidArgument((routine + "(): one "
                "permutation is needed for each generator of ") + which);
        size_t deg = (rep.empty() ? 1 : rep[0].size());
        for (const auto& p : rep) {
            if (p.size() != deg)
                throw InvalidArgument(routine + "(): the permutations "
                    "must all have the same degree");
            std::vector<char> hit(deg, 0);
            for (auto i : p) {
                if (i >= deg || hit[i])
                    throw InvalidArgument(routine + "(): not a "
                        "permutation");
                hit[i] = 1;
            }
        }
        for (const auto& rel : pres.relations()) {
            auto img = actOn(rel, rep, deg);
            for (size_t i = 0; i < deg; ++i)
                if (img[i] != i)
                    throw InvalidArgument((routine + "(): the "
                        "permutations do not satisfy the relations of ") +
                        which);
        }
        return deg;
    }
}

std::vector<MatrixInt> CellularData::coverBoundaries(const Lifts& l,
        homology_coordinate_system hcs,
        const std::vector<std::vector<unsigned long>>& rep,
        size_t deg) const {
    unsigned long aDim = (tri3 ? 3 : 4);
    std::vector<unsigned long> count(aDim + 1);
    for (unsigned long k = 0; k <= aDim; ++k)
        count[k] = cellCount(ChainComplexLocator(k, hcs));
    std::vector<MatrixInt> bd(aDim + 2);
    bd[0] = MatrixInt(0, count[0] * deg);
    bd[aDim + 1] = MatrixInt(count[aDim] * deg, 0);
    // Words recur often, so remember their actions.
    std::map<std::vector<std::pair<unsigned long, long>>,
        std::vector<unsigned long>> seen;
    for (unsigned long k = 1; k <= aDim; ++k) {
        MatrixInt m(count[k - 1] * deg, count[k] * deg);
        for (unsigned long c = 0; c < count[k]; ++c)
            for (const auto& f : l.bd[k][c]) {
                std::vector<std::pair<unsigned long, long>> key;
                for (const auto& t : f.word.terms())
                    key.emplace_back(t.generator, t.exponent);
                auto it = seen.find(key);
                if (it == seen.end())
                    it = seen.emplace(std::move(key),
                        actOn(f.word, rep, deg)).first;
                const auto& img = it->second;
                // The lift of c on sheet i has this face on sheet img[i].
                for (size_t i = 0; i < deg; ++i)
                    m(f.cell * deg + img[i], c * deg + i) += f.sign;
            }
        bd[k] = std::move(m);
    }
    return bd;
}

const CellularData::Lifts* CellularData::lifts(
        const GroupPresLocator& g) const {
    if ((g.hcs != STD_coord && g.hcs != DUAL_coord &&
            g.hcs != MIX_coord))
        return nullptr;
    const Pi1Data* P = pi1Data(g);
    if (! P)
        return nullptr;
    GroupPresLocator key(g.hcs, whole_manifold, std::nullopt, P->corner);
    auto it = liftCache.find(key);
    if (it != liftCache.end())
        return it->second.get();

    homology_coordinate_system hcs = g.hcs;
    unsigned long aDim = (tri3 ? 3 : 4);
    auto ans = std::make_shared<Lifts>();
    if (hcs == DUAL_coord) {
        // The DUAL_coord wordles, for the generators of P.  These read
        // their words backwards (see dualWordles()), so we reverse them.
        auto wordleSet = [&](const auto& tri) {
            constexpr int n = std::remove_cvref_t<decltype(tri)>::dimension;
            auto cross = [&](const Simplex<n>* s, int a) {
                GroupExpression w;
                auto F = s->template face<n - 1>(a);
                if (F->isBoundary())
                    return w;
                auto pos = std::lower_bound(dcIx[1].begin(), dcIx[1].end(),
                    F->index());
                long gen = P->gen[pos - dcIx[1].begin()];
                if (gen >= 0) {
                    const auto& e0 = F->embedding(0);
                    bool forward = (e0.simplex() == s && e0.face() == a);
                    w.addTermLast(gen, forward ? 1 : -1);
                }
                return w;
            };
            return dualWordles<n>(tri, cross);
        };
        auto owned = (tri3 ? wordleSet(*tri3) : wordleSet(*tri4));
        ans->bd.assign(aDim + 1, {});
        for (unsigned long k = 1; k <= aDim; ++k) {
            ans->bd[k].resize(numDualCells[k]);
            for (const auto& [idx, data] : owned[k - 1]->grid()) {
                GroupExpression w;
                const auto& terms = data.trans.terms();
                for (auto t = terms.rbegin(); t != terms.rend(); ++t)
                    w.addTermLast(t->generator, t->exponent);
                w.simplify();
                ans->bd[k][idx.entry(0)].push_back({ data.cellNo,
                    int(data.sig), std::move(w) });
            }
        }
    } else {
        buildLifts(*P, ans->bd);
        // The lifts use canonical orientations.  Find the orientation
        // o(c) = +1 or -1 of each cell that turns them into those of the
        // stored chain complex: stored(tau, c) = o(tau) o(c) canon(tau, c).
        std::vector<std::vector<int>> o(aDim + 1);
        std::vector<MatrixInt> canon(aDim + 1);
        std::vector<const MatrixInt*> stored(aDim + 1, nullptr);
        for (unsigned long k = 0; k <= aDim; ++k)
            o[k].assign(cellCount(ChainComplexLocator(k, hcs)), 0);
        // Constraints: (k, c) -- r --> (k-1, tau) with o(tau) = r o(c).
        std::vector<std::vector<std::vector<std::tuple<unsigned long,
            unsigned long, int>>>> adj(aDim + 1);
        for (unsigned long k = 0; k <= aDim; ++k)
            adj[k].resize(o[k].size());
        for (unsigned long k = 1; k <= aDim; ++k) {
            stored[k] = integerChainComplex(ChainComplexLocator(k, hcs));
            canon[k] = MatrixInt(o[k - 1].size(), o[k].size());
            for (unsigned long c = 0; c < o[k].size(); ++c)
                for (const auto& f : ans->bd[k][c])
                    canon[k](f.cell, c) += f.sign;
            const MatrixInt& B = *stored[k];
            const MatrixInt& C = canon[k];
            if (B.rows() != C.rows() || B.columns() != C.columns())
                throw ImpossibleScenario("CellularData: the lifted cells "
                    "do not match the chain complex");
            for (unsigned long r = 0; r < B.rows(); ++r)
                for (unsigned long c = 0; c < B.columns(); ++c) {
                    if (B(r, c) == C(r, c) && B(r, c) == 0)
                        continue;
                    int rel;
                    if (B(r, c) == C(r, c))
                        rel = 1;
                    else if (B(r, c) == -C(r, c))
                        rel = -1;
                    else
                        throw ImpossibleScenario("CellularData: the lifted "
                            "cells do not match the chain complex");
                    adj[k][c].emplace_back(k - 1, r, rel);
                    adj[k - 1][r].emplace_back(k, c, rel);
                }
        }
        for (unsigned long k0 = 0; k0 <= aDim; ++k0)
            for (unsigned long c0 = 0; c0 < o[k0].size(); ++c0) {
                if (o[k0][c0])
                    continue;
                o[k0][c0] = 1;
                std::vector<std::pair<unsigned long, unsigned long>> queue {
                    { k0, c0 } };
                for (size_t q = 0; q < queue.size(); ++q) {
                    auto [k, c] = queue[q];
                    for (auto [k2, c2, rel] : adj[k][c]) {
                        int want = rel * o[k][c];
                        if (! o[k2][c2]) {
                            o[k2][c2] = want;
                            queue.emplace_back(k2, c2);
                        } else if (o[k2][c2] != want)
                            throw ImpossibleScenario("CellularData: the "
                                "lifted cells have inconsistent "
                                "orientations");
                    }
                }
            }
        for (unsigned long k = 1; k <= aDim; ++k)
            for (unsigned long c = 0; c < o[k].size(); ++c)
                for (auto& f : ans->bd[k][c])
                    f.sign *= o[k][c] * o[k - 1][f.cell];
    }
    return liftCache.emplace(key, std::move(ans)).first->second.get();
}

const std::vector<CellularData::LiftedFace>& CellularData::liftedBoundary(
        const GroupPresLocator& g, unsigned long k,
        unsigned long cell) const {
    const Lifts* l = lifts(g);
    if (! l)
        throw InvalidArgument("liftedBoundary(): the locator must describe "
            "the fundamental group of the whole manifold in STD_coord, "
            "DUAL_coord or MIX_coord");
    if (k < 1 || k >= l->bd.size())
        throw InvalidArgument("liftedBoundary(): no such dimension");
    if (cell >= l->bd[k].size())
        throw InvalidArgument("liftedBoundary(): no such cell");
    return l->bd[k][cell];
}

MatrixInt CellularData::coverBoundaryMap(const GroupPresLocator& g,
        const std::vector<std::vector<unsigned long>>& rep,
        unsigned long k) const {
    const Lifts* l = lifts(g);
    if (! l)
        throw InvalidArgument("coverBoundaryMap(): the locator must "
            "describe the fundamental group of the whole manifold in "
            "STD_coord, DUAL_coord or MIX_coord");
    size_t deg = checkRep(pi1Data(g)->pres, rep, "groupPresentation(g)");
    if (k > (tri3 ? 3u : 4u))
        throw InvalidArgument("coverBoundaryMap(): no such dimension");
    return coverBoundaries(*l, g.hcs, rep, deg)[k];
}

std::vector<AbelianGroup> CellularData::coverHomology(
        const GroupPresLocator& g,
        const std::vector<std::vector<unsigned long>>& rep) const {
    const Lifts* l = lifts(g);
    if (! l)
        throw InvalidArgument("coverHomology(): the locator must describe "
            "the fundamental group of the whole manifold in STD_coord, "
            "DUAL_coord or MIX_coord");
    size_t deg = checkRep(pi1Data(g)->pres, rep, "groupPresentation(g)");
    auto bd = coverBoundaries(*l, g.hcs, rep, deg);
    std::vector<AbelianGroup> ans;
    for (size_t k = 0; k + 1 < bd.size(); ++k)
        ans.emplace_back(bd[k], bd[k + 1]);
    return ans;
}

CellularData::AbelianCover CellularData::abelianCover(
        homology_coordinate_system hcs,
        const std::vector<unsigned long>& invariants,
        const std::vector<std::vector<long>>& images) const {
    if (hcs != STD_coord && hcs != DUAL_coord && hcs != MIX_coord)
        throw InvalidArgument("abelianCover(): the coordinate system must "
            "be STD_coord, DUAL_coord or MIX_coord");
    GroupPresLocator loc(hcs);
    const Lifts* l = lifts(loc);
    const HomMarkedAbelianGroup* hur = hurewiczMap(loc);
    const MarkedAbelianGroup* h1 = markedGroup(GroupLocator(1, coVariant,
        hcs, 0));
    if (! l || ! hur || ! h1)
        throw InvalidArgument("abelianCover(): the manifold must be "
            "non-empty and connected");
    size_t r = invariants.size();
    for (auto x : invariants)
        if (x == 0)
            throw InvalidArgument("abelianCover(): the invariants must be "
                "positive");
    if (images.size() != h1->snfRank())
        throw InvalidArgument("abelianCover(): one image is needed for "
            "each SNF generator of H_1");
    for (const auto& im : images)
        if (im.size() != r)
            throw InvalidArgument("abelianCover(): each image needs one "
                "coordinate for each invariant");
    // Reduce the images, and check that they define a homomorphism.
    std::vector<std::vector<unsigned long>> img(images.size(),
        std::vector<unsigned long>(r));
    for (size_t j = 0; j < images.size(); ++j)
        for (size_t i = 0; i < r; ++i) {
            long m = long(invariants[i]);
            img[j][i] = ((images[j][i] % m) + m) % m;
        }
    for (size_t j = 0; j < h1->countInvariantFactors(); ++j)
        for (size_t i = 0; i < r; ++i) {
            Integer x = h1->invariantFactor(j) * Integer(img[j][i]);
            if (x % Integer(invariants[i]) != 0)
                throw InvalidArgument("abelianCover(): the images do not "
                    "define a homomorphism on the torsion of H_1");
        }

    // The sheets are the elements of A, in mixed radix.
    size_t deg = 1;
    std::vector<size_t> stride(r);
    for (size_t i = 0; i < r; ++i) {
        stride[i] = deg;
        deg *= invariants[i];
    }
    auto coords = [&](size_t a) {
        std::vector<unsigned long> ans(r);
        for (size_t i = 0; i < r; ++i)
            ans[i] = (a / stride[i]) % invariants[i];
        return ans;
    };
    auto add = [&](size_t a, const std::vector<unsigned long>& v) {
        auto c = coords(a);
        size_t ans = 0;
        for (size_t i = 0; i < r; ++i)
            ans += ((c[i] + v[i]) % invariants[i]) * stride[i];
        return ans;
    };

    // phi on the generators of the presentation, through the Hurewicz map.
    const Pi1Data* P = pi1Data(loc);
    const MatrixInt& H = hur->definingMatrix();
    std::vector<std::vector<unsigned long>> phi;
    for (size_t x = 0; x < P->pres.countGenerators(); ++x) {
        Vector<Integer> cyc(H.rows());
        for (size_t i = 0; i < H.rows(); ++i)
            cyc[i] = H(i, x);
        Vector<Integer> snf = h1->snfRep(cyc);
        std::vector<unsigned long> v(r, 0);
        for (size_t i = 0; i < r; ++i) {
            Integer m(invariants[i]);
            Integer sum = 0;
            for (size_t j = 0; j < snf.size(); ++j)
                sum += snf[j] * Integer(img[j][i]);
            sum %= m;
            if (sum < 0)
                sum += m;
            v[i] = sum.longValue();
        }
        phi.push_back(std::move(v));
    }
    std::vector<std::vector<unsigned long>> rep;
    for (const auto& v : phi) {
        std::vector<unsigned long> p(deg);
        for (size_t a = 0; a < deg; ++a)
            p[a] = add(a, v);
        rep.push_back(std::move(p));
    }

    AbelianCover ans;
    ans.invariants = invariants;
    ans.representation = rep;
    // The image of phi, by closing {0} under the generators.
    {
        std::vector<char> hit(deg, 0);
        std::vector<size_t> queue { 0 };
        hit[0] = 1;
        for (size_t q = 0; q < queue.size(); ++q)
            for (const auto& p : rep)
                if (! hit[p[queue[q]]]) {
                    hit[p[queue[q]]] = 1;
                    queue.push_back(p[queue[q]]);
                }
        ans.components = deg / queue.size();
    }

    auto bd = coverBoundaries(*l, hcs, rep, deg);
    unsigned long aDim = (tri3 ? 3 : 4);
    for (unsigned long k = 0; k <= aDim; ++k)
        ans.homology.emplace_back(bd[k], bd[k + 1]);
    for (unsigned long k = 0; k <= aDim; ++k) {
        unsigned long cells = cellCount(ChainComplexLocator(k, hcs));
        const MarkedAbelianGroup& Hk = ans.homology[k];
        std::vector<HomMarkedAbelianGroup> deckK;
        for (size_t i = 0; i < r; ++i) {
            std::vector<unsigned long> e(r, 0);
            e[i] = 1;
            MatrixInt m(cells * deg, cells * deg);
            for (unsigned long c = 0; c < cells; ++c)
                for (size_t a = 0; a < deg; ++a)
                    m(c * deg + add(a, e), c * deg + a) = 1;
            deckK.emplace_back(Hk, Hk, std::move(m));
        }
        ans.deck.push_back(std::move(deckK));
        const MarkedAbelianGroup* base = markedGroup(GroupLocator(k,
            coVariant, hcs, 0));
        MatrixInt pr(cells, cells * deg), tr(cells * deg, cells);
        for (unsigned long c = 0; c < cells; ++c)
            for (size_t a = 0; a < deg; ++a) {
                pr(c, c * deg + a) = 1;
                tr(c * deg + a, c) = 1;
            }
        ans.projection.emplace_back(Hk, *base, std::move(pr));
        ans.transfer.emplace_back(*base, Hk, std::move(tr));
    }
    return ans;
}

CellularData::AbelianCover CellularData::abelianCover(
        homology_coordinate_system hcs,
        const HomMarkedAbelianGroup& phi) const {
    const MarkedAbelianGroup* h1 = markedGroup(GroupLocator(1, coVariant,
        hcs, 0));
    if (! h1 || ! (phi.domain() == *h1))
        throw InvalidArgument("abelianCover(): the domain of the "
            "homomorphism must be markedGroup(GroupLocator(1, coVariant, "
            "hcs, 0))");
    const MarkedAbelianGroup& A = phi.codomain();
    if (A.rank() != 0)
        throw InvalidArgument("abelianCover(): the codomain of the "
            "homomorphism must be finite");
    std::vector<unsigned long> invariants;
    for (size_t i = 0; i < A.countInvariantFactors(); ++i)
        invariants.push_back(A.invariantFactor(i).safeValue<unsigned long>());
    // reducedMatrix() works in SNF coordinates: torsion first, then free,
    // as the images of abelianCover(hcs, invariants, images) are.
    const MatrixInt& m = phi.reducedMatrix();
    std::vector<std::vector<long>> images(h1->snfRank(),
        std::vector<long>(invariants.size()));
    for (size_t j = 0; j < images.size(); ++j)
        for (size_t i = 0; i < invariants.size(); ++i)
            images[j][i] = (m(i, j) % Integer(invariants[i]))
                .safeValue<long>();
    return abelianCover(hcs, invariants, images);
}

template <int dim>
requires (dim == 3 || dim == 4)
Triangulation<dim> CellularData::coverTriangulation(const GroupPresLocator& g,
        const std::vector<std::vector<unsigned long>>& rep) const {
    const Triangulation<dim>* tri;
    if constexpr (dim == 3)
        tri = tri3.get();
    else
        tri = tri4.get();
    if (! tri)
        throw InvalidArgument("coverTriangulation(): this object was not "
            "built from a triangulation of that dimension");
    if (g.sub_man != whole_manifold || (g.hcs != STD_coord &&
            g.hcs != DUAL_coord && g.hcs != MIX_coord))
        throw InvalidArgument("coverTriangulation(): the locator must "
            "describe the fundamental group of the whole manifold in "
            "STD_coord, DUAL_coord or MIX_coord");
    const Pi1Data* P = pi1Data(g);
    if (! P)
        throw InvalidArgument("coverTriangulation(): the manifold must be "
            "non-empty and connected, and the corner valid");
    size_t deg = checkRep(P->pres, rep, "groupPresentation(g)",
        "coverTriangulation");

    // The DUAL_coord presentation based in the same simplex: its maximal
    // tree numbers the sheets over every simplex, and each generator is a
    // dual 1-cell, that is, a facet.  Carry rep over to it.
    Corner c = P->corner;
    c.facet = -1;
    GroupPresLocator dl(DUAL_coord, whole_manifold, std::nullopt, c);
    const Pi1Data* D = pi1Data(dl);
    std::vector<std::vector<unsigned long>> drep;
    if (g.hcs == DUAL_coord)
        drep = rep;
    else {
        const HomGroupPresentation* h = pi1Hom(HomGroupPresLocator(dl, g));
        if (! h)
            throw ImpossibleScenario("coverTriangulation(): no map from "
                "the DUAL_coord presentation");
        for (size_t x = 0; x < D->pres.countGenerators(); ++x)
            drep.push_back(actOn(h->evaluate(x), rep, deg));
    }

    Triangulation<dim> ans;
    size_t N = tri->size();
    if (N == 0)
        return ans;
    ans.newSimplices(N * deg);
    for (auto F : tri->template faces<dim - 1>()) {
        if (F->isBoundary())
            continue;
        const auto& e0 = F->embedding(0);
        const auto& e1 = F->embedding(1);
        // The dual 1-cell runs from e0 to e1; walking it from sheet i
        // reaches sheet drep[gen][i] (or sheet i, in the maximal tree).
        auto pos = std::lower_bound(dcIx[1].begin(), dcIx[1].end(),
            F->index());
        long gen = D->gen[pos - dcIx[1].begin()];
        Perm<dim + 1> gluing = e0.simplex()->adjacentGluing(e0.face());
        for (size_t i = 0; i < deg; ++i) {
            size_t j = (gen >= 0 ? drep[gen][i] : i);
            ans.simplex(e0.simplex()->index() * deg + i)->join(e0.face(),
                ans.simplex(e1.simplex()->index() * deg + j), gluing);
        }
    }
    return ans;
}

template Triangulation<3> CellularData::coverTriangulation<3>(
    const GroupPresLocator&,
    const std::vector<std::vector<unsigned long>>&) const;
template Triangulation<4> CellularData::coverTriangulation<4>(
    const GroupPresLocator&,
    const std::vector<std::vector<unsigned long>>&) const;

} // namespace regina
