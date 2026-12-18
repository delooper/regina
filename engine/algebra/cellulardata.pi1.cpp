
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
 * The fundamental group in the coordinate systems STD_coord, DUAL_coord,
 * MIX_coord and their boundary versions, and the canonical maps between
 * these presentations.
 *
 * For each coordinate system we build its 2-skeleton as a Pi1Complex,
 * with the cells indexed and oriented exactly as in the chain complex:
 * each 1-cell knows its tail and head, and each 2-cell is a closed walk
 * around its boundary.  A presentation comes from a breadth-first
 * maximal tree grown from the base vertex.
 *
 * The orientation conventions of the chain complexes, which the 1-cells
 * follow, are:
 *
 *  - STD_coord and STD_BDRY_coord: an edge runs from its vertex 0 to its
 *    vertex 1 (or to the ideal points there).  The ideal arc in triangle
 *    f at its ideal vertex v runs from the point on side (v+1)%3 of f to
 *    the point on side (v+2)%3, where side m is the edge opposite vertex
 *    m.  (The ideal points carry the "boundary orientation": the one at
 *    end 0 of an edge is the negative point, which is why the boundary of
 *    an edge with an ideal end at 0 has coefficient +1 there.)
 *
 *  - MIX_coord and MIX_BDRY_coord: C(v, e) runs along the edge e, from
 *    vertex 0 to the barycentre, or from the barycentre to vertex 1.
 *    C(tau, rho) with 1 <= dim tau <= n-2 runs from bary(rho) to
 *    bary(tau).  C(F, s) for a facet F of a top simplex s runs along the
 *    dual edge of F (from F's embedding 0 to its embedding 1).  Ideal
 *    arcs are as in STD_coord.
 *
 *  - DUAL_coord: the dual edge of a facet F runs from the simplex of
 *    F's embedding 0 to that of its embedding 1.
 *
 *  - DUAL_BDRY_coord: the boundary dual edge of a boundary codimension-2
 *    face E runs from the first of the two boundary facets containing E
 *    to the second, ordering the two (facet, copy of E) incidences by the
 *    facet index and then by the bitmask of E in the facet's own
 *    vertices (this is how cellulardata.init.bdry.cpp orients it).
 *
 * The maps between coordinate systems all go through MIX_coord (or
 * MIX_BDRY_coord): STD and DUAL map into MIX by subdivision; MIX maps
 * to STD by sending the barycentre of each face to a chosen vertex of
 * that face and each cube edge to a path inside one top simplex; MIX
 * maps to DUAL by sending each barycentre to a top simplex containing
 * the face and each cube edge to a walk through the star of a face.
 * Base paths always stay inside the corner's top simplex, so the maps
 * are canonical (see the class notes for Corner).
 */

#include <algorithm>
#include <array>
#include <bit>
#include <map>
#include <optional>
#include <tuple>
#include <vector>

#include "algebra/cellulardata.h"
#include "algebra/cellulardata-cubes.h"
#include "triangulation/dim3.h"
#include "triangulation/dim4.h"
#include "utilities/exception.h"

namespace regina {

namespace {

using namespace cubes;

/**
 * A path in a Pi1Complex: a sequence of (1-cell, +1 or -1).
 */
using Path = std::vector<std::pair<unsigned long, int>>;

long posIn(const std::vector<unsigned long>& v, unsigned long x) {
    auto it = std::lower_bound(v.begin(), v.end(), x);
    return (it != v.end() && *it == x) ? long(it - v.begin()) : -1;
}

unsigned long mustPos(const std::vector<unsigned long>& v, unsigned long x) {
    long p = posIn(v, x);
    if (p < 0)
        throw ImpossibleScenario("CellularData fundamental group: "
            "a cell is missing from its index");
    return p;
}

[[noreturn]] void fail(const char* msg) {
    throw ImpossibleScenario(std::string("CellularData fundamental group: ")
        + msg);
}

void appendPath(Path& to, const Path& p, int dir) {
    if (dir > 0)
        to.insert(to.end(), p.begin(), p.end());
    else
        for (auto it = p.rbegin(); it != p.rend(); ++it)
            to.emplace_back(it->first, -it->second);
}

/**
 * Removes backtracking (e, s)(e, -s) from a path.
 */
void reducePath(Path& p) {
    Path ans;
    ans.reserve(p.size());
    for (auto step : p) {
        if (! ans.empty() && ans.back().first == step.first &&
                ans.back().second == -step.second)
            ans.pop_back();
        else
            ans.push_back(step);
    }
    p.swap(ans);
}

/**
 * A map of 1-skeleta between two Pi1Complex objects.  vmap sends each
 * vertex to a vertex; emap sends each 1-cell to a path from the image of
 * its tail to the image of its head; gamma is a path in the range from
 * the range's base vertex to the image of the domain's base vertex.
 * Maps are defined on whole complexes (all boundary components at once).
 */
struct Pi1Map {
    std::vector<unsigned long> vmap;
    std::vector<Path> emap;
    Path gamma;

    Path apply(const Path& p) const {
        Path ans;
        for (auto [e, s] : p)
            appendPath(ans, emap[e], s);
        reducePath(ans);
        return ans;
    }
};

template <class Cx>
Pi1Map identityMap(const Cx* cx) {
    Pi1Map ans;
    ans.vmap.resize(cx->nVertices);
    for (unsigned long v = 0; v < cx->nVertices; ++v)
        ans.vmap[v] = v;
    ans.emap.resize(cx->edges.size());
    for (unsigned long e = 0; e < cx->edges.size(); ++e)
        ans.emap[e] = { { e, 1 } };
    return ans;
}

/**
 * g after f.
 */
Pi1Map compose(const Pi1Map& g, const Pi1Map& f) {
    Pi1Map ans;
    ans.vmap.resize(f.vmap.size());
    for (size_t v = 0; v < f.vmap.size(); ++v)
        ans.vmap[v] = g.vmap[f.vmap[v]];
    ans.emap.resize(f.emap.size());
    for (size_t e = 0; e < f.emap.size(); ++e)
        ans.emap[e] = g.apply(f.emap[e]);
    ans.gamma = g.gamma;
    appendPath(ans.gamma, g.apply(f.gamma), 1);
    reducePath(ans.gamma);
    return ans;
}

/**
 * Restricts a complex to the cells with non-negative new indices.
 */
template <class Cx>
void restrictComplex(const Cx& from,
        const std::vector<long>& vm, const std::vector<long>& em,
        const std::vector<long>& fm, Cx& to) {
    auto count = [](const std::vector<long>& m) {
        long c = 0;
        for (long x : m)
            if (x >= 0)
                c = std::max(c, x + 1);
        return (unsigned long)c;
    };
    to.nVertices = count(vm);
    to.edges.assign(count(em), { 0, 0 });
    for (unsigned long e = 0; e < from.edges.size(); ++e)
        if (em[e] >= 0) {
            long t = vm[from.edges[e].first], h = vm[from.edges[e].second];
            if (t < 0 || h < 0)
                fail("a boundary 1-cell has an end outside the boundary");
            to.edges[em[e]] = { (unsigned long)t, (unsigned long)h };
        }
    to.faces.assign(count(fm), {});
    for (unsigned long f = 0; f < from.faces.size(); ++f)
        if (fm[f] >= 0) {
            auto& w = to.faces[fm[f]];
            for (auto [e, s] : from.faces[f]) {
                if (em[e] < 0)
                    fail("a boundary 2-cell has an edge outside the boundary");
                w.emplace_back(em[e], s);
            }
        }
}

/**
 * Checks that every 2-cell of a complex is a closed walk.
 */
template <class Cx>
void checkClosed(const Cx& cx) {
    for (const auto& w : cx.faces) {
        if (w.empty())
            fail("a 2-cell has no boundary");
        auto endOf = [&](std::pair<unsigned long, int> step) {
            const auto& e = cx.edges[step.first];
            return step.second > 0 ? e.second : e.first;
        };
        auto startOf = [&](std::pair<unsigned long, int> step) {
            const auto& e = cx.edges[step.first];
            return step.second > 0 ? e.first : e.second;
        };
        for (size_t i = 0; i < w.size(); ++i)
            if (endOf(w[i]) != startOf(w[(i + 1) % w.size()]))
                fail("a 2-cell boundary is not a closed walk");
    }
}

/**
 * Checks that a path runs from one vertex to another.
 */
template <class Cx>
void checkPath(const Cx& cx, unsigned long from,
        const Path& p, unsigned long to) {
    unsigned long at = from;
    for (auto [e, s] : p) {
        const auto& ed = cx.edges[e];
        if (s > 0) {
            if (ed.first != at)
                fail("a path is broken");
            at = ed.second;
        } else {
            if (ed.second != at)
                fail("a path is broken");
            at = ed.first;
        }
    }
    if (at != to)
        fail("a path ends in the wrong place");
}

/**
 * The word in the generators of d for a path in d's complex.
 */
template <class Data>
GroupExpression wordOf(const Data& d, const Path& p) {
    GroupExpression w;
    for (auto [e, s] : p) {
        if (! d.eSel.empty() && ! d.eSel[e])
            fail("a path leaves the boundary component");
        long g = d.gen[e];
        if (g >= 0)
            w.addTermLast(g, s);
    }
    w.simplify();
    return w;
}

/**
 * The images of the generators of D under f, as words in R.
 */
template <class Cx, class Data>
std::vector<GroupExpression> images(const Cx& dc, const Cx& rc,
        const Data& D, const Data& R, const Pi1Map& f) {
    checkPath(rc, R.base, f.gamma, f.vmap[D.base]);
    for (unsigned long e = 0; e < dc.edges.size(); ++e)
        if (D.eSel.empty() || D.eSel[e])
            checkPath(rc, f.vmap[dc.edges[e].first], f.emap[e],
                f.vmap[dc.edges[e].second]);
    std::vector<GroupExpression> W(dc.nVertices);
    W[D.base] = wordOf(R, f.gamma);
    for (auto v : D.order) {
        if (v == D.base)
            continue;
        auto [e, s] = D.parent[v];
        unsigned long par = (s > 0 ? dc.edges[e].first : dc.edges[e].second);
        Path p;
        appendPath(p, f.emap[e], s);
        GroupExpression w = W[par];
        w.addTermsLast(wordOf(R, p));
        w.simplify();
        W[v] = std::move(w);
    }
    std::vector<GroupExpression> ans(D.pres.countGenerators());
    for (unsigned long e = 0; e < dc.edges.size(); ++e) {
        long g = D.gen[e];
        if (g < 0)
            continue;
        GroupExpression w = W[dc.edges[e].first];
        w.addTermsLast(wordOf(R, f.emap[e]));
        w.addTermsLast(W[dc.edges[e].second].inverse());
        w.simplify();
        ans[g] = std::move(w);
    }
    return ans;
}

} // anonymous namespace

/**
 * Everything that needs the triangulation itself, for n = 3 or 4.
 */
template <int n>
struct CellularData::Pi1Impl {
    const CellularData& cd;
    const Triangulation<n>& tri;
    MixCubes<n> mc;
    static constexpr unsigned ALL = (1u << (n + 1)) - 1;

    Pi1Impl(const CellularData& c, const Triangulation<n>& t) :
            cd(c), tri(t), mc(c.nicIx) {}

    // ------------------------------------------------------------------
    // Index helpers
    // ------------------------------------------------------------------

    unsigned long stdVertex(unsigned long v) const {
        return mustPos(cd.nicIx[0], v);
    }
    unsigned long stdIdealPoint(unsigned long e, int end) const {
        return cd.nicIx[0].size() + mustPos(cd.icIx[0], 2 * e + end);
    }
    unsigned long stdArc(unsigned long f, int v) const {
        return cd.nicIx[1].size() + mustPos(cd.icIx[1], 3 * f + v);
    }
    unsigned long mixBary(int d, unsigned long fidx) const {
        return mc.blockOffset(0, d) +
            (d == 0 ? mustPos(cd.nicIx[0], fidx) : fidx);
    }
    unsigned long mixIdealPoint(unsigned long e, int end) const {
        return mc.nonIdealCount(0) + mustPos(cd.icIx[0], 2 * e + end);
    }
    unsigned long mixArc(unsigned long f, int v) const {
        return mc.nonIdealCount(1) + mustPos(cd.icIx[1], 3 * f + v);
    }

    static int edgeNum(int a, int b) {
        return Face<n, 1>::edgeNumber[a][b];
    }
    static int triNum(int a, int b, int c) {
        return FaceNumbering<n, 2>::faceNumber(
            permFromMask<n + 1>((1u << a) | (1u << b) | (1u << c)));
    }

    /**
     * The end (0 or 1) of edge en of s at the local vertex a.
     */
    static int edgeEnd(const Simplex<n>* s, int en, int a) {
        return s->edgeMapping(en)[0] == a ? 0 : 1;
    }

    /**
     * The STD 0-cell at local vertex a of s, or (if it is ideal) the
     * ideal point near a on the edge from a to b.
     */
    unsigned long stdPoint(const Simplex<n>* s, int a, int b) const {
        if (! s->vertex(a)->isIdeal())
            return stdVertex(s->vertex(a)->index());
        int en = edgeNum(a, b);
        return stdIdealPoint(s->edge(en)->index(), edgeEnd(s, en, a));
    }
    unsigned long mixPoint(const Simplex<n>* s, int a, int b) const {
        if (! s->vertex(a)->isIdeal())
            return mixBary(0, s->vertex(a)->index());
        int en = edgeNum(a, b);
        return mixIdealPoint(s->edge(en)->index(), edgeEnd(s, en, a));
    }

    /**
     * The MIX barycentre of the face of s spanned by mask.
     */
    unsigned long mixBaryMask(const Simplex<n>* s, unsigned mask) const {
        size_t fidx;
        int d = MixCubes<n>::faceOf(s, mask, fidx);
        return mixBary(d, fidx);
    }

    /**
     * The MIX 1-cell C(T, R) in s (|R| = |T| + 1): its index, and whether
     * it is oriented from the T end to the R end.
     */
    std::pair<unsigned long, bool> mix1(const Simplex<n>* s, unsigned T,
            unsigned R) const {
        unsigned long idx;
        int fs;
        if (! mc.cell(s, T, R, idx, fs))
            fail("a cube is missing");
        int t = std::popcount(T) - 1;
        bool up;
        if (t == 0) {
            int a = std::countr_zero(T);
            int b = std::countr_zero(R & ~T);
            up = (edgeEnd(s, edgeNum(a, b), a) == 0);
        } else if (t < n - 1) {
            up = false;
        } else {
            int x = std::countr_zero(ALL & ~T);
            const auto& e0 = s->template face<n - 1>(x)->embedding(0);
            up = ! (e0.simplex() == s && e0.face() == x);
        }
        return { idx, up };
    }

    /**
     * The MIX 0-cell at the T end of C(T, R).
     */
    unsigned long mixLow(const Simplex<n>* s, unsigned T, unsigned R) const {
        if (std::popcount(T) == 1) {
            int a = std::countr_zero(T);
            if (s->vertex(a)->isIdeal())
                return mixPoint(s, a, std::countr_zero(R & ~T));
        }
        return mixBaryMask(s, T);
    }

    /**
     * The mapping (face-local vertex -> vertex of s) of the face of s
     * spanned by mask.
     */
    static Perm<n + 1> faceMap(const Simplex<n>* s, unsigned mask) {
        int d = std::popcount(mask) - 1;
        Perm<n + 1> ans;
        dispatch<n>(d, [&](auto dc) {
            constexpr int dd = decltype(dc)::value;
            if constexpr (dd == n)
                ans = Perm<n + 1>();
            else if constexpr (dd == 0)
                ans = s->template faceMapping<0>(std::countr_zero(mask));
            else
                ans = s->template faceMapping<dd>(FaceNumbering<n, dd>::
                    faceNumber(permFromMask<n + 1>(mask)));
        });
        return ans;
    }

    /**
     * A top simplex containing face (d, idx), and the face's mapping
     * into it (its embedding 0).
     */
    std::pair<const Simplex<n>*, Perm<n + 1>> home(int d,
            unsigned long idx) const {
        std::pair<const Simplex<n>*, Perm<n + 1>> ans;
        dispatch<n>(d, [&](auto dc) {
            constexpr int dd = decltype(dc)::value;
            if constexpr (dd == n)
                ans = { tri.simplex(idx), Perm<n + 1>() };
            else {
                const auto& e = tri.template face<dd>(idx)->embedding(0);
                ans = { e.simplex(), e.vertices() };
            }
        });
        return ans;
    }

    static unsigned imageMask(const Perm<n + 1>& p, unsigned localMask) {
        unsigned ans = 0;
        for (int j = 0; j <= n; ++j)
            if (localMask & (1u << j))
                ans |= (1u << p[j]);
        return ans;
    }

    /**
     * Whether vertex v of face (d, idx) is ideal.
     */
    bool faceVertexIdeal(int d, unsigned long idx, int v) const {
        bool ans = false;
        dispatch<n>(d, [&](auto dc) {
            constexpr int dd = decltype(dc)::value;
            if constexpr (dd == n)
                ans = tri.simplex(idx)->vertex(v)->isIdeal();
            else if constexpr (dd == 0)
                ans = tri.vertex(idx)->isIdeal();
            else
                ans = tri.template face<dd>(idx)->vertex(v)->isIdeal();
        });
        return ans;
    }

    // ------------------------------------------------------------------
    // The 2-complexes
    // ------------------------------------------------------------------

    unsigned long stdEdgeEnd(const Face<n, 1>* e, int a) const {
        return e->vertex(a)->isIdeal() ? stdIdealPoint(e->index(), a) :
            stdVertex(e->vertex(a)->index());
    }

    /**
     * The point near triangle-local vertex v on side m of triangle f.
     */
    template <typename PointFn>
    unsigned long sidePoint(const Face<n, 2>* f, int m, int v,
            PointFn pt) const {
        return pt(f->edge(m)->index(), f->edgeMapping(m).pre(v));
    }

    /**
     * The walk around triangle f, from vertex 0 to 1 to 2 and back, with
     * the ideal arcs at ideal vertices.  It matches the STD boundary map.
     */
    template <typename ArcFn>
    Path triangleWalk(const Face<n, 2>* f, ArcFn arc) const {
        static constexpr int ab[3][2] = { { 0, 1 }, { 1, 2 }, { 2, 0 } };
        Path w;
        for (const auto& p : ab) {
            int a = p[0], b = p[1], c = 3 - a - b;
            w.emplace_back(f->edge(c)->index(),
                f->edgeMapping(c)[0] == a ? 1 : -1);
            if (f->vertex(b)->isIdeal())
                w.emplace_back(arc(f->index(), b), 1);
        }
        return w;
    }

    /**
     * The walk around the ideal triangle at the ideal vertex v of the
     * 3-face T.
     */
    template <typename TetPtr, typename ArcFn>
    Path idealTriangleWalk(TetPtr T, int v, ArcFn arc) const {
        int w[3], k = 0;
        for (int x = 0; x < 4; ++x)
            if (x != v)
                w[k++] = x;
        Path ans;
        for (int i = 0; i < 3; ++i) {
            int wa = w[i], wb = w[(i + 1) % 3];
            int m = 6 - v - wa - wb;
            auto t = T->triangle(m);
            Perm<n + 1> Q = T->triangleMapping(m);
            int lv = Q.pre(v);
            ans.emplace_back(arc(t->index(), lv),
                Q[(lv + 2) % 3] == wa ? 1 : -1);
        }
        return ans;
    }

    auto threeFace(unsigned long idx) const {
        if constexpr (n == 3)
            return tri.simplex(idx);
        else
            return tri.template face<3>(idx);
    }

    void buildStd(Pi1Complex& cx) const {
        const auto& nic = cd.nicIx;
        const auto& ic = cd.icIx;
        auto ptFn = [&](unsigned long e, int end) {
            return stdIdealPoint(e, end);
        };
        auto arcFn = [&](unsigned long f, int v) { return stdArc(f, v); };

        cx.nVertices = nic[0].size() + ic[0].size();
        cx.edges.resize(nic[1].size() + ic[1].size());
        for (unsigned long j = 0; j < nic[1].size(); ++j) {
            auto e = tri.edge(nic[1][j]);
            cx.edges[j] = { stdEdgeEnd(e, 0), stdEdgeEnd(e, 1) };
        }
        for (unsigned long q = 0; q < ic[1].size(); ++q) {
            auto f = tri.triangle(ic[1][q] / 3);
            int v = ic[1][q] % 3;
            cx.edges[nic[1].size() + q] = {
                sidePoint(f, (v + 1) % 3, v, ptFn),
                sidePoint(f, (v + 2) % 3, v, ptFn) };
        }
        cx.faces.resize(nic[2].size() + ic[2].size());
        for (unsigned long j = 0; j < nic[2].size(); ++j)
            cx.faces[j] = triangleWalk(tri.triangle(nic[2][j]), arcFn);
        for (unsigned long q = 0; q < ic[2].size(); ++q)
            cx.faces[nic[2].size() + q] = idealTriangleWalk(
                threeFace(ic[2][q] / 4), ic[2][q] % 4, arcFn);
    }

    /**
     * Calls f(s, V, d, rho, xLocal...) for every non-ideal MIX k-cell
     * C(tau, rho) with dim rho - dim tau = k (k = 1 or 2): s is the
     * top simplex of rho's embedding 0, V maps rho-local vertices to s,
     * and tauL is the rho-local mask of tau.
     */
    template <typename F>
    void forEachCube(int k, F&& f) const {
        for (int d = k; d <= n; ++d)
            for (unsigned long pos = 0; pos < cd.nicIx[d].size(); ++pos) {
                auto [s, V] = home(d, cd.nicIx[d][pos]);
                unsigned full = (1u << (d + 1)) - 1;
                for (unsigned tauL = 1; tauL < full; ++tauL)
                    if (std::popcount(tauL) == d + 1 - k)
                        f(s, V, d, cd.nicIx[d][pos], tauL);
            }
    }

    void buildMix(Pi1Complex& cx) const {
        const auto& ic = cd.icIx;
        auto ptFn = [&](unsigned long e, int end) {
            return mixIdealPoint(e, end);
        };
        auto arcFn = [&](unsigned long f, int v) { return mixArc(f, v); };

        cx.nVertices = cd.numMixCells[0];
        cx.edges.assign(cd.numMixCells[1], { 0, 0 });
        std::vector<char> seen(cd.numMixCells[1], 0);
        forEachCube(1, [&](const Simplex<n>* s, Perm<n + 1> V, int d,
                unsigned long rho, unsigned tauL) {
            unsigned T = imageMask(V, tauL);
            unsigned R = imageMask(V, (1u << (d + 1)) - 1);
            auto [idx, up] = mix1(s, T, R);
            unsigned long lo = mixLow(s, T, R), hi = mixBary(d, rho);
            cx.edges[idx] = up ? std::make_pair(lo, hi) :
                std::make_pair(hi, lo);
            if (seen[idx]++)
                fail("a cube edge is listed twice");
        });
        for (unsigned long q = 0; q < ic[1].size(); ++q) {
            auto f = tri.triangle(ic[1][q] / 3);
            int v = ic[1][q] % 3;
            unsigned long idx = mc.nonIdealCount(1) + q;
            cx.edges[idx] = { sidePoint(f, (v + 1) % 3, v, ptFn),
                sidePoint(f, (v + 2) % 3, v, ptFn) };
            seen[idx] = 1;
        }
        for (auto x : seen)
            if (! x)
                fail("a cube edge is missing");

        cx.faces.assign(cd.numMixCells[2], {});
        forEachCube(2, [&](const Simplex<n>* s, Perm<n + 1> V, int d,
                unsigned long rho, unsigned tauL) {
            unsigned full = (1u << (d + 1)) - 1;
            int x = std::countr_zero(full & ~tauL);
            int y = std::countr_zero(full & ~tauL & ~(1u << x));
            unsigned T = imageMask(V, tauL);
            unsigned Tx = T | (1u << V[x]), Ty = T | (1u << V[y]);
            unsigned R = imageMask(V, full);
            unsigned long idx;
            int fs;
            if (! mc.cell(s, T, R, idx, fs))
                fail("a square is missing");
            auto [c1, u1] = mix1(s, T, Tx);
            auto [c2, u2] = mix1(s, Tx, R);
            auto [c3, u3] = mix1(s, Ty, R);
            auto [c4, u4] = mix1(s, T, Ty);
            Path w { { c1, u1 ? 1 : -1 }, { c2, u2 ? 1 : -1 },
                { c3, u3 ? -1 : 1 }, { c4, u4 ? -1 : 1 } };
            if (d == 2) {
                int v = std::countr_zero(tauL);
                if (faceVertexIdeal(2, rho, v))
                    w.emplace_back(mixArc(rho, v),
                        x == (v + 1) % 3 ? 1 : -1);
            }
            if (! cx.faces[idx].empty())
                fail("a square is listed twice");
            cx.faces[idx] = std::move(w);
        });
        for (unsigned long q = 0; q < ic[2].size(); ++q)
            cx.faces[mc.nonIdealCount(2) + q] = idealTriangleWalk(
                threeFace(ic[2][q] / 4), ic[2][q] % 4, arcFn);
    }

    void buildDual(Pi1Complex& cx) const {
        const auto& dc = cd.dcIx;
        cx.nVertices = dc[0].size();
        cx.edges.resize(dc[1].size());
        for (unsigned long j = 0; j < dc[1].size(); ++j) {
            auto F = tri.template face<n - 1>(dc[1][j]);
            cx.edges[j] = { F->embedding(0).simplex()->index(),
                F->embedding(1).simplex()->index() };
        }
        cx.faces.resize(dc[2].size());
        for (unsigned long j = 0; j < dc[2].size(); ++j) {
            auto E = tri.template face<n - 2>(dc[2][j]);
            auto& w = cx.faces[j];
            for (const auto& emb : *E) {
                auto s = emb.simplex();
                int g = emb.vertices()[n];
                auto F = s->template face<n - 1>(g);
                const auto& e1 = F->embedding(1);
                w.emplace_back(mustPos(dc[1], F->index()),
                    (e1.simplex() == s && e1.face() == g) ? 1 : -1);
            }
        }
    }

    void buildStdBdry(Pi1Complex& cx) const {
        const Pi1Complex& S = *cd.pi1Complex(STD_coord);
        const auto& nic = cd.nicIx;
        const auto& ic = cd.icIx;
        const auto& bc = cd.bcIx;
        std::vector<long> vm(S.nVertices, -1), em(S.edges.size(), -1),
            fm(S.faces.size(), -1);
        for (unsigned long p = 0; p < nic[0].size(); ++p)
            vm[p] = posIn(bc[0], nic[0][p]);
        for (unsigned long q = 0; q < ic[0].size(); ++q)
            vm[nic[0].size() + q] = bc[0].size() + q;
        for (unsigned long j = 0; j < nic[1].size(); ++j)
            em[j] = posIn(bc[1], nic[1][j]);
        for (unsigned long q = 0; q < ic[1].size(); ++q)
            em[nic[1].size() + q] = bc[1].size() + q;
        for (unsigned long j = 0; j < nic[2].size(); ++j)
            fm[j] = posIn(bc[2], nic[2][j]);
        for (unsigned long q = 0; q < ic[2].size(); ++q)
            fm[nic[2].size() + q] = bc[2].size() + q;
        restrictComplex(S, vm, em, fm, cx);
    }

    void buildMixBdry(Pi1Complex& cx) const {
        const Pi1Complex& X = *cd.pi1Complex(MIX_coord);
        std::vector<long> vm(X.nVertices), em(X.edges.size()),
            fm(X.faces.size());
        for (unsigned long i = 0; i < vm.size(); ++i)
            vm[i] = posIn(cd.mbIx[0], i);
        for (unsigned long i = 0; i < em.size(); ++i)
            em[i] = posIn(cd.mbIx[1], i);
        for (unsigned long i = 0; i < fm.size(); ++i)
            fm[i] = posIn(cd.mbIx[2], i);
        restrictComplex(X, vm, em, fm, cx);
    }

    // ------------------------------------------------------------------
    // The boundary dual complex
    // ------------------------------------------------------------------

    /**
     * An incidence of a boundary codimension-2 face E with a boundary
     * facet: the facet (its position in bcIx[n-1]) and the facet-local
     * vertex opposite the copy of E.
     */
    struct Inc {
        unsigned long A;
        int x;
        bool operator == (const Inc&) const = default;
    };

    /**
     * For each boundary codimension-2 face (position in bcIx[n-2]): its
     * two incidences, the tail of the boundary dual edge first.
     */
    std::vector<std::array<Inc, 2>> bdryIncidences() const {
        const auto& bc = cd.bcIx;
        std::vector<std::vector<std::pair<unsigned, Inc>>> inc(
            bc[n - 2].size());
        for (unsigned long a = 0; a < bc[n - 1].size(); ++a) {
            auto A = tri.template face<n - 1>(bc[n - 1][a]);
            for (int x = 0; x < n; ++x) {
                unsigned tauL = ((1u << n) - 1) & ~(1u << x);
                auto E = A->template face<n - 2>(x);
                inc[mustPos(bc[n - 2], E->index())].push_back(
                    { tauL, Inc { a, x } });
            }
        }
        std::vector<std::array<Inc, 2>> ans(inc.size());
        for (unsigned long e = 0; e < inc.size(); ++e) {
            if (inc[e].size() != 2)
                fail("a boundary face is not in exactly two boundary "
                    "facets");
            auto& l = inc[e];
            // Order by facet, then by the facet-local mask.
            if (std::tie(l[1].second.A, l[1].first) <
                    std::tie(l[0].second.A, l[0].first))
                std::swap(l[0], l[1]);
            ans[e] = { l[0].second, l[1].second };
        }
        return ans;
    }

    /**
     * The result of crossing a boundary codimension-2 face: the boundary
     * facet reached, as (simplex, facet number), the vertex labels "in"
     * (opposite the entry face in the final simplex), the relabelling
     * map (start simplex -> final simplex), and the interior dual edges
     * crossed.
     */
    struct Crossing {
        const Simplex<n>* s;
        int out;
        int in;
        Perm<n + 1> cur;
        Path dualPath;
    };

    /**
     * Starting at the boundary facet opposite f in s, crosses the
     * boundary codimension-2 face of that facet opposite x (a vertex of
     * s other than f), walking around that face through the interior.
     */
    Crossing cross(const Simplex<n>* s, int f, int x) const {
        Crossing c { s, x, f, Perm<n + 1>(), {} };
        size_t guard = 0;
        while (c.s->adjacentSimplex(c.out)) {
            auto F = c.s->template face<n - 1>(c.out);
            const auto& e0 = F->embedding(0);
            c.dualPath.emplace_back(mustPos(cd.dcIx[1], F->index()),
                (e0.simplex() == c.s && e0.face() == c.out) ? 1 : -1);
            Perm<n + 1> g = c.s->adjacentGluing(c.out);
            int in = g[c.out], out = g[c.in];
            c.s = c.s->adjacentSimplex(c.out);
            c.cur = g * c.cur;
            c.in = in;
            c.out = out;
            if (++guard > 8 * tri.size() + 8)
                fail("walking around a boundary face does not end");
        }
        return c;
    }

    unsigned long bdryFacetPos(const Simplex<n>* s, int f) const {
        return mustPos(cd.bcIx[n - 1], s->template face<n - 1>(f)->index());
    }

    void buildDualBdry(Pi1Complex& cx) const {
        const auto& bc = cd.bcIx;
        auto inc = bdryIncidences();
        cx.nVertices = bc[n - 1].size();
        cx.edges.resize(bc[n - 2].size());
        for (unsigned long e = 0; e < inc.size(); ++e)
            cx.edges[e] = { inc[e][0].A, inc[e][1].A };

        // A starting incidence for each boundary codimension-3 face.
        struct Start { unsigned long A; unsigned maskA; };
        std::vector<long> have(bc[n - 3].size(), -1);
        std::vector<Start> start(bc[n - 3].size());
        for (unsigned long a = 0; a < bc[n - 1].size(); ++a) {
            auto A = tri.template face<n - 1>(bc[n - 1][a]);
            for (unsigned m = 0; m < (1u << n); ++m) {
                if (std::popcount(m) != n - 2)
                    continue;
                unsigned long vidx;
                if constexpr (n == 3)
                    vidx = A->vertex(std::countr_zero(m))->index();
                else
                    vidx = A->template face<n - 3>(FaceNumbering<n - 1,
                        n - 3>::faceNumber(permFromMask<n>(m)))->index();
                unsigned long p = mustPos(bc[n - 3], vidx);
                if (have[p] < 0) {
                    have[p] = 1;
                    start[p] = { a, m };
                }
            }
        }

        cx.faces.resize(bc[n - 3].size());
        for (unsigned long p = 0; p < bc[n - 3].size(); ++p) {
            if (have[p] < 0)
                fail("a boundary face is in no boundary facet");
            auto A0 = tri.template face<n - 1>(bc[n - 1][start[p].A]);
            const auto& emb = A0->embedding(0);
            const Simplex<n>* s = emb.simplex();
            int f = emb.face();
            Perm<n + 1> VA = emb.vertices();
            unsigned TV = 0;
            for (int j = 0; j < n; ++j)
                if (start[p].maskA & (1u << j))
                    TV |= (1u << VA[j]);
            unsigned rest = ALL & ~TV & ~(1u << f);
            int x = std::countr_zero(rest);
            int y = std::countr_zero(rest & ~(1u << x));
            const auto s0 = s;
            const unsigned TV0 = TV;
            const int x0 = x, f0 = f;
            auto& w = cx.faces[p];
            size_t guard = 0;
            do {
                // Cross the face of the facet (s, f) opposite x.
                unsigned TE = ALL & ~(1u << f) & ~(1u << x);
                size_t eidx;
                MixCubes<n>::faceOf(s, TE, eidx);
                unsigned long e = mustPos(bc[n - 2], eidx);
                Inc here { bdryFacetPos(s, f),
                    s->template face<n - 1>(f)->embedding(0).vertices().
                        pre(x) };
                w.emplace_back(e, here == inc[e][0] ? 1 : -1);
                Crossing c = cross(s, f, x);
                unsigned TVn = imageMask(c.cur, TV);
                int xn = c.cur[y], yn = c.in;
                s = c.s;
                f = c.out;
                TV = TVn;
                x = xn;
                y = yn;
                if (++guard > 4 * bc[n - 1].size() * n + 8)
                    fail("walking around a boundary face does not close");
            } while (! (s == s0 && TV == TV0 && x == x0 && f == f0));
        }
    }

    void build(homology_coordinate_system hcs, Pi1Complex& cx) const {
        switch (hcs) {
            case STD_coord: buildStd(cx); break;
            case MIX_coord: buildMix(cx); break;
            case DUAL_coord: buildDual(cx); break;
            case STD_BDRY_coord: buildStdBdry(cx); break;
            case MIX_BDRY_coord: buildMixBdry(cx); break;
            case DUAL_BDRY_coord: buildDualBdry(cx); break;
            default: fail("unsupported coordinate system");
        }
        checkClosed(cx);
    }

    // ------------------------------------------------------------------
    // Locators, corners and base points
    // ------------------------------------------------------------------

    /**
     * Fills in the corner and component; returns false for an invalid
     * request.  comp is Regina's index of the boundary component (or -1),
     * and ideal says whether it is ideal.
     */
    bool resolve(const GroupPresLocator& g, Corner& corner, long& comp,
            bool& ideal) const {
        homology_coordinate_system hcs = *g.hcs;
        bool bdry;
        switch (hcs) {
            case STD_coord: case DUAL_coord: case MIX_coord:
                bdry = false; break;
            case STD_BDRY_coord: case DUAL_BDRY_coord: case MIX_BDRY_coord:
                bdry = true; break;
            default:
                return false;
        }
        if (tri.isEmpty())
            return false;
        ideal = false;
        comp = -1;
        if (! bdry) {
            if (g.sub_man != whole_manifold || g.component)
                return false;
            if (! tri.isConnected())
                return false;
            if (g.corner) {
                corner = *g.corner;
                if (corner.simplex >= tri.size() || corner.vertex < 0 ||
                        corner.vertex > n)
                    return false;
                corner.facet = -1;
            } else {
                auto s = tri.simplex(0);
                int v = 0;
                for (int a = 0; a <= n; ++a)
                    if (! s->vertex(a)->isIdeal()) {
                        v = a;
                        break;
                    }
                corner = Corner(0, v, -1);
            }
            return true;
        }

        // Boundary coordinate systems: find the boundary component.
        if (g.sub_man == whole_manifold) {
            if (g.component || tri.countBoundaryComponents() != 1)
                return false;
            comp = 0;
        } else {
            const auto& list = (g.sub_man == standard_boundary ?
                cd.stdBdryCompRegina : cd.idBdryCompRegina);
            if (g.component) {
                if (*g.component >= list.size())
                    return false;
                comp = list[*g.component];
            } else {
                if (list.size() != 1)
                    return false;
                comp = list[0];
            }
        }
        auto bcomp = tri.boundaryComponent(comp);
        ideal = bcomp->isIdeal();
        if (hcs == DUAL_BDRY_coord && (ideal || tri.isIdeal()))
            return false;

        if (! g.corner) {
            if (ideal) {
                const auto& e = bcomp->vertex(0)->embedding(0);
                corner = Corner(e.simplex()->index(), e.face(), -1);
            } else {
                const auto& e = bcomp->facet(0)->embedding(0);
                int f = e.face();
                corner = Corner(e.simplex()->index(), f == 0 ? 1 : 0, f);
            }
            return true;
        }
        corner = *g.corner;
        if (corner.simplex >= tri.size() || corner.vertex < 0 ||
                corner.vertex > n)
            return false;
        auto s = tri.simplex(corner.simplex);
        if (ideal) {
            auto v = s->vertex(corner.vertex);
            if (! v->isIdeal() || long(v->boundaryComponent()->index()) != comp)
                return false;
            corner.facet = -1;
            return true;
        }
        auto okFacet = [&](int f) {
            if (f < 0 || f > n || f == corner.vertex)
                return false;
            auto F = s->template face<n - 1>(f);
            return F->isBoundary() &&
                long(F->boundaryComponent()->index()) == comp;
        };
        if (corner.facet < 0) {
            for (int f = 0; f <= n; ++f)
                if (okFacet(f)) {
                    corner.facet = f;
                    return true;
                }
            return false;
        }
        return okFacet(corner.facet);
    }

    /**
     * The base vertex for a coordinate system and a resolved corner.
     */
    unsigned long baseVertex(homology_coordinate_system hcs,
            const Corner& c, bool ideal) const {
        auto s = tri.simplex(c.simplex);
        int i = c.vertex, j = (c.vertex + 1) % (n + 1);
        switch (hcs) {
            case STD_coord:
                return stdPoint(s, i, j);
            case MIX_coord:
                return mixBary(n, c.simplex);
            case DUAL_coord:
                return c.simplex;
            case STD_BDRY_coord:
                if (ideal)
                    return cd.bcIx[0].size() + (stdPoint(s, i, j) -
                        cd.nicIx[0].size());
                return mustPos(cd.bcIx[0], s->vertex(i)->index());
            case MIX_BDRY_coord:
                if (ideal)
                    return mustPos(cd.mbIx[0], mixPoint(s, i, j));
                return mustPos(cd.mbIx[0], mixBary(n - 1,
                    s->template face<n - 1>(c.facet)->index()));
            case DUAL_BDRY_coord:
                return bdryFacetPos(s, c.facet);
            default:
                fail("unsupported coordinate system");
        }
    }

    /**
     * Builds the presentation for a new locator, or returns false.
     */
    bool presentation(const GroupPresLocator& g, Pi1Data& d) const {
        Corner corner;
        long comp;
        bool ideal;
        if (! resolve(g, corner, comp, ideal))
            return false;
        const Pi1Complex* cx = cd.pi1Complex(*g.hcs);
        if (! cx)
            return false;
        d.hcs = *g.hcs;
        d.corner = corner;
        d.comp = comp;
        d.base = baseVertex(d.hcs, corner, ideal);
        if (comp >= 0) {
            d.vSel.assign(cx->nVertices, 0);
            d.eSel.assign(cx->edges.size(), 0);
            d.fSel.assign(cx->faces.size(), 0);
            for (unsigned long i = 0; i < cx->nVertices; ++i)
                d.vSel[i] = (long(cd.bdryCellLabel(d.hcs, 0, i)) == comp);
            for (unsigned long i = 0; i < cx->edges.size(); ++i)
                d.eSel[i] = (long(cd.bdryCellLabel(d.hcs, 1, i)) == comp);
            for (unsigned long i = 0; i < cx->faces.size(); ++i)
                d.fSel[i] = (long(cd.bdryCellLabel(d.hcs, 2, i)) == comp);
            if (! d.vSel[d.base])
                fail("the base point is not in its boundary component");
        }
        buildTree(*cx, d);
        return true;
    }

    static void buildTree(const Pi1Complex& cx, Pi1Data& d) {
        auto vOk = [&](unsigned long v) { return d.vSel.empty() || d.vSel[v]; };
        auto eOk = [&](unsigned long e) { return d.eSel.empty() || d.eSel[e]; };
        auto fOk = [&](unsigned long f) { return d.fSel.empty() || d.fSel[f]; };

        std::vector<std::vector<std::pair<unsigned long, int>>> adj(
            cx.nVertices);
        for (unsigned long e = 0; e < cx.edges.size(); ++e)
            if (eOk(e)) {
                adj[cx.edges[e].first].emplace_back(e, 1);
                adj[cx.edges[e].second].emplace_back(e, -1);
            }
        d.parent.assign(cx.nVertices, { -1, 0 });
        std::vector<char> seen(cx.nVertices, 0);
        d.order.clear();
        d.order.push_back(d.base);
        seen[d.base] = 1;
        for (size_t h = 0; h < d.order.size(); ++h) {
            unsigned long x = d.order[h];
            for (auto [e, s] : adj[x]) {
                unsigned long y = (s > 0 ? cx.edges[e].second :
                    cx.edges[e].first);
                if (! seen[y]) {
                    seen[y] = 1;
                    d.parent[y] = { long(e), s };
                    d.order.push_back(y);
                }
            }
        }
        for (unsigned long v = 0; v < cx.nVertices; ++v)
            if (vOk(v) && ! seen[v])
                fail("the 1-skeleton is not connected");

        std::vector<char> tree(cx.edges.size(), 0);
        for (auto v : d.order)
            if (d.parent[v].first >= 0)
                tree[d.parent[v].first] = 1;
        d.gen.assign(cx.edges.size(), -1);
        unsigned long nGen = 0;
        for (unsigned long e = 0; e < cx.edges.size(); ++e)
            if (eOk(e) && ! tree[e])
                d.gen[e] = nGen++;
        d.pres = GroupPresentation(nGen);
        d.relFace.clear();
        for (unsigned long f = 0; f < cx.faces.size(); ++f) {
            if (! fOk(f))
                continue;
            GroupExpression w;
            for (auto [e, s] : cx.faces[f]) {
                if (! eOk(e))
                    fail("a 2-cell has an edge outside its component");
                if (d.gen[e] >= 0)
                    w.addTermLast(d.gen[e], s);
            }
            w.simplify(true);
            if (w.countTerms() > 0) {
                d.pres.addRelation(std::move(w));
                d.relFace.push_back(f);
            }
        }
    }

    // ------------------------------------------------------------------
    // Maps between the 2-complexes
    // ------------------------------------------------------------------

    /**
     * The path in MIX (or MIX_BDRY, translated by mb) down the chain of
     * faces R_k = first k+1 entries of chain, from the barycentre of the
     * whole chain to its first vertex (or the ideal point there).
     */
    Path mixDown(const Simplex<n>* s, const std::vector<int>& chain,
            const std::vector<std::vector<unsigned long>>* mb) const {
        Path ans;
        for (size_t k = chain.size() - 1; k >= 1; --k) {
            unsigned R = 0, T = 0;
            for (size_t j = 0; j <= k; ++j)
                R |= (1u << chain[j]);
            T = R & ~(1u << chain[k]);
            auto [idx, up] = mix1(s, T, R);
            unsigned long c = mb ? mustPos((*mb)[1], idx) : idx;
            ans.emplace_back(c, up ? -1 : 1);
        }
        return ans;
    }

    /**
     * The vertices of s starting at i and going round cyclically,
     * leaving out skip (if skip >= 0).
     */
    static std::vector<int> cyclicFrom(int i, int skip) {
        std::vector<int> ans;
        for (int k = 0; k <= n; ++k) {
            int v = (i + k) % (n + 1);
            if (v != skip)
                ans.push_back(v);
        }
        return ans;
    }

    // STD -> MIX
    Pi1Map stdToMix(const Corner& c) const {
        const auto& nic = cd.nicIx;
        const auto& ic = cd.icIx;
        Pi1Map f;
        f.vmap.resize(nic[0].size() + ic[0].size());
        for (unsigned long p = 0; p < nic[0].size(); ++p)
            f.vmap[p] = mixBary(0, nic[0][p]);
        for (unsigned long q = 0; q < ic[0].size(); ++q)
            f.vmap[nic[0].size() + q] = mc.nonIdealCount(0) + q;
        f.emap.resize(nic[1].size() + ic[1].size());
        for (unsigned long j = 0; j < nic[1].size(); ++j)
            f.emap[j] = { { mc.blockOffset(1, 0) + 2 * j, 1 },
                { mc.blockOffset(1, 0) + 2 * j + 1, 1 } };
        for (unsigned long q = 0; q < ic[1].size(); ++q)
            f.emap[nic[1].size() + q] = { { mc.nonIdealCount(1) + q, 1 } };
        f.gamma = mixDown(tri.simplex(c.simplex), cyclicFrom(c.vertex, -1),
            nullptr);
        return f;
    }

    // DUAL -> MIX
    Pi1Map dualToMix() const {
        const auto& dc = cd.dcIx;
        Pi1Map f;
        f.vmap.resize(dc[0].size());
        for (unsigned long s = 0; s < dc[0].size(); ++s)
            f.vmap[s] = mixBary(n, s);
        f.emap.resize(dc[1].size());
        for (unsigned long j = 0; j < dc[1].size(); ++j) {
            auto F = tri.template face<n - 1>(dc[1][j]);
            for (int k = 0; k < 2; ++k) {
                const auto& e = F->embedding(k);
                auto [idx, up] = mix1(e.simplex(), ALL & ~(1u << e.face()),
                    ALL);
                // k = 0: from the simplex down to F; k = 1: up from F.
                f.emap[j].emplace_back(idx, k == 0 ? (up ? -1 : 1) :
                    (up ? 1 : -1));
            }
        }
        return f;
    }

    /**
     * For each non-ideal MIX 1-cell: the face rho (dimension d, index),
     * the rho-local mask of tau, and whether the cell runs up (from tau
     * to rho).
     */
    struct Mix1Info {
        int d = -1;
        unsigned long rho = 0;
        unsigned tauL = 0;
        bool up = false;
    };
    std::vector<Mix1Info> mix1Info() const {
        std::vector<Mix1Info> ans(cd.numMixCells[1]);
        forEachCube(1, [&](const Simplex<n>* s, Perm<n + 1> V, int d,
                unsigned long rho, unsigned tauL) {
            unsigned T = imageMask(V, tauL);
            unsigned R = imageMask(V, (1u << (d + 1)) - 1);
            auto [idx, up] = mix1(s, T, R);
            ans[idx] = { d, rho, tauL, up };
        });
        return ans;
    }

    /**
     * The chosen STD point c(rho) of a face, as a local node of a top
     * simplex containing it, given the face's mapping p into that
     * simplex: (a, a) for a vertex a that is not ideal, or (a, b) for
     * the ideal point near a on the edge from a to b.
     */
    std::pair<int, int> cLocal(int d, unsigned long rho,
            const Perm<n + 1>& p) const {
        for (int a = 0; a <= d; ++a)
            if (! faceVertexIdeal(d, rho, a))
                return { p[a], p[a] };
        return { p[0], p[1] };
    }

    /**
     * A path in the truncated 1-skeleton of s from local node u to local
     * node v, as STD 1-cells.  Local nodes are (a, a) for a vertex that
     * is not ideal and (a, b) for the ideal point near a on the edge to
     * b.  If avoid >= 0, the path stays in the facet opposite avoid.
     */
    Path localPath(const Simplex<n>* s, std::pair<int, int> u,
            std::pair<int, int> v, int avoid) const {
        auto node = [&](int a, int b) {
            return s->vertex(a)->isIdeal() ? a * (n + 1) + b :
                a * (n + 1) + a;
        };
        constexpr int N = (n + 1) * (n + 1);
        std::vector<std::vector<std::pair<int, std::pair<unsigned long,
            int>>>> adj(N);
        auto add = [&](int x, int y, unsigned long cell, int sign) {
            adj[x].push_back({ y, { cell, sign } });
            adj[y].push_back({ x, { cell, -sign } });
        };
        for (int a = 0; a <= n; ++a)
            for (int b = a + 1; b <= n; ++b) {
                if (a == avoid || b == avoid)
                    continue;
                int en = edgeNum(a, b);
                add(node(a, b), node(b, a), s->edge(en)->index(),
                    edgeEnd(s, en, a) == 0 ? 1 : -1);
            }
        for (int a = 0; a <= n; ++a) {
            if (a == avoid || ! s->vertex(a)->isIdeal())
                continue;
            for (int x = 0; x <= n; ++x)
                for (int y = x + 1; y <= n; ++y) {
                    if (x == a || y == a || x == avoid || y == avoid)
                        continue;
                    int tn = triNum(a, x, y);
                    Perm<n + 1> Q = s->triangleMapping(tn);
                    int lv = Q.pre(a);
                    add(node(a, x), node(a, y),
                        stdArc(s->triangle(tn)->index(), lv),
                        Q[(lv + 2) % 3] == x ? 1 : -1);
                }
        }
        int from = node(u.first, u.second), to = node(v.first, v.second);
        std::vector<int> par(N, -2);
        std::vector<std::pair<unsigned long, int>> step(N);
        std::vector<int> q { from };
        par[from] = -1;
        for (size_t h = 0; h < q.size(); ++h)
            for (auto [y, st] : adj[q[h]])
                if (par[y] == -2) {
                    par[y] = q[h];
                    step[y] = st;
                    q.push_back(y);
                }
        if (par[to] == -2)
            fail("no path inside a simplex");
        Path ans;
        for (int x = to; x != from; x = par[x])
            ans.push_back(step[x]);
        std::reverse(ans.begin(), ans.end());
        return ans;
    }

    /**
     * The local node of the low (tau) end of a MIX 1-cell, given a top
     * simplex s containing rho and rho's mapping p into it.
     */
    std::pair<int, int> lowNode(const Mix1Info& m, const Simplex<n>* s,
            const Perm<n + 1>& p) const {
        if (std::popcount(m.tauL) == 1) {
            int a = std::countr_zero(m.tauL);
            if (faceVertexIdeal(m.d, m.rho, a))
                return { p[a], p[1 - a] }; // rho is an edge here
        }
        unsigned T = imageMask(p, m.tauL);
        size_t fidx;
        int t = MixCubes<n>::faceOf(s, T, fidx);
        return cLocal(t, fidx, faceMap(s, T));
    }

    // MIX -> STD
    Pi1Map mixToStd(const Corner& c, const std::vector<Mix1Info>& info)
            const {
        const auto& nic = cd.nicIx;
        Pi1Map f;
        f.vmap.resize(cd.numMixCells[0]);
        for (int d = 0; d <= n; ++d)
            for (unsigned long pos = 0; pos < nic[d].size(); ++pos) {
                auto [s, V] = home(d, nic[d][pos]);
                auto nd = cLocal(d, nic[d][pos], V);
                f.vmap[mixBary(d, nic[d][pos])] = stdPoint(s, nd.first,
                    nd.second);
            }
        for (unsigned long q = 0; q < cd.icIx[0].size(); ++q)
            f.vmap[mc.nonIdealCount(0) + q] = nic[0].size() + q;

        f.emap.resize(cd.numMixCells[1]);
        for (unsigned long idx = 0; idx < mc.nonIdealCount(1); ++idx) {
            const Mix1Info& m = info[idx];
            auto [s, V] = home(m.d, m.rho);
            auto lo = lowNode(m, s, V);
            auto hi = cLocal(m.d, m.rho, V);
            Path p = localPath(s, lo, hi, -1);
            if (! m.up)
                appendPath(f.emap[idx], p, -1);
            else
                f.emap[idx] = std::move(p);
        }
        for (unsigned long q = 0; q < cd.icIx[1].size(); ++q)
            f.emap[mc.nonIdealCount(1) + q] = { { nic[1].size() + q, 1 } };

        auto P = tri.simplex(c.simplex);
        int i = c.vertex, j = (c.vertex + 1) % (n + 1);
        std::pair<int, int> b = P->vertex(i)->isIdeal() ?
            std::make_pair(i, j) : std::make_pair(i, i);
        f.gamma = localPath(P, b, cLocal(n, c.simplex, Perm<n + 1>()), -1);
        return f;
    }

    // ------------------------------------------------------------------
    // Star walks (MIX -> DUAL)
    // ------------------------------------------------------------------

    /**
     * Breadth-first search through the copies of a face in the top
     * simplices, moving across facets that contain the copy.
     */
    struct Star {
        std::map<std::pair<unsigned long, unsigned>,
            std::pair<std::pair<unsigned long, unsigned>,
            std::pair<unsigned long, int>>> par;
        std::pair<unsigned long, unsigned> root;
    };
    mutable std::map<std::pair<int, unsigned long>, Star> stars;

    const Star& star(int d, unsigned long idx) const {
        auto key = std::make_pair(d, idx);
        auto it = stars.find(key);
        if (it != stars.end())
            return it->second;
        Star st;
        auto [s0, V] = home(d, idx);
        st.root = { s0->index(), imageMask(V, (1u << (d + 1)) - 1) };
        st.par[st.root] = { st.root, { 0, 0 } };
        std::vector<std::pair<unsigned long, unsigned>> q { st.root };
        for (size_t h = 0; h < q.size(); ++h) {
            auto [si, T] = q[h];
            auto s = tri.simplex(si);
            for (int g = 0; g <= n; ++g) {
                if ((T & (1u << g)) || ! s->adjacentSimplex(g))
                    continue;
                auto F = s->template face<n - 1>(g);
                const auto& e0 = F->embedding(0);
                int sign = (e0.simplex() == s && e0.face() == g) ? 1 : -1;
                Perm<n + 1> gl = s->adjacentGluing(g);
                std::pair<unsigned long, unsigned> nx {
                    s->adjacentSimplex(g)->index(), imageMask(gl, T) };
                if (st.par.find(nx) == st.par.end()) {
                    st.par[nx] = { q[h], { mustPos(cd.dcIx[1], F->index()),
                        sign } };
                    q.push_back(nx);
                }
            }
        }
        return stars.emplace(key, std::move(st)).first->second;
    }

    /**
     * The dual path from the root copy of face (d, idx) to its copy
     * (s, T).
     */
    Path starPath(int d, unsigned long idx, unsigned long s, unsigned T)
            const {
        const Star& st = star(d, idx);
        Path ans;
        std::pair<unsigned long, unsigned> x { s, T };
        if (st.par.find(x) == st.par.end())
            fail("a copy of a face is not in its star");
        while (x != st.root) {
            const auto& pr = st.par.at(x);
            ans.push_back(pr.second);
            x = pr.first;
        }
        std::reverse(ans.begin(), ans.end());
        return ans;
    }

    /**
     * The face tau of rho (rho-local mask tauL), as (dimension, index).
     */
    std::pair<int, unsigned long> subFace(int d, unsigned long rho,
            unsigned tauL) const {
        auto [s, V] = home(d, rho);
        size_t fidx;
        int t = MixCubes<n>::faceOf(s, imageMask(V, tauL), fidx);
        return { t, fidx };
    }

    // MIX -> DUAL
    Pi1Map mixToDual(const std::vector<Mix1Info>& info) const {
        const auto& nic = cd.nicIx;
        Pi1Map f;
        f.vmap.resize(cd.numMixCells[0]);
        for (int d = 0; d <= n; ++d)
            for (unsigned long pos = 0; pos < nic[d].size(); ++pos)
                f.vmap[mixBary(d, nic[d][pos])] =
                    home(d, nic[d][pos]).first->index();
        for (unsigned long q = 0; q < cd.icIx[0].size(); ++q)
            f.vmap[mc.nonIdealCount(0) + q] =
                home(1, cd.icIx[0][q] / 2).first->index();

        f.emap.resize(cd.numMixCells[1]);
        for (unsigned long idx = 0; idx < mc.nonIdealCount(1); ++idx) {
            const Mix1Info& m = info[idx];
            if (std::popcount(m.tauL) == 1 &&
                    faceVertexIdeal(m.d, m.rho, std::countr_zero(m.tauL)))
                continue; // both ends go to the same simplex
            auto [s, V] = home(m.d, m.rho);
            auto [t, tau] = subFace(m.d, m.rho, m.tauL);
            Path p = starPath(t, tau, s->index(), imageMask(V, m.tauL));
            // p runs from vmap(tau end) to vmap(rho end).
            if (m.up)
                f.emap[idx] = std::move(p);
            else
                appendPath(f.emap[idx], p, -1);
        }
        for (unsigned long q = 0; q < cd.icIx[1].size(); ++q) {
            auto fc = tri.triangle(cd.icIx[1][q] / 3);
            int v = cd.icIx[1][q] % 3;
            auto [s, V] = home(2, fc->index());
            // tail on side (v+1)%3, head on side (v+2)%3
            Path ans;
            for (int k = 1; k <= 2; ++k) {
                int m = (v + k) % 3;
                unsigned sideL = 7u & ~(1u << m);
                auto e = fc->edge(m);
                Path p = starPath(1, e->index(), s->index(),
                    imageMask(V, sideL));
                appendPath(ans, p, k == 1 ? 1 : -1);
            }
            reducePath(ans);
            f.emap[mc.nonIdealCount(1) + q] = std::move(ans);
        }
        return f;
    }

    // ------------------------------------------------------------------
    // Boundary maps
    // ------------------------------------------------------------------

    // MIX_BDRY -> MIX: the inclusion, with the base path for a corner.
    Pi1Map mixBdryToMix(const Corner& c, bool ideal) const {
        Pi1Map f;
        f.vmap = cd.mbIx[0];
        f.emap.resize(cd.mbIx[1].size());
        for (unsigned long i = 0; i < cd.mbIx[1].size(); ++i)
            f.emap[i] = { { cd.mbIx[1][i], 1 } };
        auto P = tri.simplex(c.simplex);
        if (ideal)
            f.gamma = mixDown(P, cyclicFrom(c.vertex, -1), nullptr);
        else {
            auto [idx, up] = mix1(P, ALL & ~(1u << c.facet), ALL);
            f.gamma = { { idx, up ? -1 : 1 } };
        }
        return f;
    }

    // STD_BDRY -> MIX_BDRY
    Pi1Map stdBdryToMixBdry(const Corner& c, bool ideal) const {
        const auto& bc = cd.bcIx;
        const auto& mb = cd.mbIx;
        Pi1Map f;
        f.vmap.resize(bc[0].size() + cd.icIx[0].size());
        for (unsigned long p = 0; p < bc[0].size(); ++p)
            f.vmap[p] = mustPos(mb[0], mixBary(0, bc[0][p]));
        for (unsigned long q = 0; q < cd.icIx[0].size(); ++q)
            f.vmap[bc[0].size() + q] = mustPos(mb[0],
                mc.nonIdealCount(0) + q);
        f.emap.resize(bc[1].size() + cd.icIx[1].size());
        for (unsigned long j = 0; j < bc[1].size(); ++j)
            for (int a = 0; a < 2; ++a)
                f.emap[j].emplace_back(mustPos(mb[1],
                    mc.blockOffset(1, 0) + 2 * bc[1][j] + a), 1);
        for (unsigned long q = 0; q < cd.icIx[1].size(); ++q)
            f.emap[bc[1].size() + q] = { { mustPos(mb[1],
                mc.nonIdealCount(1) + q), 1 } };
        if (! ideal)
            f.gamma = mixDown(tri.simplex(c.simplex),
                cyclicFrom(c.vertex, c.facet), &mb);
        return f;
    }

    /**
     * For each boundary face (dimension d < n, position in bcIx[d]): a
     * boundary facet containing it, as (simplex, facet number), and the
     * face's mapping into that simplex.
     */
    struct BHome {
        const Simplex<n>* s = nullptr;
        int f = -1;
        Perm<n + 1> p;
    };
    std::vector<std::vector<BHome>> bdryHomes() const {
        std::vector<std::vector<BHome>> ans(n);
        for (int d = 0; d < n; ++d)
            ans[d].resize(cd.bcIx[d].size());
        for (unsigned long a = 0; a < cd.bcIx[n - 1].size(); ++a) {
            const auto& emb = tri.template face<n - 1>(cd.bcIx[n - 1][a])->
                embedding(0);
            auto s = emb.simplex();
            int f = emb.face();
            unsigned RF = ALL & ~(1u << f);
            for (unsigned T = 1; T <= ALL; ++T) {
                if ((T & ~RF) != 0)
                    continue;
                size_t fidx;
                int d = MixCubes<n>::faceOf(s, T, fidx);
                unsigned long p = mustPos(cd.bcIx[d], fidx);
                if (! ans[d][p].s)
                    ans[d][p] = { s, f, faceMap(s, T) };
            }
        }
        return ans;
    }

    // MIX_BDRY -> STD_BDRY
    Pi1Map mixBdryToStdBdry(const Corner& c, bool ideal,
            const std::vector<Mix1Info>& info) const {
        const auto& bc = cd.bcIx;
        const auto& mb = cd.mbIx;
        auto homes = bdryHomes();
        auto toB = [&](const Path& p) {
            Path ans;
            for (auto [e, s] : p) {
                // STD whole-manifold cell -> STD_BDRY cell
                if (e < cd.nicIx[1].size())
                    ans.emplace_back(mustPos(bc[1], e), s);
                else
                    ans.emplace_back(bc[1].size() +
                        (e - cd.nicIx[1].size()), s);
            }
            return ans;
        };
        auto stdB0 = [&](unsigned long whole) -> unsigned long {
            if (whole < cd.nicIx[0].size())
                return mustPos(bc[0], cd.nicIx[0][whole]);
            return bc[0].size() + (whole - cd.nicIx[0].size());
        };
        Pi1Map f;
        f.vmap.resize(mb[0].size());
        for (unsigned long i = 0; i < mb[0].size(); ++i) {
            unsigned long x = mb[0][i];
            if (x >= mc.nonIdealCount(0)) {
                f.vmap[i] = bc[0].size() + (x - mc.nonIdealCount(0));
                continue;
            }
            int d = mc.tauDim(0, x);
            unsigned long pos = x - mc.blockOffset(0, d);
            unsigned long rho = cd.nicIx[d][pos];
            const BHome& h = homes[d][mustPos(bc[d], rho)];
            auto nd = cLocal(d, rho, h.p);
            f.vmap[i] = stdB0(stdPoint(h.s, nd.first, nd.second));
        }
        f.emap.resize(mb[1].size());
        for (unsigned long i = 0; i < mb[1].size(); ++i) {
            unsigned long x = mb[1][i];
            if (x >= mc.nonIdealCount(1)) {
                f.emap[i] = { { bc[1].size() + (x - mc.nonIdealCount(1)),
                    1 } };
                continue;
            }
            const Mix1Info& m = info[x];
            const BHome& h = homes[m.d][mustPos(bc[m.d], m.rho)];
            auto lo = lowNode(m, h.s, h.p);
            auto hi = cLocal(m.d, m.rho, h.p);
            Path p = toB(localPath(h.s, lo, hi, h.f));
            if (m.up)
                f.emap[i] = std::move(p);
            else
                appendPath(f.emap[i], p, -1);
        }
        if (! ideal) {
            auto P = tri.simplex(c.simplex);
            auto F = P->template face<n - 1>(c.facet);
            Perm<n + 1> VF = F->embedding(0).vertices();
            auto nd = cLocal(n - 1, F->index(), VF);
            f.gamma = toB(localPath(P, { c.vertex, c.vertex }, nd, c.facet));
        }
        return f;
    }

    // DUAL_BDRY -> MIX_BDRY
    Pi1Map dualBdryToMixBdry() const {
        const auto& bc = cd.bcIx;
        const auto& mb = cd.mbIx;
        auto inc = bdryIncidences();
        Pi1Map f;
        f.vmap.resize(bc[n - 1].size());
        for (unsigned long a = 0; a < bc[n - 1].size(); ++a)
            f.vmap[a] = mustPos(mb[0], mixBary(n - 1, bc[n - 1][a]));
        f.emap.resize(bc[n - 2].size());
        for (unsigned long e = 0; e < inc.size(); ++e)
            for (int k = 0; k < 2; ++k) {
                auto A = tri.template face<n - 1>(bc[n - 1][inc[e][k].A]);
                const auto& emb = A->embedding(0);
                auto s = emb.simplex();
                unsigned R = ALL & ~(1u << emb.face());
                unsigned T = R & ~(1u << emb.vertices()[inc[e][k].x]);
                auto [idx, up] = mix1(s, T, R);
                // k = 0: from the facet down to E; k = 1: up to the facet
                f.emap[e].emplace_back(mustPos(mb[1], idx),
                    k == 0 ? (up ? -1 : 1) : (up ? 1 : -1));
            }
        return f;
    }

    /**
     * The boundary analogue of Star: copies of a boundary face in the
     * boundary facets, moving across boundary codimension-2 faces.
     * States are (simplex, facet number, mask of the copy).
     */
    struct BStar {
        std::map<std::array<unsigned long, 3>, std::pair<
            std::array<unsigned long, 3>, std::pair<unsigned long, int>>>
            par;
        std::array<unsigned long, 3> root;
    };
    mutable std::map<std::pair<int, unsigned long>, BStar> bstars;

    const BStar& bstar(int d, unsigned long idx,
            const std::vector<std::vector<BHome>>& homes,
            const std::vector<std::array<Inc, 2>>& inc) const {
        auto key = std::make_pair(d, idx);
        auto it = bstars.find(key);
        if (it != bstars.end())
            return it->second;
        BStar st;
        const BHome& h = homes[d][mustPos(cd.bcIx[d], idx)];
        unsigned full = imageMask(h.p, (1u << (d + 1)) - 1);
        st.root = { h.s->index(), (unsigned long)h.f, full };
        st.par[st.root] = { st.root, { 0, 0 } };
        std::vector<std::array<unsigned long, 3>> q { st.root };
        for (size_t qh = 0; qh < q.size(); ++qh) {
            auto s = tri.simplex(q[qh][0]);
            int f = q[qh][1];
            unsigned T = q[qh][2];
            for (int x = 0; x <= n; ++x) {
                if (x == f || (T & (1u << x)))
                    continue;
                // cross the boundary face of facet f opposite x
                unsigned TE = ALL & ~(1u << f) & ~(1u << x);
                size_t eidx;
                MixCubes<n>::faceOf(s, TE, eidx);
                unsigned long e = mustPos(cd.bcIx[n - 2], eidx);
                Inc here { bdryFacetPos(s, f),
                    s->template face<n - 1>(f)->embedding(0).vertices().
                        pre(x) };
                Crossing c = cross(s, f, x);
                std::array<unsigned long, 3> nx { c.s->index(),
                    (unsigned long)c.out, imageMask(c.cur, T) };
                if (st.par.find(nx) == st.par.end()) {
                    st.par[nx] = { q[qh], { e, here == inc[e][0] ? 1 :
                        -1 } };
                    q.push_back(nx);
                }
            }
        }
        return bstars.emplace(key, std::move(st)).first->second;
    }

    // MIX_BDRY -> DUAL_BDRY
    Pi1Map mixBdryToDualBdry(const std::vector<Mix1Info>& info) const {
        const auto& bc = cd.bcIx;
        const auto& mb = cd.mbIx;
        auto homes = bdryHomes();
        auto inc = bdryIncidences();
        auto homeFacet = [&](int d, unsigned long rho) {
            const BHome& h = homes[d][mustPos(bc[d], rho)];
            return bdryFacetPos(h.s, h.f);
        };
        Pi1Map f;
        f.vmap.resize(mb[0].size());
        for (unsigned long i = 0; i < mb[0].size(); ++i) {
            unsigned long x = mb[0][i];
            int d = mc.tauDim(0, x);
            if (d < 0)
                fail("an ideal cell in the boundary dual complex");
            f.vmap[i] = homeFacet(d, cd.nicIx[d][x - mc.blockOffset(0, d)]);
        }
        f.emap.resize(mb[1].size());
        for (unsigned long i = 0; i < mb[1].size(); ++i) {
            const Mix1Info& m = info[mb[1][i]];
            const BHome& h = homes[m.d][mustPos(bc[m.d], m.rho)];
            auto [t, tau] = subFace(m.d, m.rho, m.tauL);
            const BStar& st = bstar(t, tau, homes, inc);
            std::array<unsigned long, 3> x { h.s->index(),
                (unsigned long)h.f, imageMask(h.p, m.tauL) };
            if (st.par.find(x) == st.par.end())
                fail("a copy of a boundary face is not in its star");
            Path p;
            while (x != st.root) {
                const auto& pr = st.par.at(x);
                p.push_back(pr.second);
                x = pr.first;
            }
            std::reverse(p.begin(), p.end());
            if (m.up)
                f.emap[i] = std::move(p);
            else
                appendPath(f.emap[i], p, -1);
        }
        return f;
    }

    // ------------------------------------------------------------------
    // Putting the maps together
    // ------------------------------------------------------------------

    /**
     * The map of 1-skeleta for a new HomGroupPresLocator, between the
     * complexes of D and R.  Returns false if there is no canonical map.
     */
    bool buildMap(const Pi1Data& D, const Pi1Data& R, Pi1Map& out) const {
        bool dB = (D.comp >= 0), rB = (R.comp >= 0);
        if (D.corner.simplex != R.corner.simplex)
            return false;
        if (rB) {
            if (! dB || D.comp != R.comp)
                return false;
            if (D.corner != R.corner)
                return false;
        }
        bool ideal = dB && tri.boundaryComponent(D.comp)->isIdeal();
        std::vector<Mix1Info> info = mix1Info();

        auto up = [&](homology_coordinate_system h, const Corner& c) {
            switch (h) {
                case STD_coord: return stdToMix(c);
                case DUAL_coord: return dualToMix();
                case MIX_coord: return identityMap(cd.pi1Complex(MIX_coord));
                case STD_BDRY_coord: return stdBdryToMixBdry(c, ideal);
                case DUAL_BDRY_coord: return dualBdryToMixBdry();
                case MIX_BDRY_coord:
                    return identityMap(cd.pi1Complex(MIX_BDRY_coord));
                default: fail("unsupported coordinate system");
            }
        };
        auto down = [&](homology_coordinate_system h, const Corner& c) {
            switch (h) {
                case STD_coord: return mixToStd(c, info);
                case DUAL_coord: return mixToDual(info);
                case MIX_coord: return identityMap(cd.pi1Complex(MIX_coord));
                case STD_BDRY_coord: return mixBdryToStdBdry(c, ideal, info);
                case DUAL_BDRY_coord: return mixBdryToDualBdry(info);
                case MIX_BDRY_coord:
                    return identityMap(cd.pi1Complex(MIX_BDRY_coord));
                default: fail("unsupported coordinate system");
            }
        };
        Pi1Map f = up(D.hcs, D.corner);
        if (dB && ! rB)
            f = compose(mixBdryToMix(D.corner, ideal), f);
        out = compose(down(R.hcs, R.corner), f);
        return true;
    }

    // ------------------------------------------------------------------
    // Cells lifted to the universal cover (STD_coord and MIX_coord)
    // ------------------------------------------------------------------
    //
    // Every cell of STD_coord or MIX_coord is the image of a cell inside
    // one top simplex s (its "home"), and so is all of its boundary.  We
    // give each cell a base point (a 0-cell of its closure, chosen from
    // the cell alone), and lift it to the universal cover so that its base
    // point lies over the tree lift.  Then a face tau of the cell sigma
    // appears in the boundary of the lift of sigma at the translate given
    // by the word of any path, inside s, from the base point of sigma to
    // the base point of that copy of tau.  Since s is contractible and its
    // 2-cells are 2-cells of the complex, this word does not depend on
    // the path, as an element of pi_1.
    //
    // The orientations used here are canonical ones, not those of the
    // chain complexes: a simplex (or an ideal cell) is oriented by the
    // order of its vertices in the face's own vertex numbering, and a cube
    // C(tau, rho) by ordering its coordinates rho \ tau as rho numbers
    // its vertices.  The caller compares these with the stored chain
    // complexes and fixes the signs.
    //
    // Local points of s are numbered as follows.  STD_coord: vertex a is
    // a (for 0 <= a <= n), and the ideal point near vertex a on the edge
    // to b is pointBase + (n+1)a + b.  MIX_coord: the barycentre of the
    // face with vertex set mask is mask, and ideal points are as before.

    static constexpr unsigned pointBase = ALL + 1;
    static unsigned ptNode(int a, int b) {
        return pointBase + (n + 1) * a + b;
    }
    static constexpr unsigned nodeCount = pointBase + (n + 1) * (n + 1);

    /**
     * The local point of s at vertex a, or (if a is ideal) near a on the
     * edge towards b.
     */
    unsigned cornerNode(homology_coordinate_system hcs, const Simplex<n>* s,
            int a, int b) const {
        if (s->vertex(a)->isIdeal())
            return ptNode(a, b);
        return (hcs == STD_coord ? unsigned(a) : (1u << a));
    }

    struct LocalEdge {
        unsigned from, to;   // local points
        unsigned long cell;  // the 1-cell
        int dir;             // +1 if the 1-cell runs from -> to
    };

    std::vector<LocalEdge> localEdges(homology_coordinate_system hcs,
            const Simplex<n>* s) const {
        std::vector<LocalEdge> ans;
        bool mix = (hcs == MIX_coord);
        if (! mix) {
            for (int a = 0; a <= n; ++a)
                for (int b = a + 1; b <= n; ++b) {
                    int en = edgeNum(a, b);
                    ans.push_back({ cornerNode(hcs, s, a, b),
                        cornerNode(hcs, s, b, a),
                        mustPos(cd.nicIx[1], s->edge(en)->index()),
                        s->edgeMapping(en)[0] == a ? 1 : -1 });
                }
        } else {
            for (unsigned R = 1; R <= ALL; ++R) {
                if (std::popcount(R) < 2)
                    continue;
                for (int x = 0; x <= n; ++x) {
                    if (! (R & (1u << x)))
                        continue;
                    unsigned T = R & ~(1u << x);
                    auto [idx, up] = mix1(s, T, R);
                    unsigned lo;
                    if (std::popcount(T) == 1 &&
                            s->vertex(std::countr_zero(T))->isIdeal())
                        lo = ptNode(std::countr_zero(T), x);
                    else
                        lo = T;
                    ans.push_back({ lo, R, idx, up ? 1 : -1 });
                }
            }
        }
        // The ideal arcs, in each triangle at each ideal vertex.
        for (unsigned F = 1; F <= ALL; ++F) {
            if (std::popcount(F) != 3)
                continue;
            Perm<n + 1> Q = faceMap(s, F);
            size_t fidx;
            MixCubes<n>::faceOf(s, F, fidx);
            for (int lv = 0; lv < 3; ++lv) {
                int v = Q[lv];
                if (! s->vertex(v)->isIdeal())
                    continue;
                ans.push_back({ ptNode(v, Q[(lv + 2) % 3]),
                    ptNode(v, Q[(lv + 1) % 3]),
                    mix ? mixArc(fidx, lv) : stdArc(fidx, lv), 1 });
            }
        }
        return ans;
    }

    /**
     * For each local point of s: the word, in the generators of d, of a
     * path inside s from a fixed local point to it.  Points that do not
     * exist are left with no value.
     */
    std::vector<std::optional<GroupExpression>> localWords(
            homology_coordinate_system hcs, const Simplex<n>* s,
            const Pi1Data& d) const {
        auto edges = localEdges(hcs, s);
        std::vector<std::vector<std::pair<size_t, bool>>> adj(nodeCount);
        for (size_t i = 0; i < edges.size(); ++i) {
            adj[edges[i].from].emplace_back(i, true);
            adj[edges[i].to].emplace_back(i, false);
        }
        std::vector<std::optional<GroupExpression>> w(nodeCount);
        unsigned root = edges.front().from;
        w[root] = GroupExpression();
        std::vector<unsigned> queue { root };
        for (size_t q = 0; q < queue.size(); ++q) {
            unsigned u = queue[q];
            for (auto [i, forward] : adj[u]) {
                const auto& e = edges[i];
                unsigned v = (forward ? e.to : e.from);
                if (w[v])
                    continue;
                GroupExpression x = *w[u];
                if (d.gen[e.cell] >= 0)
                    x.addTermLast(d.gen[e.cell], forward ? e.dir : -e.dir);
                w[v] = std::move(x);
                queue.push_back(v);
            }
        }
        return w;
    }

    /**
     * The sign of the permutation taking the sequence seq of vertices of
     * s to the sequence ref (which holds the same vertices).
     */
    static int relSign(const std::vector<int>& seq,
            const std::vector<int>& ref) {
        std::vector<int> pos;
        for (int x : seq)
            pos.push_back(int(std::find(ref.begin(), ref.end(), x) -
                ref.begin()));
        return sortSign(pos);
    }

    /**
     * The vertices of s in the face spanned by mask, in the face's own
     * order.
     */
    static std::vector<int> faceOrder(const Simplex<n>* s, unsigned mask) {
        Perm<n + 1> m = faceMap(s, mask);
        std::vector<int> ans;
        for (int j = 0; j < std::popcount(mask); ++j)
            ans.push_back(m[j]);
        return ans;
    }

    /**
     * One face of a cell, seen inside the home simplex of the cell.
     */
    struct LocalFace {
        unsigned long cell;  // index in the chain complex
        int sign;            // canonical incidence sign
        unsigned base;       // the face's base point, as a local point
    };

    /**
     * A cell seen inside its home simplex: its base point and its faces.
     */
    struct LocalCell {
        const Simplex<n>* s;
        unsigned base;
        std::vector<LocalFace> faces;
    };

    // The ideal (k-1)-cell at vertex v of the k-face of s spanned by
    // mask: its index, its base point and its canonical vertex order.
    std::tuple<unsigned long, unsigned, std::vector<int>> idealCell(
            homology_coordinate_system hcs, const Simplex<n>* s,
            unsigned mask, int v) const {
        int k = std::popcount(mask) - 1;
        size_t fidx;
        MixCubes<n>::faceOf(s, mask, fidx);
        std::vector<int> ord = faceOrder(s, mask);
        int lv = int(std::find(ord.begin(), ord.end(), v) - ord.begin());
        std::vector<int> rest;
        for (int x : ord)
            if (x != v)
                rest.push_back(x);
        unsigned long base = (hcs == STD_coord ? cd.nicIx[k - 1].size() :
            mc.nonIdealCount(k - 1));
        unsigned long idx = base + mustPos(cd.icIx[k - 1],
            (k + 1) * fidx + lv);
        return { idx, ptNode(v, rest.front()), rest };
    }

    /**
     * The STD_coord or MIX_coord k-cell with the given index (k >= 1),
     * seen inside its home simplex.
     */
    LocalCell localCell(homology_coordinate_system hcs, int k,
            unsigned long idx) const {
        LocalCell c;
        bool mix = (hcs == MIX_coord);
        unsigned long nonIdeal = (mix ? mc.nonIdealCount(k) :
            cd.nicIx[k].size());
        if (idx >= nonIdeal) {
            // An ideal cell: the link of vertex lv of a (k+1)-face F.
            unsigned long code = cd.icIx[k][idx - nonIdeal];
            unsigned long fidx = code / (k + 2);
            int lv = int(code % (k + 2));
            auto [s, V] = home(k + 1, fidx);
            c.s = s;
            unsigned F = imageMask(V, (1u << (k + 2)) - 1);
            int v = V[lv];
            std::vector<int> w;
            for (int j = 0; j <= k + 1; ++j)
                if (j != lv)
                    w.push_back(V[j]);
            c.base = ptNode(v, w.front());
            for (int j = 0; j <= k; ++j) {
                unsigned G = F & ~(1u << w[j]);
                if (k == 1) {
                    // The ideal points at the ends of an ideal arc.
                    int other = w[1 - j];
                    unsigned long pt = (mix ? mixPoint(s, v, other) :
                        stdPoint(s, v, other));
                    c.faces.push_back({ pt, (j % 2 ? -1 : 1),
                        ptNode(v, other) });
                    continue;
                }
                auto [fi, fb, ford] = idealCell(hcs, s, G, v);
                std::vector<int> induced;
                for (int x : w)
                    if (x != w[j])
                        induced.push_back(x);
                c.faces.push_back({ fi,
                    (j % 2 ? -1 : 1) * relSign(induced, ford), fb });
            }
            return c;
        }

        if (! mix) {
            unsigned long fidx = cd.nicIx[k][idx];
            auto [s, V] = home(k, fidx);
            c.s = s;
            std::vector<int> u;
            for (int j = 0; j <= k; ++j)
                u.push_back(V[j]);
            unsigned F = imageMask(V, (1u << (k + 1)) - 1);
            c.base = cornerNode(hcs, s, u[0], u[1]);
            for (int i = 0; i <= k; ++i) {
                int sgn = (i % 2 ? -1 : 1);
                if (k == 1) {
                    int x = u[1 - i];
                    if (! s->vertex(x)->isIdeal())
                        c.faces.push_back({ stdVertex(s->vertex(x)->index()),
                            sgn, unsigned(x) });
                } else {
                    unsigned G = F & ~(1u << u[i]);
                    size_t gidx;
                    MixCubes<n>::faceOf(s, G, gidx);
                    std::vector<int> gord = faceOrder(s, G);
                    std::vector<int> induced;
                    for (int x : u)
                        if (x != u[i])
                            induced.push_back(x);
                    c.faces.push_back({ mustPos(cd.nicIx[k - 1], gidx),
                        sgn * relSign(induced, gord),
                        cornerNode(hcs, s, gord[0], gord[1]) });
                }
                if (s->vertex(u[i])->isIdeal()) {
                    // The truncation face at u[i].
                    auto [fi, fb, ford] = idealCell(hcs, s, F, u[i]);
                    c.faces.push_back({ fi, -sgn, fb });
                }
            }
            return c;
        }

        // A MIX_coord cube C(T, R) inside s.
        int t = mc.tauDim(k, idx);
        int d = k + t;
        unsigned long off = idx - mc.blockOffset(k, t);
        unsigned long per = binomial(d + 1, t + 1);
        unsigned long rho = cd.nicIx[d][off / per];
        int local = int(off % per);
        auto [s, V] = home(d, rho);
        c.s = s;
        unsigned tauL = 0;
        dispatch<n>(d, [&](auto dc) {
            constexpr int dd = decltype(dc)::value;
            if constexpr (dd >= 1)
                dispatch<dd - 1>(t, [&](auto tc) {
                    constexpr int tt = decltype(tc)::value;
                    Perm<dd + 1> p = FaceNumbering<dd, tt>::ordering(local);
                    for (int j = 0; j <= tt; ++j)
                        tauL |= (1u << p[j]);
                });
        });
        unsigned T = imageMask(V, tauL);
        unsigned R = imageMask(V, (1u << (d + 1)) - 1);
        unsigned long check;
        int fs;
        if (! mc.cell(s, T, R, check, fs) || check != idx)
            fail("a cube does not match its index");
        // The base point of a cube C(T', R') inside s.
        auto cubeBase = [&](unsigned Tq, unsigned Rq) -> unsigned {
            if (std::popcount(Tq) == 1) {
                int a = std::countr_zero(Tq);
                if (s->vertex(a)->isIdeal()) {
                    for (int x : faceOrder(s, Rq))
                        if (x != a)
                            return ptNode(a, x);
                }
            }
            return Tq;
        };
        c.base = cubeBase(T, R);
        bool truncated = (t == 0 &&
            s->vertex(std::countr_zero(T))->isIdeal());
        std::vector<int> A;
        for (int a = 0; a <= n; ++a)
            if ((R & ~T) & (1u << a))
                A.push_back(a);
        for (size_t i = 0; i < A.size(); ++i) {
            int a = A[i];
            // The geometric boundary of the cube I^A with its coordinates
            // in the order of s: sum_i (-1)^i ({x_{a_i} = 1} - {x_{a_i} = 0}),
            // i from 0; and fs converts to the canonical orientation.
            int sgn = (i % 2 ? -1 : 1) * fs;
            unsigned long fi;
            int ffs;
            if (! mc.cell(s, T | (1u << a), R, fi, ffs))
                fail("a cube face is missing");
            c.faces.push_back({ fi, sgn * ffs, cubeBase(T | (1u << a), R) });
            unsigned Rl = R & ~(1u << a);
            if (Rl == T && truncated)
                continue; // the corner that the truncation cuts off
            if (! mc.cell(s, T, Rl, fi, ffs))
                fail("a cube face is missing");
            c.faces.push_back({ fi, -sgn * ffs, cubeBase(T, Rl) });
        }
        if (truncated) {
            int a0 = std::countr_zero(T);
            auto [fi, fb, ford] = idealCell(hcs, s, R, a0);
            std::vector<int> sOrder;
            for (int a : A)
                sOrder.push_back(a);
            // The cut-off corner {sum x = epsilon}, as the simplex on the
            // points near a0, has the outward normal -(1, ..., 1), which
            // makes it negatively oriented in the order of s.
            c.faces.push_back({ fi, -fs * relSign(sOrder, ford), fb });
        }
        return c;
    }

    /**
     * The lifts of all cells of STD_coord or MIX_coord, for the
     * presentation d, with canonical signs.  lifts[k][c] lists the faces
     * of the k-cell c, for 1 <= k <= n.
     */
    void buildLifts(const Pi1Data& d,
            std::vector<std::vector<std::vector<LiftedFace>>>& lifts) const {
        homology_coordinate_system hcs = d.hcs;
        std::map<const Simplex<n>*,
            std::vector<std::optional<GroupExpression>>> words;
        auto wordsIn = [&](const Simplex<n>* s)
                -> const std::vector<std::optional<GroupExpression>>& {
            auto it = words.find(s);
            if (it == words.end())
                it = words.emplace(s, localWords(hcs, s, d)).first;
            return it->second;
        };
        const Pi1Complex& cx = *cd.pi1Complex(hcs);
        lifts.assign(n + 1, {});
        for (int k = 1; k <= n; ++k) {
            unsigned long count = cd.cellCount(ChainComplexLocator(k, hcs));
            if (k == 1 && count != cx.edges.size())
                fail("the 1-cells do not match");
            lifts[k].resize(count);
            for (unsigned long idx = 0; idx < count; ++idx) {
                LocalCell c = localCell(hcs, k, idx);
                const auto& w = wordsIn(c.s);
                if (! w[c.base])
                    fail("a base point is not a local point");
                GroupExpression back = w[c.base]->inverse();
                for (const auto& f : c.faces) {
                    if (! w[f.base])
                        fail("a face's base point is not a local point");
                    GroupExpression x = back;
                    x.addTermsLast(*w[f.base]);
                    x.simplify();
                    lifts[k][idx].push_back({ f.cell, f.sign,
                        std::move(x) });
                }
            }
        }
    }
};

// ----------------------------------------------------------------------
// The CellularData members
// ----------------------------------------------------------------------

void CellularData::buildLifts(const Pi1Data& d,
        std::vector<std::vector<std::vector<LiftedFace>>>& lifts) const {
    if (tri3)
        Pi1Impl<3>(*this, *tri3).buildLifts(d, lifts);
    else
        Pi1Impl<4>(*this, *tri4).buildLifts(d, lifts);
}

const CellularData::Pi1Complex* CellularData::pi1Complex(
        homology_coordinate_system hcs) const {
    auto it = pi1Complexes.find(hcs);
    if (it != pi1Complexes.end())
        return &it->second;
    if (hcs == DUAL_BDRY_coord && (tri3 ? tri3->isIdeal() : tri4->isIdeal()))
        return nullptr;
    if (hcs != STD_coord && hcs != DUAL_coord && hcs != MIX_coord &&
            hcs != STD_BDRY_coord && hcs != DUAL_BDRY_coord &&
            hcs != MIX_BDRY_coord)
        return nullptr;
    Pi1Complex cx;
    if (tri3)
        Pi1Impl<3>(*this, *tri3).build(hcs, cx);
    else
        Pi1Impl<4>(*this, *tri4).build(hcs, cx);
    return &pi1Complexes.emplace(hcs, std::move(cx)).first->second;
}

const CellularData::Pi1Data* CellularData::pi1Data(
        const GroupPresLocator& g) const {
    if (! g.hcs)
        return nullptr;
    auto it = pi1Presentations.find(g);
    if (it != pi1Presentations.end())
        return it->second.get();
    auto d = std::make_shared<Pi1Data>();
    bool ok = tri3 ? Pi1Impl<3>(*this, *tri3).presentation(g, *d) :
        Pi1Impl<4>(*this, *tri4).presentation(g, *d);
    if (! ok)
        return nullptr;
    // Store under the given locator and under the one with the corner
    // filled in, so that both find the same presentation.
    GroupPresLocator full(g);
    full.corner = d->corner;
    if (d->comp >= 0) {
        // Name the boundary component explicitly.
        full.sub_man = (bdryCompKind[d->comp].first ? ideal_boundary :
            standard_boundary);
        full.component = bdryCompKind[d->comp].second;
    }
    auto it2 = pi1Presentations.find(full);
    if (it2 == pi1Presentations.end())
        it2 = pi1Presentations.emplace(full, std::move(d)).first;
    if (! (full == g))
        pi1Presentations.emplace(g, it2->second);
    return it2->second.get();
}

const HomGroupPresentation* CellularData::pi1Hom(
        const HomGroupPresLocator& h) const {
    auto it = homGroupPresentations.find(h);
    if (it != homGroupPresentations.end())
        return it->second.get();
    if (! h.domain->hcs || ! h.range->hcs)
        return nullptr;
    const Pi1Data* D = pi1Data(*h.domain);
    if (! D)
        return nullptr;
    // The range takes its corner from the domain unless one is given.
    GroupPresLocator rl(*h.range);
    if (! rl.corner) {
        Corner c = D->corner;
        if (rl.sub_man == whole_manifold && (rl.hcs == STD_coord ||
                rl.hcs == DUAL_coord || rl.hcs == MIX_coord))
            c.facet = -1;
        rl.corner = c;
    }
    const Pi1Data* R = pi1Data(rl);
    if (! R)
        return nullptr;
    // pi1Data() may have moved D's map entry? No: std::map nodes are
    // stable, so D is still valid.
    Pi1Map fwd, bwd;
    bool ok = tri3 ?
        Pi1Impl<3>(*this, *tri3).buildMap(*D, *R, fwd) :
        Pi1Impl<4>(*this, *tri4).buildMap(*D, *R, fwd);
    if (! ok)
        return nullptr;
    const Pi1Complex& dc = *pi1Complex(D->hcs);
    const Pi1Complex& rc = *pi1Complex(R->hcs);
    std::vector<GroupExpression> img = images(dc, rc, *D, *R, fwd);
    std::unique_ptr<HomGroupPresentation> ans;
    bool sameSub = (D->comp == R->comp);
    if (sameSub) {
        // A change of coordinates: also give the inverse.
        bool ok2 = tri3 ?
            Pi1Impl<3>(*this, *tri3).buildMap(*R, *D, bwd) :
            Pi1Impl<4>(*this, *tri4).buildMap(*R, *D, bwd);
        if (! ok2)
            fail("a change of coordinates has no inverse");
        std::vector<GroupExpression> inv = images(rc, dc, *R, *D, bwd);
        ans = std::make_unique<HomGroupPresentation>(D->pres, R->pres,
            std::move(img), std::move(inv));
    } else
        ans = std::make_unique<HomGroupPresentation>(D->pres, R->pres,
            std::move(img));
    return homGroupPresentations.emplace(h, std::move(ans)).first->second.
        get();
}

CellularData::GroupLocator CellularData::pi1HomologyLocator(
        const Pi1Data& d) const {
    if (d.comp < 0)
        return GroupLocator(1, coVariant, d.hcs, 0);
    return GroupLocator(1, coVariant, d.hcs, 0,
        bdryCompKind[d.comp].first ? ideal_boundary : standard_boundary,
        bdryCompKind[d.comp].second);
}

const HomMarkedAbelianGroup* CellularData::hurewiczMap(
        const GroupPresLocator& g) const {
    if (! g.hcs)
        return nullptr;
    auto it = hurewiczMaps.find(g);
    if (it != hurewiczMaps.end())
        return it->second.get();
    const Pi1Data* d = pi1Data(g);
    if (! d)
        return nullptr;
    const MarkedAbelianGroup* h1 = markedGroup(pi1HomologyLocator(*d));
    if (! h1)
        return nullptr;
    const Pi1Complex& cx = *pi1Complex(d->hcs);

    // The position of each selected 1-cell among the selected 1-cells,
    // which is how the H_1 of one boundary component numbers them.
    std::vector<long> pos(cx.edges.size(), -1);
    unsigned long count = 0;
    for (unsigned long e = 0; e < cx.edges.size(); ++e)
        if (d->eSel.empty() || d->eSel[e])
            pos[e] = count++;
    if (count != h1->ccRank())
        fail("the 1-cells do not match H_1");

    MarkedAbelianGroup dom = d->pres.markedAbelianisation();
    MatrixInt m(h1->ccRank(), dom.ccRank());
    // The tree path from the base to v, added with the given sign.
    auto addTree = [&](unsigned long v, unsigned long col, int sign) {
        while (d->parent[v].first >= 0) {
            unsigned long e = d->parent[v].first;
            int dir = d->parent[v].second;
            m(pos[e], col) += sign * dir;
            v = (dir > 0 ? cx.edges[e].first : cx.edges[e].second);
        }
    };
    for (unsigned long e = 0; e < cx.edges.size(); ++e) {
        if (d->gen[e] < 0)
            continue;
        unsigned long col = d->gen[e];
        // The loop: the tree to the tail, the 1-cell, and the tree back
        // from the head.
        m(pos[e], col) += 1;
        addTree(cx.edges[e].first, col, 1);
        addTree(cx.edges[e].second, col, -1);
    }
    auto h = std::make_unique<HomMarkedAbelianGroup>(std::move(dom), *h1,
        std::move(m));
    return hurewiczMaps.emplace(g, std::move(h)).first->second.get();
}

namespace {
    // The abelianisation of a map between presentations, as a matrix from
    // the domain's generators to the codomain's.
    MatrixInt abelianMatrix(const HomGroupPresentation& f) {
        MatrixInt m(f.codomain().countGenerators(),
            f.domain().countGenerators());
        for (size_t i = 0; i < f.domain().countGenerators(); ++i) {
            GroupExpression w = f.evaluate(i);
            for (const auto& t : w.terms())
                m(t.generator, i) += t.exponent;
        }
        return m;
    }

    // The column of a matrix.
    Vector<Integer> column(const MatrixInt& m, size_t j) {
        Vector<Integer> v(m.rows());
        for (size_t i = 0; i < m.rows(); ++i)
            v[i] = m(i, j);
        return v;
    }
}

bool CellularData::pi1CoordinateIsomorphismsVerified() const {
    // The empty manifold has no base point and so no presentations to check.
    if (tri3 ? tri3->isEmpty() : tri4->isEmpty())
        return true;
    bool connected = (tri3 ? tri3->isConnected() : tri4->isConnected());
    bool ideal = (tri3 ? tri3->isIdeal() : tri4->isIdeal());

    // The submanifolds and the coordinate systems that describe them.
    struct Sub {
        submanifold_type kind;
        std::optional<unsigned long> comp;
        std::vector<homology_coordinate_system> systems;
    };
    std::vector<Sub> subs;
    if (connected)
        subs.push_back({ whole_manifold, std::nullopt,
            { STD_coord, DUAL_coord, MIX_coord } });
    for (submanifold_type kind : { standard_boundary, ideal_boundary })
        for (unsigned long i = 0; i < components(kind); ++i) {
            Sub s { kind, i, { STD_BDRY_coord, MIX_BDRY_coord } };
            if (kind == standard_boundary && ! ideal)
                s.systems.push_back(DUAL_BDRY_coord);
            subs.push_back(std::move(s));
        }

    auto loc = [](homology_coordinate_system h, const Sub& s) {
        return GroupPresLocator(h, s.kind, s.comp);
    };
    auto groupLoc = [](homology_coordinate_system h, const Sub& s) {
        return s.comp ? GroupLocator(1, coVariant, h, 0, s.kind, *s.comp) :
            GroupLocator(1, coVariant, h, 0);
    };

    // The Hurewicz map, if it passes its checks: it is an isomorphism,
    // and at the chain level the boundary of each 1-cell is its head minus
    // its tail (so each generator goes to a cycle), and the word of each
    // 2-cell goes to the boundary of that 2-cell, up to sign.  The chain
    // complexes may orient a 0-cell negatively (as STD_coord does with
    // some ideal points), so each 0-cell may carry a sign of its own.
    auto hurewicz = [&](const GroupPresLocator& g) ->
            const HomMarkedAbelianGroup* {
        const HomMarkedAbelianGroup* h = hurewiczMap(g);
        const Pi1Data* d = pi1Data(g);
        if (! h || ! d)
            return nullptr;
        const Pi1Complex& cx = *pi1Complex(d->hcs);
        const MatrixInt& M = h->codomain().m();
        const MatrixInt& N = h->codomain().n();
        const MatrixInt& H = h->definingMatrix();
        std::vector<long> posV(cx.nVertices, -1), posE(cx.edges.size(), -1),
            posF(cx.faces.size(), -1);
        unsigned long nv = 0, ne = 0, nf = 0;
        for (unsigned long v = 0; v < cx.nVertices; ++v)
            if (d->vSel.empty() || d->vSel[v])
                posV[v] = nv++;
        for (unsigned long e = 0; e < cx.edges.size(); ++e)
            if (d->eSel.empty() || d->eSel[e])
                posE[e] = ne++;
        for (unsigned long f = 0; f < cx.faces.size(); ++f)
            if (d->fSel.empty() || d->fSel[f])
                posF[f] = nf++;
        if (M.columns() != ne || N.rows() != ne || N.columns() != nf ||
                (M.rows() != nv && ! (M.rows() == 1 && nv == 0)))
            return nullptr;
        std::vector<int> sign(cx.nVertices, 0);
        for (unsigned long e = 0; e < cx.edges.size(); ++e) {
            if (posE[e] < 0)
                continue;
            for (unsigned long v = 0; v < cx.nVertices; ++v) {
                if (posV[v] < 0)
                    continue;
                long want = (v == cx.edges[e].second ? 1 : 0) -
                    (v == cx.edges[e].first ? 1 : 0);
                const Integer& got = M(posV[v], posE[e]);
                if (want == 0) {
                    if (got != 0)
                        return nullptr;
                    continue;
                }
                int sg = (got == want ? 1 : (got == -want ? -1 : 0));
                if (sg == 0 || (sign[v] != 0 && sign[v] != sg))
                    return nullptr;
                sign[v] = sg;
            }
        }
        std::vector<char> hasRel(cx.faces.size(), 0);
        for (size_t j = 0; j < d->pres.countRelations(); ++j) {
            unsigned long f = d->relFace[j];
            hasRel[f] = 1;
            Vector<Integer> img(ne);
            for (const auto& t : d->pres.relation(j).terms())
                for (unsigned long i = 0; i < ne; ++i)
                    img[i] += H(i, t.generator) * t.exponent;
            Vector<Integer> bdry = column(N, posF[f]);
            Vector<Integer> neg = bdry;
            neg.negate();
            if (! (img == bdry || img == neg))
                return nullptr;
        }
        for (unsigned long f = 0; f < cx.faces.size(); ++f)
            if (posF[f] >= 0 && ! hasRel[f] && ! column(N, posF[f]).isZero())
                return nullptr;
        if (! h->isIsomorphism())
            return nullptr;
        return h;
    };

    // Whether f, with the Hurewicz maps hd and hr of its domain and range,
    // abelianises to an isomorphism (if iso is true) and to the map that
    // the chain maps induce on H_1, where CellularData has a chain map c
    // from the domain to the range, or a chain map back from the range to
    // the domain (cBack, for a change of coordinates).  That is, the
    // square with the Hurewicz maps commutes; this is checked on the Smith
    // normal form generators of the domain.
    auto check = [](const HomGroupPresentation& f,
            const HomMarkedAbelianGroup& hd, const HomMarkedAbelianGroup& hr,
            const HomMarkedAbelianGroup* c,
            const HomMarkedAbelianGroup* cBack, bool iso) {
        MatrixInt A = abelianMatrix(f);
        if (iso && ! HomMarkedAbelianGroup(hd.domain(), hr.domain(), A).
                isIsomorphism())
            return false;
        const MarkedAbelianGroup& dom = hd.domain();
        for (size_t j = 0; j < dom.snfRank(); ++j) {
            Vector<Integer> v = (j < dom.countInvariantFactors() ?
                dom.torsionRep(j) :
                dom.freeRep(j - dom.countInvariantFactors()));
            Vector<Integer> fwd = hr.definingMatrix() * (A * v);
            Vector<Integer> here = hd.definingMatrix() * v;
            if (c && hr.codomain().snfRep(fwd) !=
                    c->codomain().snfRep(c->definingMatrix() * here))
                return false;
            if (cBack && cBack->codomain().snfRep(cBack->definingMatrix() *
                    fwd) != hd.codomain().snfRep(here))
                return false;
        }
        return true;
    };

    for (const Sub& s : subs) {
        for (auto a : s.systems) {
            const HomMarkedAbelianGroup* ha = hurewicz(loc(a, s));
            if (! ha)
                return false;
            // Changes of coordinates.
            for (auto b : s.systems) {
                const HomGroupPresentation* f = homGroupPresentation(
                    HomGroupPresLocator(loc(a, s), loc(b, s)));
                const HomMarkedAbelianGroup* hb = hurewicz(loc(b, s));
                if (! f || ! hb)
                    return false;
                const HomMarkedAbelianGroup* c = nullptr;
                const HomMarkedAbelianGroup* cBack = nullptr;
                if (a != b) {
                    c = homGroup(HomLocator(groupLoc(a, s), groupLoc(b, s)));
                    cBack = homGroup(HomLocator(groupLoc(b, s),
                        groupLoc(a, s)));
                }
                if (! check(*f, *ha, *hb, c, cBack, true))
                    return false;
            }
            // Inclusions in the manifold.
            if (s.kind == whole_manifold || ! connected)
                continue;
            Corner corner = pi1Data(loc(a, s))->corner;
            corner.facet = -1;
            for (auto b : { STD_coord, DUAL_coord, MIX_coord }) {
                GroupPresLocator whole(b, whole_manifold, std::nullopt,
                    corner);
                const HomGroupPresentation* f = homGroupPresentation(
                    HomGroupPresLocator(loc(a, s), whole));
                const HomMarkedAbelianGroup* hb = hurewicz(whole);
                if (! f || ! hb)
                    return false;
                const HomMarkedAbelianGroup* c = homGroup(HomLocator(
                    groupLoc(a, s), GroupLocator(1, coVariant, b, 0)));
                if (! check(*f, *ha, *hb, c, nullptr, false))
                    return false;
            }
        }
    }
    return true;
}

} // namespace regina
