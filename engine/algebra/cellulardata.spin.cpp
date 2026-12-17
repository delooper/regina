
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
 * Spin structures and the second Stiefel-Whitney class, following
 * R. Budney, "Combinatorial spin structures on triangulated manifolds".
 *
 * A simplicial section (Section 4 of the paper) is an (n-1)-frame field
 * over the dual 1-skeleton P^1.  At the barycentre of each top simplex S
 * the frame points at vertices alpha_S(0), ..., alpha_S(n-2); at the
 * barycentre of each codimension-1 face F it points at the vertices of F.
 * Along each half-edge from S to F the frame moves by a motion
 * beta in the binary alternating group, followed by sliding the base
 * point from the barycentre of S to the barycentre of F.
 *
 * We fix the section as the paper suggests: alpha_S is the identity (in
 * an oriented chart of S, see below), and at F the frame points at the
 * vertices 0, ..., n-2 of F in F's own labelling.  Then each beta is
 * determined up to sign: the canonical lift, times a sign.  We use the
 * canonical lift on both halves of each dual edge, and a section is
 * given by one bit per dual 1-cell (flipping the sign of beta on the
 * half-edge in F->embedding(1)).
 *
 * Extension over the dual 2-cell of a codimension-2 face W is decided as
 * in Proposition 4.2: walk around the circuit S_0, F_0, S_1, F_1, ...
 * about W, put every simplex in "parallel" coordinates in which W has
 * vertices 0, ..., n-2, the face crossed on entry is opposite n and the
 * face crossed on exit is opposite n-1, and multiply the motions.  Here
 * the change of coordinates from one simplex to the next is the actual
 * rotation T about W through the dihedral angle, lifted to Spin(n+1)
 * along the short path; the frame extends exactly when
 *
 *     (T^-1 p_{m-1}) ... (T^-1 p_1) (T^-1 p_0) = -1,
 *
 * where p_i is the motion through S_i in parallel coordinates.  (The
 * -1 is the extra 2*pi of the paper: smoothing the cone point of angle
 * m * theta contributes a rotation through 2*pi - m * theta.)  These
 * products are computed in the Clifford algebra of R^{n+1}, where they
 * are exact up to rounding; each comes out as +1 or -1.
 *
 * Oriented charts: the paper assumes N is oriented.  For a simplex of
 * orientation -1 we relabel its vertices by the transposition (0 1), so
 * that in these chart labels every gluing permutation is odd, and the
 * characteristic maps of all top simplices are orientation-compatible.
 */

#include <algorithm>
#include <cmath>
#include <vector>

#include "algebra/cellulardata.h"
#include "algebra/cellulardata-spin.h"
#include "triangulation/dim3.h"
#include "triangulation/dim4.h"
#include "utilities/exception.h"

namespace regina {

namespace {

using namespace spin;

[[noreturn]] void fail(const char* msg) {
    throw ImpossibleScenario(std::string("CellularData spin: ") + msg);
}

/**
 * The even permutation that agrees with p on 0, ..., n-2.
 */
template <int N>
Perm<N> evenExtension(Perm<N> p) {
    return (p.sign() > 0 ? p : p * Perm<N>(N - 2, N - 1));
}

/**
 * Geometry of the standard simplex, centred at the origin in the
 * anti-diagonal A of R^N, with N = n+1.
 */
template <int n>
struct Geometry {
    static constexpr int N = n + 1;
    using C = Cliff<N>;
    using Vec = std::array<double, N>;

    static Vec vertex(int j) {
        Vec v;
        for (int i = 0; i < N; ++i)
            v[i] = (i == j ? 1.0 : 0.0) - 1.0 / N;
        return v;
    }

    static Vec faceCentre(int k) {
        Vec v = vertex(k);
        for (auto& x : v)
            x = -x / n;
        return v;
    }

    /**
     * The orthonormal oriented frame at x whose first n-1 vectors come
     * from Gram-Schmidt on the vectors from x to the vertices
     * tau(0), ..., tau(n-2), completed by a unit vector in A and then by
     * the unit diagonal (as columns).
     */
    static RotMatrix<N> frame(const Vec& x, Perm<N> tau) {
        std::vector<Vec> q;
        q.push_back(diagonal<N>());
        auto addGS = [&](Vec v) {
            for (const auto& u : q) {
                double d = 0;
                for (int i = 0; i < N; ++i)
                    d += u[i] * v[i];
                for (int i = 0; i < N; ++i)
                    v[i] -= d * u[i];
            }
            double len = 0;
            for (double c : v)
                len += c * c;
            len = std::sqrt(len);
            for (auto& c : v)
                c /= len;
            q.push_back(v);
            return len;
        };
        for (int j = 0; j <= n - 2; ++j) {
            Vec v = vertex(tau[j]);
            for (int i = 0; i < N; ++i)
                v[i] -= x[i];
            if (addGS(v) < 1e-9)
                fail("degenerate frame");
        }
        // complete with whichever basis vector has the largest residual
        {
            Vec best {};
            double bestLen = -1;
            for (int e = 0; e < N; ++e) {
                Vec v {};
                v[e] = 1;
                for (const auto& u : q) {
                    double d = u[e];
                    for (int i = 0; i < N; ++i)
                        v[i] -= d * u[i];
                }
                double len = 0;
                for (double c : v)
                    len += c * c;
                if (len > bestLen) {
                    bestLen = len;
                    best = v;
                }
            }
            addGS(best);
        }
        RotMatrix<N> m;
        // columns: q[1], ..., q[n], then the diagonal q[0]
        for (int r = 0; r < N; ++r) {
            for (int c = 0; c < n; ++c)
                m[r][c] = q[c + 1][r];
            m[r][n] = q[0][r];
        }
        if (det(m) < 0)
            for (int r = 0; r < N; ++r)
                m[r][n - 1] = -m[r][n - 1];
        return m;
    }

    static double det(RotMatrix<N> m) {
        double ans = 1;
        for (int c = 0; c < N; ++c) {
            int piv = c;
            for (int r = c + 1; r < N; ++r)
                if (std::fabs(m[r][c]) > std::fabs(m[piv][c]))
                    piv = r;
            if (m[piv][c] == 0)
                return 0;
            if (piv != c) {
                std::swap(m[piv], m[c]);
                ans = -ans;
            }
            ans *= m[c][c];
            for (int r = c + 1; r < N; ++r) {
                double f = m[r][c] / m[c][c];
                for (int k = c; k < N; ++k)
                    m[r][k] -= f * m[c][k];
            }
        }
        return ans;
    }

    static RotMatrix<N> mulT(const RotMatrix<N>& a, const RotMatrix<N>& b) {
        // a * b^T
        RotMatrix<N> ans {};
        for (int r = 0; r < N; ++r)
            for (int c = 0; c < N; ++c)
                for (int k = 0; k < N; ++k)
                    ans[r][c] += a[r][k] * b[c][k];
        return ans;
    }

    /**
     * The lift of the path of frames that slides the base point from the
     * barycentre of the simplex to the barycentre of the face opposite k,
     * pointing at the vertices tau(0), ..., tau(n-2) all the way.
     */
    static C slide(int k, Perm<N> tau) {
        constexpr int steps = 64;
        Vec end = faceCentre(k);
        Vec origin {};
        RotMatrix<N> m0 = frame(origin, tau);
        C prev = C::scalar(1);
        for (int s = 1; s <= steps; ++s) {
            Vec x;
            for (int i = 0; i < N; ++i)
                x[i] = end[i] * s / steps;
            C l = liftRotation<N>(mulT(frame(x, tau), m0));
            double d = l.dot(prev);
            if (std::fabs(d) < 0.5)
                fail("slide path is not fine enough");
            prev = (d > 0 ? l : -l);
        }
        return prev;
    }

    /**
     * The lift, along the short path, of the rotation T about the face
     * {0, ..., n-2} that takes parallel coordinates of S_{i+1} to those
     * of S_i: T = refl(n_B) o refl(u), where u is the unit vector of the
     * transposition (n-1 n) and n_B is the unit normal of the face
     * opposite n-1.
     */
    static C rotation() {
        Vec nb = vertex(n - 1);
        double len = 0;
        for (double c : nb)
            len += c * c;
        len = std::sqrt(len);
        for (auto& c : nb)
            c /= len;
        C t = C::vector(nb) * C::vector(transpositionVector<N>(n - 1, n));
        return (t.c[0] > 0 ? t : -t);
    }
};

/**
 * Linear algebra over Z_2.  Rows are vectors of chars (0 or 1).
 */
using Row = std::vector<char>;

/**
 * Reduces the given rows to echelon form, returning the pivot column of
 * each surviving row (the zero rows are removed).
 */
std::vector<size_t> echelon(std::vector<Row>& rows) {
    std::vector<size_t> pivots;
    size_t r = 0;
    size_t cols = (rows.empty() ? 0 : rows[0].size());
    for (size_t c = 0; c < cols && r < rows.size(); ++c) {
        size_t p = r;
        while (p < rows.size() && ! rows[p][c])
            ++p;
        if (p == rows.size())
            continue;
        std::swap(rows[p], rows[r]);
        for (size_t q = 0; q < rows.size(); ++q)
            if (q != r && rows[q][c])
                for (size_t k = c; k < cols; ++k)
                    rows[q][k] ^= rows[r][k];
        pivots.push_back(c);
        ++r;
    }
    rows.resize(r);
    return pivots;
}

/**
 * Is v in the span of the given echelon rows?  Reduces v as a side effect.
 */
bool reduce(Row& v, const std::vector<Row>& rows,
        const std::vector<size_t>& pivots) {
    for (size_t i = 0; i < rows.size(); ++i)
        if (v[pivots[i]])
            for (size_t k = 0; k < v.size(); ++k)
                v[k] ^= rows[i][k];
    return std::find(v.begin(), v.end(), 1) == v.end();
}

} // anonymous namespace

template <int n>
std::vector<bool> CellularData::spinObstructionGeometric(
        const Triangulation<n>& tri, const std::vector<bool>& section) const {
    constexpr int N = n + 1;
    using C = Cliff<N>;
    using G = Geometry<n>;

    if (! tri.isOrientable())
        return std::vector<bool>();
    if (section.size() != numDualCells[1])
        throw InvalidArgument("spinObstruction(): the section needs one "
            "bit for each dual 1-cell");

    // Oriented charts: chart label x is actual vertex chi(x).
    auto chi = [&](const Simplex<n>* s) {
        return (s->orientation() > 0 ? Perm<N>() : Perm<N>(0, 1));
    };

    // The motion beta on the half-edge from s to its chart facet k,
    // including the sign from the section.
    auto halfEdge = [&](const Simplex<n>* s, int k) {
        Perm<N> c = chi(s);
        int facet = c[k];
        Perm<N> iota = c.inverse() *
            s->template faceMapping<n - 1>(facet);
        Perm<N> ext = evenExtension<N>(iota);
        // The frame at F points at ext(0), ..., ext(n-2), which are
        // vertices of F (ext agrees with iota there, and iota(n) = k).
        if (iota[n] != k)
            fail("facet inclusion does not miss the opposite vertex");
        C beta = canonicalLift<N>(ext);
        auto F = s->template face<n - 1>(facet);
        if (! F->isBoundary()) {
            const auto& e1 = F->embedding(1);
            if (e1.simplex() == s && e1.face() == facet) {
                auto it = std::lower_bound(dcIx[1].begin(), dcIx[1].end(),
                    F->index());
                if (it != dcIx[1].end() && *it == F->index() &&
                        section[it - dcIx[1].begin()])
                    beta = -beta;
            }
        }
        return std::make_pair(beta, G::slide(k, ext));
    };

    const C tInv = G::rotation().reverse();
    std::vector<bool> ans(numDualCells[2], false);
    for (size_t J = 0; J < numDualCells[2]; ++J) {
        auto W = tri.template face<n - 2>(dcIx[2][J]);
        const auto& emb = W->embedding(0);
        const Simplex<n>* s = emb.simplex();
        Perm<N> w = evenExtension<N>(chi(s).inverse() * emb.vertices());
        const Simplex<n>* s0 = s;
        Perm<N> w0 = w;
        C prod = C::scalar(1);
        size_t steps = 0;
        do {
            // in S_i: enter through the chart facet opposite w(n), leave
            // through the chart facet opposite w(n-1).
            auto [betaA, slideA] = halfEdge(s, w[n]);
            auto [betaB, slideB] = halfEdge(s, w[n - 1]);
            C p = slideB * betaB * betaA.reverse() * slideA.reverse();
            C wl = canonicalLift<N>(w);
            prod = tInv * (wl.reverse() * p * wl) * prod;

            // move to the next simplex
            int exitFacet = chi(s)[w[n - 1]];
            const Simplex<n>* t = s->adjacentSimplex(exitFacet);
            if (! t)
                fail("an interior codimension-2 face meets the boundary");
            Perm<N> glue = chi(t).inverse() * s->adjacentGluing(exitFacet) *
                chi(s);
            if (glue.sign() > 0)
                fail("the oriented charts are not compatible");
            Perm<N> next = evenExtension<N>(glue * w);
            // We leave through the face opposite w(n-1); in the next
            // simplex this must be the face opposite next(n).
            if (next[n] != glue[w[n - 1]])
                fail("inconsistent orientation around a codimension-2 face");
            w = next;
            s = t;
            if (++steps > 4 * W->degree() + 4)
                fail("could not walk around a codimension-2 face");
        } while (! (s == s0 && w == w0));
        if (steps != W->degree())
            fail("the walk around a codimension-2 face has the wrong length");
        int sign = prod.unitSign();
        if (sign == 0)
            fail("the holonomy around a codimension-2 face is not +-1");
        ans[J] = (sign > 0);
    }
    return ans;
}

/**
 * The combinatorial version: Proposition 4.2 of the paper, computed
 * exactly in the binary symmetric group.  With the same section, the
 * same parallel coordinates w_i and the same circuit as the geometric
 * version, the parallelised total motion in S_i is
 *
 *     S_i = [a n n-1]^e  (w_i^-1 beta_2i w_i) (w_i^-1 beta_1i w_i)^-1,
 *
 * where beta_1i (beta_2i) is the motion from the barycentre of S_i to
 * the face crossed on entry (exit), and e = 1 exactly when the frame at
 * the exit face F_i misses a vertex a of W, i.e. when
 * {0, ..., n-2} \ w_i^-1 beta_2i {0, ..., n-2} = {a}.  The section
 * extends over the dual 2-cell iff S_{m-1} ... S_1 S_0 = -1.
 *
 * Note that the paper writes beta_1i in the condition for e; the
 * explanation after Proposition 4.2 (which concerns the frame at F_i)
 * and agreement with the geometric computation both require beta_2i.
 */
template <int n>
std::vector<bool> CellularData::spinObstructionCombinatorial(
        const Triangulation<n>& tri, const std::vector<bool>& section) const {
    constexpr int N = n + 1;
    using B = BinarySym<N>;

    if (! tri.isOrientable())
        return std::vector<bool>();
    if (section.size() != numDualCells[1])
        throw InvalidArgument("spinObstruction(): the section needs one "
            "bit for each dual 1-cell");

    auto chi = [&](const Simplex<n>* s) {
        return (s->orientation() > 0 ? Perm<N>() : Perm<N>(0, 1));
    };
    auto beta = [&](const Simplex<n>* s, int k) {
        Perm<N> c = chi(s);
        int facet = c[k];
        Perm<N> iota = c.inverse() * s->template faceMapping<n - 1>(facet);
        if (iota[n] != k)
            fail("facet inclusion does not miss the opposite vertex");
        B b(evenExtension<N>(iota));
        auto F = s->template face<n - 1>(facet);
        if (! F->isBoundary()) {
            const auto& e1 = F->embedding(1);
            if (e1.simplex() == s && e1.face() == facet) {
                auto it = std::lower_bound(dcIx[1].begin(), dcIx[1].end(),
                    F->index());
                if (it != dcIx[1].end() && *it == F->index() &&
                        section[it - dcIx[1].begin()])
                    b = B::minusOne() * b;
            }
        }
        return b;
    };

    std::vector<bool> ans(numDualCells[2], false);
    for (size_t J = 0; J < numDualCells[2]; ++J) {
        auto W = tri.template face<n - 2>(dcIx[2][J]);
        const auto& emb = W->embedding(0);
        const Simplex<n>* s = emb.simplex();
        Perm<N> w = evenExtension<N>(chi(s).inverse() * emb.vertices());
        const Simplex<n>* s0 = s;
        Perm<N> w0 = w;
        B prod;
        size_t steps = 0;
        do {
            B b1 = beta(s, w[n]);
            B b2 = beta(s, w[n - 1]);
            B wl(w);
            B winv = wl.inverse();
            B step = (winv * b2 * wl) * (winv * b1 * wl).inverse();
            // Which vertex of W (parallel labels 0..n-2) does the frame
            // at the exit face miss?
            Perm<N> m = w.inverse() * b2.perm;
            int a = -1;
            for (int j = 0; j <= n - 2; ++j) {
                bool hit = false;
                for (int i = 0; i <= n - 2; ++i)
                    if (m[i] == j)
                        hit = true;
                if (! hit)
                    a = j;
            }
            if (a >= 0)
                step = B::cycle({a, n, n - 1}) * step;
            prod = step * prod;

            int exitFacet = chi(s)[w[n - 1]];
            const Simplex<n>* t = s->adjacentSimplex(exitFacet);
            if (! t)
                fail("an interior codimension-2 face meets the boundary");
            Perm<N> glue = chi(t).inverse() * s->adjacentGluing(exitFacet) *
                chi(s);
            if (glue.sign() > 0)
                fail("the oriented charts are not compatible");
            Perm<N> next = evenExtension<N>(glue * w);
            if (next[n] != glue[w[n - 1]])
                fail("inconsistent orientation around a codimension-2 face");
            w = next;
            s = t;
            if (++steps > 4 * W->degree() + 4)
                fail("could not walk around a codimension-2 face");
        } while (! (s == s0 && w == w0));
        if (prod.isMinusOne())
            ans[J] = false;
        else if (prod.isOne())
            ans[J] = true;
        else
            fail("the holonomy around a codimension-2 face is not +-1");
    }
    return ans;
}

namespace {

/**
 * Solves delta(b) = w2 over Z_2 on the dual cochains.  Returns false if
 * there is no solution; otherwise sets b0 to a particular solution and
 * basis to cocycles whose classes form a basis of H^1(M; Z_2).
 */
bool solveSpin(const CellularData& cd, size_t c0, size_t c1, size_t c2,
        Row& b0, std::vector<Row>& basis) {
    std::vector<bool> w2 = cd.stiefel_whitney(2);
    const MatrixInt& d1 = *cd.integerChainComplex(
        CellularData::ChainComplexLocator(1, CellularData::DUAL_coord));
    const MatrixInt& d2 = *cd.integerChainComplex(
        CellularData::ChainComplexLocator(2, CellularData::DUAL_coord));
    // Solve delta(b) = w2: for each dual 2-cell W, sum_J b_J d2(J, W) = w2(W).
    // Augmented system: one row per 2-cell, with c1 + 1 columns.
    std::vector<Row> sys(c2, Row(c1 + 1, 0));
    for (size_t W = 0; W < c2; ++W) {
        for (size_t J = 0; J < c1; ++J)
            sys[W][J] = (d2(J, W).isZero() ? 0 :
                ((d2(J, W) % 2).isZero() ? 0 : 1));
        sys[W][c1] = (w2[W] ? 1 : 0);
    }
    std::vector<size_t> piv = echelon(sys);
    if (! piv.empty() && piv.back() == c1)
        return false; // inconsistent: w2 is not a coboundary
    // A particular solution: free variables zero.
    b0.assign(c1, 0);
    for (size_t i = 0; i < sys.size(); ++i)
        b0[piv[i]] = sys[i][c1];
    // The cocycles: the kernel of the homogeneous system.
    std::vector<char> isPivot(c1, 0);
    for (auto p : piv)
        isPivot[p] = 1;
    std::vector<Row> cocycles;
    for (size_t f = 0; f < c1; ++f) {
        if (isPivot[f])
            continue;
        Row z(c1, 0);
        z[f] = 1;
        for (size_t i = 0; i < sys.size(); ++i)
            if (sys[i][f])
                z[piv[i]] ^= 1;
        cocycles.push_back(std::move(z));
    }
    // The coboundaries delta(a), for a on the dual 0-cells.
    std::vector<Row> bdry(c0, Row(c1, 0));
    for (size_t v = 0; v < c0; ++v)
        for (size_t J = 0; J < c1; ++J)
            bdry[v][J] = ((d1(v, J) % 2).isZero() ? 0 : 1);
    std::vector<size_t> bpiv = echelon(bdry);
    // Extend to a basis of the cocycles modulo coboundaries.
    basis.clear();
    for (auto z : cocycles) {
        Row r = z;
        if (reduce(r, bdry, bpiv))
            continue;
        // r is new: add it to the span
        bdry.push_back(r);
        bpiv = echelon(bdry);
        basis.push_back(z);
    }
    return true;
}

} // anonymous namespace

bool CellularData::isSpin() const {
    if ((tri3 && ! tri3->isOrientable()) || (tri4 && ! tri4->isOrientable()))
        return false;
    Row b0;
    std::vector<Row> basis;
    return solveSpin(*this, numDualCells[0], numDualCells[1],
        numDualCells[2], b0, basis);
}

std::vector< std::vector<bool> > CellularData::spinStructures() const {
    std::vector< std::vector<bool> > ans;
    if ((tri3 && ! tri3->isOrientable()) || (tri4 && ! tri4->isOrientable()))
        return ans;
    Row b0;
    std::vector<Row> h1;
    if (! solveSpin(*this, numDualCells[0], numDualCells[1],
            numDualCells[2], b0, h1))
        return ans;
    if (h1.size() > 24)
        throw InvalidArgument("spinStructures(): H^1(M; Z_2) has rank "
            "more than 24, so there are too many spin structures to list");
    size_t c1 = numDualCells[1];
    size_t total = (size_t(1) << h1.size());
    for (size_t code = 0; code < total; ++code) {
        Row b = b0;
        for (size_t i = 0; i < h1.size(); ++i)
            if (code & (size_t(1) << i))
                for (size_t J = 0; J < c1; ++J)
                    b[J] ^= h1[i][J];
        ans.emplace_back(b.begin(), b.end());
    }
    return ans;
}

std::vector<bool> CellularData::spinObstruction(
        const std::vector<bool>& section, bool geometric) const {
    if (geometric)
        return (tri3 ? spinObstructionGeometric<3>(*tri3, section) :
            spinObstructionGeometric<4>(*tri4, section));
    else
        return (tri3 ? spinObstructionCombinatorial<3>(*tri3, section) :
            spinObstructionCombinatorial<4>(*tri4, section));
}

} // namespace regina
