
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
 * The cup product on the cochains of the MIX_coord cell decomposition.
 *
 * The MIX_coord decomposition is the cubical subdivision of the
 * triangulation: its k-cells are the cubes
 *
 *     C(tau, rho) = { barycentres of faces sigma : tau <= sigma <= rho },
 *
 * for faces tau <= rho of the triangulation with dim rho - dim tau = k.
 * If tau has vertex set T and rho has vertex set R (both read inside some
 * top-dimensional simplex), then C(tau, rho) is a copy of the cube [0,1]^A
 * with A = R \ T, where the coordinate x_a records whether or not the
 * vertex a lies in sigma.
 *
 * On a cube I^A, with the coordinates in A ordered, the Serre cup product
 * is
 *
 *     (a u b)(I^A) = sum over B <= A with |B| = p of
 *                    shuffle(B, A\B) a(front_B) b(back_{A\B}),
 *
 * where front_B is the face {x_a = 0 for a not in B} = C(tau, tau+B) and
 * back_{A\B} is the face {x_b = 1 for b in B} = C(tau+B, rho).  This is a
 * chain-level cup product for the cubical boundary
 * d I^A = sum_i (-1)^(i-1) ( {x_{a_i}=1} - {x_{a_i}=0} ).
 *
 * The chain complex stored for MIX_coord uses its own orientation
 * conventions.  Rather than reproduce them, we recover them: every cell is
 * given a canonical orientation (its coordinates ordered by the vertex
 * numbering of the face rho), we compute the canonical cubical boundary,
 * and solve for the signs o(c) relating the stored orientations to the
 * canonical ones.  Any inconsistency throws ImpossibleScenario.
 *
 * For ideal triangulations the cubes C(v, rho) with v an ideal vertex are
 * truncated, so they are not cubes.  We then work on the subcomplex K of
 * cubes whose tau is not an ideal vertex.  K is the complement of an open
 * regular neighbourhood of the ideal vertices, so restriction gives an
 * isomorphism H^*(MIX) -> H^*(K), and we transport the product along it.
 */

#include <algorithm>
#include <array>
#include <bit>
#include <map>
#include <optional>
#include <utility>
#include <vector>

#include "algebra/cellulardata.h"
#include "algebra/cellulardata-cubes.h"
#include "algebra/bilinearform.h"
#include "algebra/markedabeliangroup.h"
#include "maths/vector.h"
#include "triangulation/dim3.h"
#include "triangulation/dim4.h"
#include "triangulation/facenumbering.h"
#include "utilities/exception.h"

namespace regina {

namespace {

using namespace cubes;

/**
 * Everything needed to build the cup product on the subcomplex K.
 */
template <int n>
struct CupData {
    // For each k, the MIX_coord indices of the k-cells of K, increasing.
    std::vector<unsigned long> cells[n + 1];
    // For each k, MIX_coord index -> index in cells[k], or -1.
    std::vector<long> pos[n + 1];
    // Representatives and orientation signs (indexed by MIX_coord index).
    std::vector<CubeRep<n>> rep[n + 1];
    std::vector<int> orient[n + 1];
    // Whether K is all of MIX_coord.
    bool whole { true };
};

/**
 * Builds the representatives of every cell of K and solves for the
 * orientation signs relating the stored MIX_coord chain complex to the
 * canonical cubical orientations.
 *
 * bdry[k] is the stored MIX_coord boundary map from k-cells to
 * (k-1)-cells, for 1 <= k <= n.  mixCount[k] is the total number of
 * MIX_coord k-cells (including ideal cells).
 */
template <int n>
void buildCupData(const Triangulation<n>& tri,
        const std::vector<std::vector<unsigned long>>& nicIx,
        const MatrixInt* const* bdry, const unsigned long* mixCount,
        CupData<n>& data) {
    MixCubes<n> mc(nicIx);

    for (int k = 0; k <= n; ++k) {
        data.rep[k].assign(mixCount[k], CubeRep<n>());
        data.orient[k].assign(mixCount[k], 0);
        data.pos[k].assign(mixCount[k], -1);
        if (mc.nonIdealCount(k) != mixCount[k])
            data.whole = false; // there are ideal cells
    }

    // Representatives.
    for (int d = 0; d <= n; ++d)
        for (unsigned long fi : nicIx[d]) {
            const Simplex<n>* s = nullptr;
            Perm<n + 1> p;
            dispatch<n>(d, [&](auto dc) {
                constexpr int dd = decltype(dc)::value;
                if constexpr (dd == n) {
                    s = tri.simplex(fi);
                } else {
                    const auto& emb = tri.template face<dd>(fi)->embedding(0);
                    s = emb.simplex();
                    p = emb.vertices();
                }
            });
            unsigned R = 0;
            for (int j = 0; j <= d; ++j)
                R |= (1u << p[j]);
            for (unsigned tauL = 1; tauL < (1u << (d + 1)); ++tauL) {
                unsigned T = 0;
                for (int j = 0; j <= d; ++j)
                    if (tauL & (1u << j))
                        T |= (1u << p[j]);
                if (std::popcount(T) == 1) {
                    int v = std::countr_zero(T);
                    if (s->vertex(v)->isIdeal()) {
                        data.whole = false;
                        continue;
                    }
                }
                unsigned long idx;
                int fs;
                if (! mc.cell(s, T, R, idx, fs))
                    throw ImpossibleScenario(
                        "Cup product: face missing from the MIX indexing");
                int k = d - (std::popcount(T) - 1);
                if (idx >= mc.nonIdealCount(k) || data.rep[k][idx].s)
                    throw ImpossibleScenario(
                        "Cup product: inconsistent MIX cell indexing");
                data.rep[k][idx] = CubeRep<n>{ s, T, R, fs };
            }
        }

    for (int k = 0; k <= n; ++k) {
        for (unsigned long i = 0; i < mixCount[k]; ++i)
            if (data.rep[k][i].s) {
                data.pos[k][i] = data.cells[k].size();
                data.cells[k].push_back(i);
            }
        if (data.cells[k].size() != mixCount[k])
            data.whole = false;
    }

    // Orientations.  Equations o(c) o(F) = rel for each incidence.
    // adj[k][c] lists (F, rel) for faces F of the k-cell c.
    std::vector<std::vector<std::pair<unsigned long, int>>> adj[n + 1];
    std::vector<std::vector<std::pair<unsigned long, int>>> coadj[n + 1];
    for (int k = 0; k <= n; ++k) {
        adj[k].resize(mixCount[k]);
        coadj[k].resize(mixCount[k]);
    }

    for (int k = 1; k <= n; ++k) {
        const MatrixInt& B = *bdry[k];
        for (unsigned long c : data.cells[k]) {
            const CubeRep<n>& r = data.rep[k][c];
            // canonical boundary, in the canonical orientations of the faces
            std::map<unsigned long, long> canon;
            unsigned A = r.R & ~r.T;
            int i = 0;
            for (int a = 0; a <= n; ++a) {
                if (! (A & (1u << a)))
                    continue;
                ++i;
                int sgn = (i % 2 ? 1 : -1) * r.fs;
                unsigned long idx;
                int ffs;
                // {x_a = 1} face: C(T + a, R)
                if (! mc.cell(r.s, r.T | (1u << a), r.R, idx, ffs))
                    throw ImpossibleScenario("Cup product: bad face");
                canon[idx] += sgn * ffs;
                // {x_a = 0} face: C(T, R - a)
                if (! mc.cell(r.s, r.T, r.R & ~(1u << a), idx, ffs))
                    throw ImpossibleScenario("Cup product: bad face");
                canon[idx] -= sgn * ffs;
            }
            // compare with the stored boundary
            for (unsigned long F = 0; F < B.rows(); ++F) {
                const Integer& stored = B(F, c);
                auto it = canon.find(F);
                long t = (it == canon.end() ? 0 : it->second);
                if (stored.isZero() && t == 0)
                    continue;
                if (stored.isZero() || t == 0 || data.pos[k-1][F] < 0 ||
                        stored.abs() != Integer(t < 0 ? -t : t))
                    throw ImpossibleScenario(
                        "Cup product: MIX boundary is not cubical");
                int rel = ((stored.sign() > 0) == (t > 0)) ? 1 : -1;
                adj[k][c].emplace_back(F, rel);
                coadj[k-1][F].emplace_back(c, rel);
            }
        }
    }

    // Breadth-first search from the 0-cells, which are all oriented +1.
    std::vector<std::pair<int, unsigned long>> queue;
    for (unsigned long c : data.cells[0]) {
        data.orient[0][c] = 1;
        queue.emplace_back(0, c);
    }
    for (size_t head = 0; head < queue.size(); ++head) {
        auto [k, c] = queue[head];
        int oc = data.orient[k][c];
        auto visit = [&](int kk, unsigned long x, int rel) {
            int want = rel * oc;
            if (data.orient[kk][x] == 0) {
                data.orient[kk][x] = want;
                queue.emplace_back(kk, x);
            } else if (data.orient[kk][x] != want)
                throw ImpossibleScenario(
                    "Cup product: inconsistent MIX orientations");
        };
        for (auto [F, rel] : adj[k][c])
            visit(k - 1, F, rel);
        if (k < n)
            for (auto [C, rel] : coadj[k][c])
                visit(k + 1, C, rel);
    }
    for (int k = 0; k <= n; ++k)
        for (unsigned long c : data.cells[k])
            if (data.orient[k][c] == 0)
                throw ImpossibleScenario(
                    "Cup product: could not orient a MIX cell");
}

/**
 * The cup product C^p(K) x C^q(K) -> C^{p+q}(K), indexed by positions in
 * data.cells[].
 */
template <int n>
SparseGridRing<Integer> cupGrid(
        const std::vector<std::vector<unsigned long>>& nicIx,
        const CupData<n>& data, int p, int q) {
    MixCubes<n> mc(nicIx);
    SparseGridRing<Integer> grid(3);
    int k = p + q;
    for (unsigned long c : data.cells[k]) {
        const CubeRep<n>& r = data.rep[k][c];
        int sc = data.orient[k][c] * r.fs;
        std::vector<int> A;
        for (int a = 0; a <= n; ++a)
            if ((r.R & ~r.T) & (1u << a))
                A.push_back(a);
        // run over the p-element subsets B of A
        for (unsigned bm = 0; bm < (1u << k); ++bm) {
            if (std::popcount(bm) != p)
                continue;
            unsigned B = 0;
            std::vector<int> shuffle;
            for (int i = 0; i < k; ++i)
                if (bm & (1u << i)) {
                    B |= (1u << A[i]);
                    shuffle.push_back(i);
                }
            for (int i = 0; i < k; ++i)
                if (! (bm & (1u << i)))
                    shuffle.push_back(i);
            unsigned mu = r.T | B;
            unsigned long fi, bi;
            int ffs, bfs;
            if (! mc.cell(r.s, r.T, mu, fi, ffs) ||
                    ! mc.cell(r.s, mu, r.R, bi, bfs) ||
                    data.pos[p][fi] < 0 || data.pos[q][bi] < 0)
                throw ImpossibleScenario("Cup product: face outside K");
            int coeff = sc * sortSign(shuffle) *
                data.orient[p][fi] * ffs * data.orient[q][bi] * bfs;
            MultiIndex<unsigned long> x(3);
            x[0] = data.pos[p][fi];
            x[1] = data.pos[q][bi];
            x[2] = data.pos[k][c];
            grid.incEntry(x, coeff);
        }
    }
    return grid;
}

/**
 * The restriction of the MIX_coord boundary map d_k to the subcomplex K.
 */
template <int n>
MatrixInt restrictBoundary(const MatrixInt& B, const CupData<n>& data,
        int k) {
    MatrixInt ans(data.cells[k-1].size(), data.cells[k].size());
    for (size_t i = 0; i < data.cells[k-1].size(); ++i)
        for (size_t j = 0; j < data.cells[k].size(); ++j)
            ans(i, j) = B(data.cells[k-1][i], data.cells[k][j]);
    return ans;
}

} // anonymous namespace

template <int n>
std::unique_ptr<BilinearForm> CellularData::buildCupProduct(
        const Triangulation<n>& tri, const FormLocator& f_desc) const {
    int p = f_desc.ldomain.dim;
    int q = f_desc.rdomain.dim;
    unsigned long cof = f_desc.ldomain.cof;

    const MatrixInt* bdry[n + 1];
    bdry[0] = nullptr;
    for (int k = 1; k <= n; ++k)
        bdry[k] = integerChainComplex(ChainComplexLocator(k, MIX_coord));

    CupData<n> data;
    buildCupData<n>(tri, nicIx, bdry, numMixCells, data);
    SparseGridRing<Integer> grid = cupGrid<n>(nicIx, data, p, q);

    bool lRel = (f_desc.ldomain.hcs == MIX_REL_BDRY_coord);
    bool rRel = (f_desc.rdomain.hcs == MIX_REL_BDRY_coord);
    if ((lRel || rRel) && ! data.whole)
        return nullptr; // relative products for ideal triangulations: TODO

    if (data.whole) {
        // K is all of MIX_coord.
        const MarkedAbelianGroup* lDom = markedGroup(f_desc.ldomain);
        const MarkedAbelianGroup* rDom = markedGroup(f_desc.rdomain);
        const MarkedAbelianGroup* rAng = markedGroup(
            GroupLocator(p + q, contraVariant,
                (lRel || rRel) ? MIX_REL_BDRY_coord : MIX_coord, cof));
        if (! (lDom && rDom && rAng))
            return nullptr;
        if (lRel || rRel) {
            // A relative cochain vanishes on the boundary cells, and if
            // either factor does then so does the product (the front and
            // back faces of a boundary cube are boundary cubes).  So we
            // keep the terms whose relative slots are non-boundary cells,
            // renumbered as MIX_REL_BDRY_coord cells.
            auto relPos = [&](int k, unsigned long c) -> long {
                auto it = std::lower_bound(mrIx[k].begin(), mrIx[k].end(), c);
                return (it != mrIx[k].end() && *it == c) ?
                    long(it - mrIx[k].begin()) : -1;
            };
            SparseGridRing<Integer> rel(3);
            for (const auto& [x, v] : grid.grid()) {
                long a = (lRel ? relPos(p, x[0]) : long(x[0]));
                long b = (rRel ? relPos(q, x[1]) : long(x[1]));
                if (a < 0 || b < 0)
                    continue;
                long c = relPos(p + q, x[2]);
                if (c < 0)
                    throw ImpossibleScenario("Cup product: a relative "
                        "product is non-zero on a boundary cell");
                MultiIndex<unsigned long> y(3);
                y[0] = a; y[1] = b; y[2] = c;
                rel.incEntry(y, v);
            }
            grid = std::move(rel);
        }
        return std::make_unique<BilinearForm>(*lDom, *rDom, *rAng, grid);
    }

    // Build H^j(K) and the restriction maps H^j(MIX) -> H^j(K).
    auto kGroup = [&](int j) {
        // cochain complex C^{j-1} --dt_j--> C^j --dt_{j+1}--> C^{j+1}
        MatrixInt M = (j < n ? restrictBoundary<n>(*bdry[j + 1], data, j + 1)
            : MatrixInt(data.cells[n].size(), 0)).transpose();
        MatrixInt N = (j > 0 ? restrictBoundary<n>(*bdry[j], data, j)
            : MatrixInt(0, data.cells[0].size())).transpose();
        return (cof == 0 ? MarkedAbelianGroup(M, N) :
            MarkedAbelianGroup(M, N, Integer(cof)));
    };
    auto restriction = [&](int j, const MarkedAbelianGroup& dom,
            const MarkedAbelianGroup& codom) {
        MatrixInt mat(data.cells[j].size(), numMixCells[j]);
        for (size_t i = 0; i < data.cells[j].size(); ++i)
            mat(i, data.cells[j][i]) = 1;
        return HomMarkedAbelianGroup(dom, codom, mat);
    };

    const MarkedAbelianGroup* lDom = markedGroup(f_desc.ldomain);
    const MarkedAbelianGroup* rDom = markedGroup(f_desc.rdomain);
    const MarkedAbelianGroup* rAng = markedGroup(
        GroupLocator(p + q, contraVariant, MIX_coord, cof));
    if (! (lDom && rDom && rAng))
        return nullptr;

    MarkedAbelianGroup kl = kGroup(p), kr = kGroup(q), ka = kGroup(p + q);
    HomMarkedAbelianGroup resL = restriction(p, *lDom, kl);
    HomMarkedAbelianGroup resR = restriction(q, *rDom, kr);
    HomMarkedAbelianGroup resA = restriction(p + q, *rAng, ka);
    if (! (resL.isIsomorphism() && resR.isIsomorphism() &&
            resA.isIsomorphism()))
        throw ImpossibleScenario(
            "Cup product: restriction to the truncated complex "
            "is not an isomorphism");

    BilinearForm onK(kl, kr, ka, grid);
    return std::make_unique<BilinearForm>(onK.lCompose(resL).rCompose(resR)
        .postCompose(resA.inverseHom()));
}

std::unique_ptr<BilinearForm> CellularData::buildCupProduct(
        const FormLocator& f_desc) const {
    unsigned long aDim = (tri3 ? 3 : 4);
    if (f_desc.ft != cupproductForm ||
            f_desc.ldomain.var != contraVariant ||
            f_desc.rdomain.var != contraVariant ||
            (f_desc.ldomain.hcs != MIX_coord &&
                f_desc.ldomain.hcs != MIX_REL_BDRY_coord) ||
            (f_desc.rdomain.hcs != MIX_coord &&
                f_desc.rdomain.hcs != MIX_REL_BDRY_coord) ||
            f_desc.ldomain.cof != f_desc.rdomain.cof ||
            f_desc.ldomain.dim + f_desc.rdomain.dim > aDim)
        return nullptr;
    if (tri3)
        return buildCupProduct<3>(*tri3, f_desc);
    else
        return buildCupProduct<4>(*tri4, f_desc);
}

namespace {

/**
 * A subgroup of an abelian group G given in SNF coordinates (torsion
 * coordinates first, then free ones), stored as an echelon basis of its
 * preimage in Z^n, where the preimage always contains the relations
 * d_i e_i of G.  Each basis row has a positive leading entry, and the
 * leading positions strictly increase.
 */
class SNFSubgroup {
    private:
        std::vector<Integer> inv_; // invariant factors d_1, ..., d_t
        size_t n_;                 // snfRank of G
        std::vector<Vector<Integer>> rows_;

    public:
        explicit SNFSubgroup(const MarkedAbelianGroup& g) :
                n_(g.snfRank()) {
            for (size_t i = 0; i < g.countInvariantFactors(); ++i)
                inv_.push_back(g.invariantFactor(i));
            for (size_t i = 0; i < inv_.size(); ++i) {
                Vector<Integer> r(n_);
                r[i] = inv_[i];
                add(std::move(r));
            }
        }

        /** Adds v to the subgroup. */
        void add(Vector<Integer> v) {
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
                    return;
                }
                // Combine row r and v so that row r keeps the gcd of the
                // two leading entries and v loses its entry at p.
                Vector<Integer>& b = rows_[r];
                Integer x, y;
                Integer g = b[p].gcdWithCoeffs(v[p], x, y);
                Integer bp = b[p].divExact(g), vp = v[p].divExact(g);
                Vector<Integer> nb = b * x + v * y;
                Vector<Integer> nv = v * bp - b * vp;
                b = std::move(nb);
                v = std::move(nv);
                // v[p] is now zero; carry on along v.
            }
        }

        /** Is the element v (in SNF coordinates) zero in G? */
        bool isZeroClass(const Vector<Integer>& v) const {
            for (size_t i = 0; i < n_; ++i) {
                if (i < inv_.size() ? ! (v[i] % inv_[i]).isZero() :
                        ! v[i].isZero())
                    return false;
            }
            return true;
        }

        /**
         * Generators of the subgroup that are not zero in G.  Empty if and
         * only if the subgroup is trivial.
         */
        std::vector<const Vector<Integer>*> nonZeroGenerators() const {
            std::vector<const Vector<Integer>*> ans;
            for (const auto& r : rows_)
                if (! isZeroClass(r))
                    ans.push_back(&r);
            return ans;
        }

    private:
        size_t lead(const Vector<Integer>& v) const {
            for (size_t i = 0; i < n_; ++i)
                if (! v[i].isZero())
                    return i;
            return n_;
        }
};

} // anonymous namespace

std::optional<size_t> CellularData::cupLength(bool relBoundary) const {
    auto& cache = cupLengthCache[relBoundary ? 1 : 0];
    if (cache)
        return *cache;

    homology_coordinate_system hcs =
        (relBoundary ? MIX_REL_BDRY_coord : MIX_coord);
    int n = dimension();
    auto locator = [&](int d) {
        return GroupLocator(d, contraVariant, hcs, 0);
    };
    std::vector<const MarkedAbelianGroup*> h(n + 1, nullptr);
    for (int d = 1; d <= n; ++d) {
        h[d] = markedGroup(locator(d));
        if (! h[d]) {
            cache = std::optional<size_t>();
            return *cache;
        }
    }

    // P[d] is the subgroup of k-fold products in degree d, for the
    // current k.  Start with k = 1: everything of positive degree.
    std::vector<std::optional<SNFSubgroup>> P(n + 1);
    size_t ans = 0;
    for (int d = 1; d <= n; ++d) {
        P[d].emplace(*h[d]);
        for (size_t i = 0; i < h[d]->snfRank(); ++i) {
            Vector<Integer> e(h[d]->snfRank());
            e[i] = 1;
            P[d]->add(std::move(e));
        }
        if (h[d]->snfRank() > 0)
            ans = 1;
    }

    for (int k = 2; ans == size_t(k - 1) && k <= n; ++k) {
        std::vector<std::optional<SNFSubgroup>> Q(n + 1);
        for (int d = 1; d <= n; ++d)
            Q[d].emplace(*h[d]);
        bool nonZero = false;
        for (int a = 1; a < n; ++a) {
            auto gens = P[a]->nonZeroGenerators();
            if (gens.empty())
                continue;
            for (int b = 1; a + b <= n; ++b) {
                const MarkedAbelianGroup& hb = *h[b];
                const MarkedAbelianGroup& hc = *h[a + b];
                if (hb.snfRank() == 0 || hc.snfRank() == 0)
                    continue;
                const BilinearForm* form = bilinearForm(FormLocator(
                    cupproductForm, locator(a), locator(b)));
                if (! form) {
                    cache = std::optional<size_t>();
                    return *cache;
                }
                // The structure constants: c[i][j] = g_i u g_j in SNF
                // coordinates of H^(a+b).
                size_t ra = h[a]->snfRank(), rb = hb.snfRank(),
                    rc = hc.snfRank();
                std::vector<Vector<Integer>> c(ra * rb, Vector<Integer>(rc));
                for (const auto& [idx, val] : form->reducedMap())
                    c[idx[0] * rb + idx[1]][idx[2]] = val;
                for (const Vector<Integer>* u : gens)
                    for (size_t j = 0; j < rb; ++j) {
                        Vector<Integer> w(rc);
                        for (size_t i = 0; i < ra; ++i)
                            if (! (*u)[i].isZero())
                                w += c[i * rb + j] * (*u)[i];
                        if (! Q[a + b]->isZeroClass(w)) {
                            Q[a + b]->add(std::move(w));
                            nonZero = true;
                        }
                    }
            }
        }
        if (nonZero)
            ans = k;
        P = std::move(Q);
    }

    cache = ans;
    return ans;
}

} // namespace regina
