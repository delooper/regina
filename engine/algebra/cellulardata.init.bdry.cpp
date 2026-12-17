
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
 * The coordinate systems MIX_BDRY_coord, MIX_REL_BDRY_coord,
 * DUAL_BDRY_coord and DUAL_REL_BDRY_coord, and the chain maps between
 * them and the older coordinate systems.
 *
 * MIX_BDRY_coord is the subcomplex of MIX_coord made of the cubes
 * C(tau, rho) with rho in the (real) boundary, together with the ideal
 * cells.  (So on the real boundary it is the cubical subdivision of
 * STD_BDRY_coord, and on the ideal boundary it is the same as
 * STD_BDRY_coord, exactly as MIX_coord treats ideal cells.)
 * MIX_REL_BDRY_coord is the quotient MIX_coord / MIX_BDRY_coord.  Since
 * these come from a short exact sequence of chain complexes, the
 * inclusion, projection and connecting maps are all chain maps.
 *
 * The dual decompositions are built out of MIX_coord cubes.  For a face
 * sigma, the dual cell D(sigma) is the union of the cubes C(sigma, s)
 * over the top-dimensional simplices s containing sigma; for a boundary
 * face sigma, the boundary dual cell D_b(sigma) is the union of the cubes
 * C(sigma, F) over the boundary facets F containing sigma.  We orient
 * these chains so that their interior faces cancel, check that their
 * boundaries are again sums of such chains, and read off the boundary
 * maps.  For interior faces D(sigma) is exactly the cell of DUAL_coord,
 * with the same orientation (we check this against the existing
 * DUAL_coord -> MIX_coord chain map).
 *
 * DUAL_REL_BDRY_coord has one k-cell D(sigma) for every face sigma of
 * dimension n-k (interior or boundary), indexed like STD_coord; it is
 * the relative complex (all dual cells) / (boundary dual cells), so it is
 * dual to STD_coord.  DUAL_BDRY_coord has one k-cell D_b(sigma) for every
 * boundary face sigma of dimension n-1-k, indexed like STD_BDRY_coord.
 *
 * Writing  d D(sigma) = sum kappa D(sigma') + epsilon D_b(sigma)  in the
 * complex of all dual cells, the connecting map sends D(sigma) to
 * epsilon D_b(sigma), and the boundary inclusion DUAL_BDRY -> DUAL is
 * the collar retraction  D_b(sigma) -> -epsilon sum_{sigma' interior}
 * kappa D(sigma'), which is a chain map because d d D(sigma) = 0.
 *
 * The dual systems are not built for ideal triangulations: there the
 * ideal boundary is not subdivided in MIX_coord, so its dual cells are not
 * unions of MIX_coord cells.  Requests for them return null.
 */

#include <algorithm>
#include <map>
#include <memory>
#include <vector>

#include "algebra/cellulardata.h"
#include "algebra/cellulardata-cubes.h"
#include "triangulation/dim3.h"
#include "triangulation/dim4.h"
#include "utilities/exception.h"

namespace regina {

namespace {

using namespace cubes;

long posIn(const std::vector<unsigned long>& v, unsigned long x) {
    auto it = std::lower_bound(v.begin(), v.end(), x);
    return (it != v.end() && *it == x) ? long(it - v.begin()) : -1;
}

[[noreturn]] void fail(const char* msg) {
    throw ImpossibleScenario(std::string("CellularData boundary "
        "coordinates: ") + msg);
}

/**
 * A chain of MIX_coord cells: (cell index, coefficient).
 */
using Chain = std::vector<std::pair<unsigned long, long>>;

/**
 * Given the top cubes of a dual cell (all k-cells with dim tau == t),
 * chooses signs so that the faces with the same tau cancel, using the
 * boundary matrix B of MIX_coord in dimension k.  Faces f for which
 * skip[f] is true (real boundary) are not required to cancel.
 * The first cube gets the sign +1.
 */
template <int n>
Chain orientDualCell(const std::vector<unsigned long>& cubesIn,
        const MatrixInt& B, const MixCubes<n>& mc, int k, int t,
        const std::vector<char>* skip) {
    Chain ans;
    if (cubesIn.empty())
        fail("a dual cell with no cubes");
    if (k == 0) {
        for (auto c : cubesIn)
            ans.emplace_back(c, 1);
        return ans;
    }
    // face -> list of (position in cubesIn, coefficient)
    std::map<unsigned long, std::vector<std::pair<size_t, long>>> faces;
    for (size_t j = 0; j < cubesIn.size(); ++j)
        for (unsigned long f = 0; f < B.rows(); ++f) {
            const Integer& e = B(f, cubesIn[j]);
            if (e.isZero() || mc.tauDim(k - 1, f) != t)
                continue;
            if (skip && (*skip)[f])
                continue;
            faces[f].emplace_back(j, e.safeValue<long>());
        }
    std::vector<std::vector<std::pair<size_t, long>>> adj(cubesIn.size());
    for (const auto& [f, list] : faces) {
        if (list.size() != 2 || (list[0].second != 1 && list[0].second != -1)
                || (list[1].second != 1 && list[1].second != -1))
            fail("an interior face of a dual cell is not shared by "
                "exactly two cubes");
        // x_a e_a + x_b e_b = 0  =>  x_b = -x_a e_a e_b
        long rel = -list[0].second * list[1].second;
        adj[list[0].first].emplace_back(list[1].first, rel);
        adj[list[1].first].emplace_back(list[0].first, rel);
    }
    std::vector<long> sign(cubesIn.size(), 0);
    std::vector<size_t> queue{ 0 };
    sign[0] = 1;
    for (size_t h = 0; h < queue.size(); ++h) {
        size_t a = queue[h];
        for (auto [b, rel] : adj[a]) {
            long want = sign[a] * rel;
            if (sign[b] == 0) {
                sign[b] = want;
                queue.push_back(b);
            } else if (sign[b] != want)
                fail("a dual cell cannot be oriented");
        }
    }
    for (size_t j = 0; j < cubesIn.size(); ++j) {
        if (sign[j] == 0)
            fail("a dual cell is not connected");
        ans.emplace_back(cubesIn[j], sign[j]);
    }
    return ans;
}

/**
 * Computes B * chain as a sparse map.
 */
std::map<unsigned long, long> applyBoundary(const MatrixInt& B,
        const Chain& chain) {
    std::map<unsigned long, long> ans;
    for (auto [c, x] : chain)
        for (unsigned long r = 0; r < B.rows(); ++r) {
            const Integer& e = B(r, c);
            if (! e.isZero())
                ans[r] += x * e.safeValue<long>();
        }
    for (auto it = ans.begin(); it != ans.end(); )
        it = (it->second == 0 ? ans.erase(it) : std::next(it));
    return ans;
}

/**
 * Decomposes a sparse MIX chain as a combination of dual cells, given the
 * owner table (MIX cell -> (dual cell, sign)) and the dual cells' chains.
 * Throws if this is impossible.
 */
std::map<long, long> decompose(const std::map<unsigned long, long>& v,
        const std::vector<std::pair<long, long>>& owner,
        const std::vector<Chain>& chains) {
    std::map<long, long> coeff;
    for (auto [r, val] : v) {
        if (owner[r].first < 0)
            fail("the boundary of a dual cell is not a sum of dual cells");
        long kappa = val * owner[r].second;
        auto [it, inserted] = coeff.emplace(owner[r].first, kappa);
        if (! inserted && it->second != kappa)
            fail("inconsistent coefficients in the boundary of a dual cell");
    }
    // every cube of every cell that appears must be accounted for
    size_t count = 0;
    for (auto [cell, kappa] : coeff)
        count += chains[cell].size();
    if (count != v.size())
        fail("the boundary of a dual cell is only part of a dual cell");
    return coeff;
}

} // anonymous namespace

template <int n>
void CellularData::fillNewCoordinateSystems(const Triangulation<n>& tri) {
    MixCubes<n> mc(nicIx);
    GroupExpression wordle; // empty; see the wordle TODOs elsewhere

    auto faceIsBoundary = [&](int d, unsigned long idx) {
        bool ans = false;
        dispatch<n>(d, [&](auto dc) {
            constexpr int dd = decltype(dc)::value;
            if constexpr (dd < n)
                ans = tri.template face<dd>(idx)->isBoundary();
        });
        return ans;
    };

    // ------------------------------------------------------------------
    // MIX_BDRY_coord and MIX_REL_BDRY_coord
    // ------------------------------------------------------------------

    mbIx.assign(n + 1, {});
    mrIx.assign(n + 1, {});
    std::vector<std::vector<char>> isB(n + 1);
    for (int k = 0; k <= n; ++k) {
        isB[k].assign(numMixCells[k], 0);
        for (unsigned long i = mc.nonIdealCount(k); i < numMixCells[k]; ++i)
            isB[k][i] = 1; // ideal cells
        for (int t = 0; t <= n - k; ++t) {
            int d = k + t;
            unsigned long per = binomial(d + 1, t + 1);
            for (unsigned long pos = 0; pos < nicIx[d].size(); ++pos)
                if (faceIsBoundary(d, nicIx[d][pos]))
                    for (unsigned long l = 0; l < per; ++l)
                        isB[k][mc.blockOffset(k, t) + pos * per + l] = 1;
        }
        for (unsigned long i = 0; i < numMixCells[k]; ++i)
            (isB[k][i] ? mbIx[k] : mrIx[k]).push_back(i);
        numMixRelCells[k] = mrIx[k].size();
        if (k < n)
            numMixBdryCells[k] = mbIx[k].size();
        else if (! mbIx[k].empty())
            fail("a top-dimensional cube lies in the boundary");
    }

    for (int k = 1; k <= n; ++k) {
        const ccMapType& mix = *genCC.at(ChainComplexLocator(k, MIX_coord));
        auto bcc = std::make_unique<ccMapType>(2);
        auto rcc = std::make_unique<ccMapType>(2);
        for (const auto& [idx, data] : mix.grid()) {
            long pb = posIn(mbIx[k], idx[0]);
            if (pb >= 0) {
                long f = posIn(mbIx[k - 1], data.cellNo);
                if (f < 0)
                    fail("the boundary of a boundary cell leaves the boundary");
                bcc->setEntry(MultiIndex<unsigned long>(pb, idx[1]),
                    coverFacetData(f, data.sig, data.trans));
            } else {
                long pr = posIn(mrIx[k], idx[0]);
                long f = posIn(mrIx[k - 1], data.cellNo);
                if (f >= 0)
                    rcc->setEntry(MultiIndex<unsigned long>(pr, idx[1]),
                        coverFacetData(f, data.sig, data.trans));
            }
        }
        if (k < n)
            genCC.emplace(ChainComplexLocator(k, MIX_BDRY_coord),
                std::move(bcc));
        genCC.emplace(ChainComplexLocator(k, MIX_REL_BDRY_coord),
            std::move(rcc));
    }

    for (int k = 0; k <= n; ++k) {
        mtrCM[k] = std::make_unique<MatrixInt>(mrIx[k].size(),
            numMixCells[k]);
        for (size_t i = 0; i < mrIx[k].size(); ++i)
            (*mtrCM[k])(i, mrIx[k][i]) = 1;

        // STD_REL_BDRY -> MIX_REL_BDRY: subdivision
        srmCM[k] = std::make_unique<MatrixInt>(mrIx[k].size(),
            numRelativeCells[k]);
        for (size_t j = 0; j < numRelativeCells[k]; ++j) {
            long p = posIn(nicIx[k], rIx[k][j]);
            if (p < 0)
                fail("a relative cell is ideal");
            for (int i = 0; i <= k; ++i) {
                long r = posIn(mrIx[k], mc.blockOffset(k, 0) + p * (k + 1) + i);
                if (r < 0)
                    fail("a subdivided relative cell lies in the boundary");
                (*srmCM[k])(r, j) += 1;
            }
        }

        if (k == n)
            continue;

        mbiCM[k] = std::make_unique<MatrixInt>(numMixCells[k],
            mbIx[k].size());
        for (size_t i = 0; i < mbIx[k].size(); ++i)
            (*mbiCM[k])(mbIx[k][i], i) = 1;

        // MIX_REL_BDRY_{k+1} -> MIX_BDRY_k: the boundary map, restricted
        const MatrixInt& B = *integerChainComplex(
            ChainComplexLocator(k + 1, MIX_coord));
        mchCM[k] = std::make_unique<MatrixInt>(mbIx[k].size(),
            mrIx[k + 1].size());
        for (size_t i = 0; i < mbIx[k].size(); ++i)
            for (size_t j = 0; j < mrIx[k + 1].size(); ++j)
                (*mchCM[k])(i, j) = B(mbIx[k][i], mrIx[k + 1][j]);

        // STD_BDRY -> MIX_BDRY: subdivision (ideal cells map to themselves)
        smbCM[k] = std::make_unique<MatrixInt>(mbIx[k].size(),
            numStandardBdryCells[k]);
        for (size_t j = 0; j < numStandardBdryCells[k]; ++j) {
            if (j < numNonIdealBdryCells[k]) {
                long p = posIn(nicIx[k], bcIx[k][j]);
                for (int i = 0; i <= k; ++i) {
                    long r = posIn(mbIx[k],
                        mc.blockOffset(k, 0) + p * (k + 1) + i);
                    if (p < 0 || r < 0)
                        fail("a subdivided boundary cell is not in "
                            "the boundary");
                    (*smbCM[k])(r, j) += 1;
                }
            } else {
                long r = posIn(mbIx[k], mc.nonIdealCount(k) +
                    (j - numNonIdealBdryCells[k]));
                if (r < 0)
                    fail("an ideal cell is not in the boundary");
                (*smbCM[k])(r, j) += 1;
            }
        }
    }

    // ------------------------------------------------------------------
    // DUAL_BDRY_coord and DUAL_REL_BDRY_coord
    // ------------------------------------------------------------------

    if (tri.isIdeal()) {
        for (int k = 0; k <= n; ++k)
            numDualRelCells[k] = 0;
        for (int k = 0; k < n; ++k)
            numDualBdryCells[k] = 0;
        return;
    }

    const unsigned ALL = (1u << (n + 1)) - 1;
    std::vector<const MatrixInt*> B(n + 1, nullptr);
    for (int k = 1; k <= n; ++k)
        B[k] = integerChainComplex(ChainComplexLocator(k, MIX_coord));

    // Dual cells D(sigma), indexed by [dim sigma][position in nicIx].
    std::vector<std::vector<Chain>> dual(n + 1);
    // owner[k][MIX k-cell] = (position of sigma, sign) for top cubes.
    std::vector<std::vector<std::pair<long, long>>> owner(n + 1);
    for (int d = 0; d <= n; ++d) {
        int k = n - d;
        owner[k].assign(numMixCells[k], { -1, 0 });
        dual[d].resize(nicIx[d].size());
        for (unsigned long pos = 0; pos < nicIx[d].size(); ++pos) {
            std::vector<unsigned long> cells;
            auto addCube = [&](const Simplex<n>* s, unsigned T) {
                unsigned long idx;
                int fs;
                if (! mc.cell(s, T, ALL, idx, fs))
                    fail("a top cube is missing");
                cells.push_back(idx);
            };
            dispatch<n>(d, [&](auto dc) {
                constexpr int dd = decltype(dc)::value;
                if constexpr (dd == n) {
                    addCube(tri.simplex(nicIx[n][pos]), ALL);
                } else {
                    for (const auto& emb :
                            *tri.template face<dd>(nicIx[dd][pos])) {
                        unsigned T = 0;
                        for (int j = 0; j <= dd; ++j)
                            T |= (1u << emb.vertices()[j]);
                        addCube(emb.simplex(), T);
                    }
                }
            });
            Chain c = orientDualCell<n>(cells, k > 0 ? *B[k] : MatrixInt(),
                mc, k, d, &isB[k > 0 ? k - 1 : 0]);

            // Match the orientation of DUAL_coord for interior faces.
            long J = (k < (int)dcIx.size() ? posIn(dcIx[k], nicIx[d][pos])
                : -1);
            if (J >= 0 && dmCM[k]) {
                const MatrixInt& dm = *dmCM[k];
                long first = dm(c[0].first, J).safeValue<long>();
                if (first == -1)
                    for (auto& term : c)
                        term.second = -term.second;
                else if (first != 1)
                    fail("D(sigma) does not match DUAL_coord");
                size_t nz = 0;
                for (unsigned long r = 0; r < dm.rows(); ++r)
                    if (! dm(r, J).isZero())
                        ++nz;
                if (nz != c.size())
                    fail("D(sigma) does not match DUAL_coord");
                for (auto [cell, x] : c)
                    if (dm(cell, J) != x)
                        fail("D(sigma) does not match DUAL_coord");
            }
            for (auto [cell, x] : c)
                owner[k][cell] = { long(pos), x };
            dual[d][pos] = std::move(c);
        }
    }

    // Boundary dual cells D_b(sigma), indexed by [dim sigma][pos in bcIx].
    std::vector<std::vector<Chain>> bdual(n);
    std::vector<std::vector<std::pair<long, long>>> bowner(n);
    {
        std::vector<std::vector<std::vector<unsigned long>>> cells(n);
        for (int d = 0; d < n; ++d)
            cells[d].resize(bcIx[d].size());
        for (auto F : tri.template faces<n - 1>()) {
            if (! F->isBoundary())
                continue;
            const auto& emb = F->embedding(0);
            const Simplex<n>* s = emb.simplex();
            unsigned RF = 0;
            for (int j = 0; j < n; ++j)
                RF |= (1u << emb.vertices()[j]);
            for (unsigned tauL = 1; tauL < (1u << n); ++tauL) {
                unsigned T = 0;
                for (int j = 0; j < n; ++j)
                    if (tauL & (1u << j))
                        T |= (1u << emb.vertices()[j]);
                size_t fidx;
                int d = MixCubes<n>::faceOf(s, T, fidx);
                long bpos = posIn(bcIx[d], fidx);
                if (bpos < 0)
                    fail("a face of a boundary facet is not a boundary face");
                unsigned long idx;
                int fs;
                if (! mc.cell(s, T, RF, idx, fs))
                    fail("a boundary cube is missing");
                cells[d][bpos].push_back(idx);
            }
        }
        for (int d = 0; d < n; ++d) {
            int k = n - 1 - d;
            bowner[k].assign(numMixCells[k], { -1, 0 });
            bdual[d].resize(bcIx[d].size());
            for (size_t bpos = 0; bpos < bcIx[d].size(); ++bpos) {
                Chain c = orientDualCell<n>(cells[d][bpos],
                    k > 0 ? *B[k] : MatrixInt(), mc, k, d, nullptr);
                for (auto [cell, x] : c)
                    bowner[k][cell] = { long(bpos), x };
                bdual[d][bpos] = std::move(c);
            }
        }
    }

    // Boundary maps of the boundary dual cells.
    for (int k = 1; k < n; ++k) {
        int d = n - 1 - k;
        auto cc = std::make_unique<ccMapType>(2);
        for (size_t bpos = 0; bpos < bcIx[d].size(); ++bpos) {
            auto v = applyBoundary(*B[k], bdual[d][bpos]);
            auto coeff = decompose(v, bowner[k - 1], bdual[d + 1]);
            unsigned long slot = 0;
            for (auto [cell, kappa] : coeff)
                cc->setEntry(MultiIndex<unsigned long>(bpos, slot++),
                    coverFacetData(cell, kappa, wordle));
        }
        genCC.emplace(ChainComplexLocator(k, DUAL_BDRY_coord),
            std::move(cc));
    }

    // Boundary maps of the dual cells, and the epsilons.
    // epsilon[d][pos] is the coefficient of D_b(sigma) in d D(sigma).
    // kappa[d][pos] lists the coefficients of the D(sigma') in d D(sigma).
    std::vector<std::vector<long>> epsilon(n + 1);
    std::vector<std::vector<std::map<long, long>>> kappa(n + 1);
    for (int k = 1; k <= n; ++k) {
        int d = n - k;
        epsilon[d].assign(nicIx[d].size(), 0);
        kappa[d].resize(nicIx[d].size());
        auto cc = std::make_unique<ccMapType>(2);
        for (size_t pos = 0; pos < nicIx[d].size(); ++pos) {
            auto v = applyBoundary(*B[k], dual[d][pos]);
            std::map<unsigned long, long> inner, outer;
            for (auto [r, val] : v)
                (isB[k - 1][r] ? outer : inner)[r] = val;
            kappa[d][pos] = decompose(inner, owner[k - 1], dual[d + 1]);
            unsigned long slot = 0;
            for (auto [cell, kap] : kappa[d][pos])
                cc->setEntry(MultiIndex<unsigned long>(pos, slot++),
                    coverFacetData(cell, kap, wordle));
            if (! outer.empty()) {
                long bpos = posIn(bcIx[d], nicIx[d][pos]);
                if (bpos < 0)
                    fail("an interior dual cell meets the boundary");
                auto e = decompose(outer, bowner[k - 1], bdual[d]);
                if (e.size() != 1 || e.begin()->first != bpos ||
                        (e.begin()->second != 1 && e.begin()->second != -1))
                    fail("a dual cell does not meet the boundary in its "
                        "boundary dual cell");
                epsilon[d][pos] = e.begin()->second;
            }
        }
        genCC.emplace(ChainComplexLocator(k, DUAL_REL_BDRY_coord),
            std::move(cc));
    }

    // Chain maps.
    for (int k = 0; k <= n; ++k) {
        int d = n - k;
        // DUAL_REL_BDRY -> MIX_REL_BDRY
        drmCM[k] = std::make_unique<MatrixInt>(mrIx[k].size(),
            numDualRelCells[k]);
        for (size_t pos = 0; pos < dual[d].size(); ++pos)
            for (auto [cell, x] : dual[d][pos]) {
                long r = posIn(mrIx[k], cell);
                if (r < 0)
                    fail("a top cube lies in the boundary");
                (*drmCM[k])(r, pos) += x;
            }
        // DUAL -> DUAL_REL_BDRY
        dtrCM[k] = std::make_unique<MatrixInt>(numDualRelCells[k],
            numDualCells[k]);
        for (size_t J = 0; J < dcIx[k].size(); ++J)
            (*dtrCM[k])(posIn(nicIx[d], dcIx[k][J]), J) = 1;

        if (k == n)
            continue;
        int bd = n - 1 - k; // dim of sigma for DUAL_BDRY_k
        // DUAL_BDRY -> MIX_BDRY
        dmbCM[k] = std::make_unique<MatrixInt>(mbIx[k].size(),
            numDualBdryCells[k]);
        for (size_t bpos = 0; bpos < bdual[bd].size(); ++bpos)
            for (auto [cell, x] : bdual[bd][bpos]) {
                long r = posIn(mbIx[k], cell);
                if (r < 0)
                    fail("a boundary cube is not in the boundary");
                (*dmbCM[k])(r, bpos) += x;
            }
        // DUAL_REL_BDRY_{k+1} -> DUAL_BDRY_k: D(sigma) -> epsilon D_b(sigma)
        dchCM[k] = std::make_unique<MatrixInt>(numDualBdryCells[k],
            numDualRelCells[k + 1]);
        // DUAL_BDRY_k -> DUAL_k: the collar retraction
        dbiCM[k] = std::make_unique<MatrixInt>(numDualCells[k],
            numDualBdryCells[k]);
        for (size_t pos = 0; pos < nicIx[bd].size(); ++pos) {
            long eps = epsilon[bd][pos];
            if (eps == 0)
                continue;
            long bpos = posIn(bcIx[bd], nicIx[bd][pos]);
            (*dchCM[k])(bpos, pos) = eps;
            for (auto [cell, kap] : kappa[bd][pos]) {
                long J = posIn(dcIx[k], nicIx[bd + 1][cell]);
                if (J >= 0)
                    (*dbiCM[k])(J, bpos) += -eps * kap;
            }
        }
    }
}

void CellularData::fillNewCoordinateSystems() {
    if (tri3)
        fillNewCoordinateSystems<3>(*tri3);
    else
        fillNewCoordinateSystems<4>(*tri4);
}

} // namespace regina
