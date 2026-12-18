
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

/*
 * Boundary components: which boundary component every boundary cell
 * belongs to, and the homology of single boundary components.
 *
 * The chain complexes STD_BDRY_coord, DUAL_BDRY_coord and MIX_BDRY_coord
 * are direct sums of the chain complexes of the boundary components,
 * since no boundary map joins cells of two different components.  So
 * the homology of a union of components is the homology of the
 * corresponding blocks of the boundary matrices, and the maps into and
 * out of it are the corresponding blocks of the full chain maps.
 */

#include "algebra/cellulardata.h"
#include "algebra/cellulardata-cubes.h"
#include "triangulation/dim3.h"
#include "triangulation/dim4.h"

namespace regina {

using namespace cubes;

template <int n>
void CellularData::buildBoundaryIndexing(const Triangulation<n>& tri) {
    bdryCompKind.clear();
    stdBdryCompRegina.clear();
    idBdryCompRegina.clear();
    for (auto bc : tri.boundaryComponents()) {
        if (bc->isIdeal()) {
            bdryCompKind.emplace_back(true, idBdryCompRegina.size());
            idBdryCompRegina.push_back(bc->index());
        } else {
            bdryCompKind.emplace_back(false, stdBdryCompRegina.size());
            stdBdryCompRegina.push_back(bc->index());
        }
    }

    bcLabel.assign(bcIx.size(), {});
    for (int k = 0; k < static_cast<int>(bcIx.size()) && k < n; ++k) {
        bcLabel[k].resize(bcIx[k].size());
        dispatch<n - 1>(k, [&](auto kc) {
            constexpr int kk = decltype(kc)::value;
            for (size_t j = 0; j < bcIx[k].size(); ++j)
                bcLabel[k][j] = tri.template face<kk>(bcIx[k][j])->
                    boundaryComponent()->index();
        });
    }

    // icIx[k][j] = (k+2) * (index of a (k+1)-face) + (vertex of that face).
    icLabel.assign(icIx.size(), {});
    for (int k = 0; k < static_cast<int>(icIx.size()) && k < n; ++k) {
        icLabel[k].resize(icIx[k].size());
        dispatch<n>(k + 1, [&](auto fc) {
            constexpr int ff = decltype(fc)::value;
            if constexpr (ff >= 1) {
                for (size_t j = 0; j < icIx[k].size(); ++j) {
                    unsigned long q = icIx[k][j] / (k + 2);
                    int v = icIx[k][j] % (k + 2);
                    if constexpr (ff == n)
                        icLabel[k][j] = tri.simplex(q)->vertex(v)->
                            boundaryComponent()->index();
                    else
                        icLabel[k][j] = tri.template face<ff>(q)->vertex(v)->
                            boundaryComponent()->index();
                }
            }
        });
    }
}

void CellularData::buildBoundaryIndexing() {
    if (tri4)
        buildBoundaryIndexing<4>(*tri4);
    else
        buildBoundaryIndexing<3>(*tri3);
}

unsigned long CellularData::bdryCellLabel(homology_coordinate_system hcs,
        unsigned long dim, unsigned long idx) const {
    int n = (tri4 ? 4 : 3);
    if (hcs == STD_BDRY_coord) {
        if (idx < bcIx[dim].size())
            return bcLabel[dim][idx];
        return icLabel[dim][idx - bcIx[dim].size()];
    }
    if (hcs == DUAL_BDRY_coord)
        return bcLabel[n - 1 - dim][idx];
    // MIX_BDRY_coord: the cube C(tau, rho) lies in the boundary component
    // of rho; the ideal cells are those of STD_BDRY_coord.
    unsigned long mix = mbIx[dim][idx];
    unsigned long ans = 0;
    auto find = [&](auto mc) {
        if (mix >= mc.nonIdealCount(dim)) {
            ans = icLabel[dim][mix - mc.nonIdealCount(dim)];
            return;
        }
        int t = mc.tauDim(dim, mix);
        unsigned long d = dim + t;
        unsigned long pos = (mix - mc.blockOffset(dim, t)) /
            binomial(d + 1, t + 1);
        unsigned long face = nicIx[d][pos];
        auto it = std::lower_bound(bcIx[d].begin(), bcIx[d].end(), face);
        ans = bcLabel[d][it - bcIx[d].begin()];
    };
    if (tri4)
        find(MixCubes<4>(nicIx));
    else
        find(MixCubes<3>(nicIx));
    return ans;
}

std::optional<std::vector<bool>> CellularData::bdrySelection(
        const GroupLocator& g, unsigned long dim, bool& ok) const {
    ok = true;
    if (g.sub_man == whole_manifold && ! g.component)
        return std::nullopt;
    if ((g.hcs != STD_BDRY_coord && g.hcs != DUAL_BDRY_coord &&
            g.hcs != MIX_BDRY_coord) || g.sub_man == whole_manifold) {
        ok = false;
        return std::nullopt;
    }
    bool wantIdeal = (g.sub_man == ideal_boundary);
    const auto& list = (wantIdeal ? idBdryCompRegina : stdBdryCompRegina);
    if (g.component && *g.component >= list.size()) {
        ok = false;
        return std::nullopt;
    }
    std::vector<bool> sel(cellCount(ChainComplexLocator(dim, g.hcs)));
    for (unsigned long j = 0; j < sel.size(); ++j) {
        unsigned long lab = bdryCellLabel(g.hcs, dim, j);
        sel[j] = (g.component ? (lab == list[*g.component]) :
            (bdryCompKind[lab].first == wantIdeal));
    }
    return sel;
}

namespace {
    // The rows and columns of m that are selected.
    MatrixInt restrictMatrix(const MatrixInt& m,
            const std::optional<std::vector<bool>>& rows,
            const std::optional<std::vector<bool>>& cols) {
        std::vector<size_t> r, c;
        for (size_t i = 0; i < m.rows(); ++i)
            if ((! rows) || (*rows)[i])
                r.push_back(i);
        for (size_t j = 0; j < m.columns(); ++j)
            if ((! cols) || (*cols)[j])
                c.push_back(j);
        MatrixInt ans(r.size(), c.size());
        for (size_t i = 0; i < r.size(); ++i)
            for (size_t j = 0; j < c.size(); ++j)
                ans(i, j) = m(r[i], c[j]);
        return ans;
    }
}

bool CellularData::groupMatrices(const GroupLocator& g, MatrixInt& M,
        MatrixInt& N) const {
    unsigned long aDim = (tri4 ? 4 : 3);
    unsigned long topDim = ((g.hcs == STD_BDRY_coord) ||
        (g.hcs == DUAL_BDRY_coord) || (g.hcs == MIX_BDRY_coord)) ?
        aDim - 1 : aDim;
    if (g.dim > topDim)
        return false;
    // A -- N --> B -- M --> C
    const MatrixInt* ccN = (g.dim == topDim ? nullptr :
        integerChainComplex(ChainComplexLocator(g.dim + 1, g.hcs)));
    const MatrixInt* ccM = (g.dim == 0 ? nullptr :
        integerChainComplex(ChainComplexLocator(g.dim, g.hcs)));
    if ((g.dim != topDim && ! ccN) || (g.dim != 0 && ! ccM))
        return false;
    MatrixInt fullN = (ccN ? *ccN : MatrixInt(
        cellCount(ChainComplexLocator(topDim, g.hcs)), 0));
    MatrixInt fullM = (ccM ? *ccM : MatrixInt(0,
        cellCount(ChainComplexLocator(0, g.hcs))));

    bool ok;
    auto selB = bdrySelection(g, g.dim, ok);
    if (! ok)
        return false;
    if (! selB) {
        M = std::move(fullM);
        N = std::move(fullN);
        return true;
    }
    std::optional<std::vector<bool>> selA, selC;
    if (g.dim < topDim)
        selA = bdrySelection(g, g.dim + 1, ok);
    if (g.dim > 0)
        selC = bdrySelection(g, g.dim - 1, ok);
    // An empty selection for a missing neighbouring dimension keeps the
    // zero rows/columns of the placeholder matrices.
    M = restrictMatrix(fullM, (g.dim > 0 ? selC : std::nullopt), selB);
    N = restrictMatrix(fullN, selB, (g.dim < topDim ? selA :
        std::nullopt));
    return true;
}

} // namespace regina
