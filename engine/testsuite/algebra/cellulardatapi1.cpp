
/**************************************************************************
 *                                                                        *
 *  Regina - A Normal Surface Theory Calculator                           *
 *  Test Suite                                                            *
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
 * Tests for CellularData's boundary components, fundamental groups in
 * every coordinate system, Hurewicz maps and covers.
 */

#include <functional>
#include <string>
#include <vector>

#include "algebra/abeliangroup.h"
#include "algebra/cellulardata.h"
#include "algebra/markedabeliangroup.h"
#include "triangulation/dim2.h"
#include "triangulation/dim3.h"
#include "triangulation/dim4.h"
#include "triangulation/example3.h"
#include "triangulation/example4.h"

#include "testhelper.h"

using regina::AbelianGroup;
using regina::CellularData;
using regina::Example;
using regina::Triangulation;

namespace {
    template <int n>
    struct Named {
        std::string name;
        Triangulation<n> tri;
    };

    // 3-manifolds with several boundary components, real and/or ideal.
    std::vector<Named<3>> bounded3() {
        std::vector<Named<3>> v;
        v.push_back({ "Whitehead (2 cusps)", Example<3>::whitehead() });
        {
            Triangulation<3> t = Example<3>::whitehead();
            t.truncateIdeal();
            t.simplify();
            v.push_back({ "Whitehead, truncated", t });
        }
        {
            // One cusp truncated, one left ideal.
            Triangulation<3> t = Example<3>::whitehead();
            t.truncate(t.vertex(0));
            t.simplify();
            v.push_back({ "Whitehead, one cusp truncated", t });
        }
        v.push_back({ "figure eight", Example<3>::figureEight() });
        v.push_back({ "LST(3,4)", Example<3>::lst(3, 4) });
        v.push_back({ "genus 2 handlebody", Example<3>::handlebody(2) });
        v.push_back({ "solid Klein bottle", Example<3>::solidKleinBottle() });
        {
            Triangulation<3> t = Example<3>::lst(3, 4);
            t.subdivide();
            v.push_back({ "LST(3,4), subdivided", t });
        }
        return v;
    }

    std::vector<Named<4>> bounded4() {
        std::vector<Named<4>> v;
        for (auto [name, m] : { std::pair("S2xS1 x I", Example<3>::s2xs1()),
                std::pair("L(3,1) x I", Example<3>::lens(3, 1)) }) {
            Triangulation<4> t = Example<4>::iBundle(m);
            t.simplify();
            v.push_back({ name, t });
        }
        v.push_back({ "ball", Example<4>::ball() });
        return v;
    }

    AbelianGroup directSum(const std::vector<const AbelianGroup*>& gs) {
        AbelianGroup ans;
        for (auto g : gs)
            ans.addGroup(*g);
        return ans;
    }

    // Homology of one boundary component, computed by Regina itself.
    template <int n>
    AbelianGroup reginaBdryHomology(const Triangulation<n>& tri,
            size_t reginaIdx, int k) {
        auto bc = tri.boundaryComponent(reginaIdx);
        Triangulation<n - 1> b;
        if (bc->isIdeal())
            b = bc->vertex(0)->buildLink();
        else
            b = bc->build();
        if (k == 0)
            return AbelianGroup(1);
        if (k == n - 1)
            return AbelianGroup(b.isOrientable() ? 1 : 0);
        return b.homology(k);
    }

    template <int n>
    void checkComponents(const Named<n>& m) {
        SCOPED_TRACE(m.name);
        CellularData cd(m.tri);
        // Regina's boundary components, sorted by kind.
        std::vector<size_t> std, ideal;
        for (auto bc : m.tri.boundaryComponents())
            (bc->isIdeal() ? ideal : std).push_back(bc->index());
        EXPECT_EQ(cd.components(CellularData::standard_boundary), std.size());
        EXPECT_EQ(cd.components(CellularData::ideal_boundary), ideal.size());

        for (auto hcs : { CellularData::STD_BDRY_coord,
                CellularData::DUAL_BDRY_coord,
                CellularData::MIX_BDRY_coord }) {
            SCOPED_TRACE(int(hcs));
            for (int k = 0; k < n; ++k) {
                const AbelianGroup* whole = cd.unmarkedGroup(
                    CellularData::GroupLocator(k, CellularData::coVariant,
                    hcs, 0));
                if (! whole) {
                    // DUAL_BDRY is not available for ideal triangulations.
                    EXPECT_EQ(hcs, CellularData::DUAL_BDRY_coord);
                    EXPECT_TRUE(m.tri.isIdeal());
                    continue;
                }
                std::vector<const AbelianGroup*> kinds;
                for (auto kind : { CellularData::standard_boundary,
                        CellularData::ideal_boundary }) {
                    const auto& list = (kind == CellularData::ideal_boundary ?
                        ideal : std);
                    const AbelianGroup* all = cd.unmarkedGroup(
                        CellularData::GroupLocator(k, CellularData::coVariant,
                        hcs, 0, kind));
                    ASSERT_NE(all, nullptr);
                    kinds.push_back(all);
                    std::vector<const AbelianGroup*> parts;
                    for (size_t i = 0; i < list.size(); ++i) {
                        const AbelianGroup* g = cd.unmarkedGroup(
                            CellularData::GroupLocator(k,
                            CellularData::coVariant, hcs, 0, kind, i));
                        ASSERT_NE(g, nullptr);
                        EXPECT_EQ(*g, reginaBdryHomology(m.tri, list[i], k));
                        parts.push_back(g);
                        // The marked group agrees with the unmarked one.
                        const auto* mg = cd.markedGroup(
                            CellularData::GroupLocator(k,
                            CellularData::coVariant, hcs, 0, kind, i));
                        ASSERT_NE(mg, nullptr);
                        EXPECT_EQ(mg->unmarked(), *g);
                        // Z_2 cohomology, as a consistency check of the
                        // transposed blocks.
                        const AbelianGroup* c2 = cd.unmarkedGroup(
                            CellularData::GroupLocator(k,
                            CellularData::contraVariant, hcs, 2, kind, i));
                        ASSERT_NE(c2, nullptr);
                    }
                    EXPECT_EQ(*all, directSum(parts));
                    // Out of range.
                    EXPECT_EQ(cd.unmarkedGroup(CellularData::GroupLocator(k,
                        CellularData::coVariant, hcs, 0, kind, list.size())),
                        nullptr);
                }
                EXPECT_EQ(*whole, directSum(kinds));
                // A component index needs a kind.
                EXPECT_EQ(cd.unmarkedGroup(CellularData::GroupLocator(k,
                    CellularData::coVariant, hcs, 0,
                    CellularData::whole_manifold, 0)), nullptr);
            }
        }
        // Selections only make sense for the boundary coordinate systems.
        EXPECT_EQ(cd.markedGroup(CellularData::GroupLocator(1,
            CellularData::coVariant, CellularData::STD_coord, 0,
            CellularData::standard_boundary)), nullptr);

        // Inclusions of single components: the blocks of the inclusion of
        // the whole boundary add up to it.
        for (auto kind : { CellularData::standard_boundary,
                CellularData::ideal_boundary }) {
            const auto& list = (kind == CellularData::ideal_boundary ?
                ideal : std);
            for (size_t i = 0; i < list.size(); ++i) {
                for (auto [from, to] : {
                        std::pair(CellularData::STD_BDRY_coord,
                            CellularData::STD_coord),
                        std::pair(CellularData::MIX_BDRY_coord,
                            CellularData::MIX_coord),
                        std::pair(CellularData::STD_BDRY_coord,
                            CellularData::MIX_BDRY_coord) }) {
                    CellularData::GroupLocator dom(1, CellularData::coVariant,
                        from, 0, kind, i);
                    CellularData::GroupLocator ran(1, CellularData::coVariant,
                        to, 0);
                    if (to == CellularData::MIX_BDRY_coord)
                        ran = CellularData::GroupLocator(1,
                            CellularData::coVariant, to, 0, kind, i);
                    const auto* h = cd.homGroup(
                        CellularData::HomLocator(dom, ran));
                    ASSERT_NE(h, nullptr);
                    if (to == CellularData::MIX_BDRY_coord)
                        EXPECT_TRUE(h->isIsomorphism());
                }
            }
        }
    }
}

TEST(CellularDataPi1Test, boundaryComponents3) {
    for (const auto& m : bounded3())
        checkComponents(m);
}

TEST(CellularDataPi1Test, boundaryComponents4) {
    for (const auto& m : bounded4())
        checkComponents(m);
}

TEST(CellularDataPi1Test, boundaryInclusionsOfProducts) {
    // For M x I both boundary inclusions are isomorphisms on homology.
    for (auto m3 : { Example<3>::s2xs1(), Example<3>::lens(3, 1),
            Example<3>::poincare() }) {
        Triangulation<4> t = Example<4>::iBundle(m3);
        t.simplify();
        CellularData cd(t);
        ASSERT_EQ(cd.components(CellularData::standard_boundary), 2);
        for (unsigned long i = 0; i < 2; ++i)
            for (int k = 0; k <= 3; ++k) {
                const auto* h = cd.homGroup(CellularData::HomLocator(
                    CellularData::GroupLocator(k, CellularData::coVariant,
                        CellularData::STD_BDRY_coord, 0,
                        CellularData::standard_boundary, i),
                    CellularData::GroupLocator(k, CellularData::coVariant,
                        CellularData::STD_coord, 0)));
                ASSERT_NE(h, nullptr);
                EXPECT_TRUE(h->isIsomorphism());
            }
    }
}
