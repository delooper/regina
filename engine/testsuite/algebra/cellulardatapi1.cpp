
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

#include <algorithm>
#include <functional>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <vector>

#include "algebra/abeliangroup.h"
#include "algebra/cellulardata.h"
#include "algebra/grouppresentation.h"
#include "algebra/homgrouppresentation.h"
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
        {
            // Non-abelian boundary groups.
            Triangulation<4> t = Example<4>::iBundle(Example<3>::poincare());
            t.simplify();
            v.push_back({ "Poincare x I", t });
        }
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

// ----------------------------------------------------------------------
// Fundamental groups in every coordinate system
// ----------------------------------------------------------------------

namespace {
    using regina::GroupExpression;
    using regina::GroupPresentation;
    using regina::HomGroupPresentation;
    using Hcs = CellularData::homology_coordinate_system;
    using PresLocator = CellularData::GroupPresLocator;
    using HomPresLocator = CellularData::HomGroupPresLocator;
    using Corner = CellularData::Corner;

    const Hcs wholeSystems[] = { CellularData::STD_coord,
        CellularData::DUAL_coord, CellularData::MIX_coord };
    const Hcs bdrySystems[] = { CellularData::STD_BDRY_coord,
        CellularData::DUAL_BDRY_coord, CellularData::MIX_BDRY_coord };

    std::string hcsName(Hcs h) {
        switch (h) {
            case CellularData::STD_coord: return "STD";
            case CellularData::DUAL_coord: return "DUAL";
            case CellularData::MIX_coord: return "MIX";
            case CellularData::STD_BDRY_coord: return "STD_BDRY";
            case CellularData::DUAL_BDRY_coord: return "DUAL_BDRY";
            case CellularData::MIX_BDRY_coord: return "MIX_BDRY";
            default: return "other";
        }
    }

    // Permutations of {0,...,k-1}, multiplied left to right:
    // (a*b)[x] = b[a[x]].
    using Perm = std::vector<int>;
    // A representation in S_k: the images of the generators.
    struct Rep {
        size_t k;
        std::vector<Perm> images;
    };

    Perm permIdentity(size_t k) {
        Perm p(k);
        for (size_t i = 0; i < k; ++i)
            p[i] = int(i);
        return p;
    }

    Perm permMult(const Perm& a, const Perm& b) {
        Perm c(a.size());
        for (size_t i = 0; i < a.size(); ++i)
            c[i] = b[a[i]];
        return c;
    }

    Perm permInverse(const Perm& a) {
        Perm c(a.size());
        for (size_t i = 0; i < a.size(); ++i)
            c[a[i]] = int(i);
        return c;
    }

    Perm permPower(Perm p, long e) {
        if (e < 0) {
            p = permInverse(p);
            e = -e;
        }
        Perm ans = permIdentity(p.size());
        while (e) {
            if (e & 1)
                ans = permMult(ans, p);
            p = permMult(p, p);
            e >>= 1;
        }
        return ans;
    }

    Perm evaluate(const GroupExpression& w, const std::vector<Perm>& images,
            size_t k) {
        Perm ans = permIdentity(k);
        for (const auto& t : w.terms())
            ans = permMult(ans, permPower(images[t.generator], t.exponent));
        return ans;
    }

    // Representations of p in S_k, by backtracking over the generators,
    // with the first generator sent to one permutation of each cycle type.
    // Non-abelian ones are preferred; at most max are returned, and the
    // search gives up after budget steps.
    std::vector<Rep> findReps(const GroupPresentation& p, size_t k,
            size_t max, size_t budget) {
        size_t g = p.countGenerators();
        if (g == 0)
            return {};
        std::vector<Perm> all;
        Perm q = permIdentity(k);
        do
            all.push_back(q);
        while (std::next_permutation(q.begin(), q.end()));
        std::vector<Perm> classes;
        std::set<std::vector<int>> types;
        for (const auto& x : all) {
            std::vector<int> type;
            std::vector<bool> done(k, false);
            for (size_t i = 0; i < k; ++i) {
                int len = 0;
                for (size_t j = i; ! done[j]; j = x[j]) {
                    done[j] = true;
                    ++len;
                }
                if (len)
                    type.push_back(len);
            }
            std::sort(type.begin(), type.end());
            if (types.insert(type).second)
                classes.push_back(x);
        }
        // Each relation is checked once its last generator is assigned.
        std::vector<std::vector<const GroupExpression*>> closeAt(g);
        for (const auto& r : p.relations()) {
            size_t m = 0;
            for (const auto& t : r.terms())
                m = std::max(m, t.generator);
            if (! r.terms().empty())
                closeAt[m].push_back(&r);
        }
        const Perm id = permIdentity(k);
        std::vector<Rep> nonAbelian, abelian;
        std::vector<Perm> cur(g);
        size_t steps = 0;
        std::function<bool(size_t)> search = [&](size_t i) -> bool {
            if (i == g) {
                bool na = false;
                for (size_t a = 0; a < g && ! na; ++a)
                    for (size_t b = a + 1; b < g && ! na; ++b)
                        if (permMult(cur[a], cur[b]) !=
                                permMult(cur[b], cur[a]))
                            na = true;
                if (na)
                    nonAbelian.push_back({ k, cur });
                else if (abelian.size() < max)
                    abelian.push_back({ k, cur });
                return nonAbelian.size() < max;
            }
            for (const auto& x : (i == 0 ? classes : all)) {
                if (++steps > budget)
                    return false;
                cur[i] = x;
                bool ok = true;
                for (auto r : closeAt[i])
                    if (evaluate(*r, cur, k) != id) {
                        ok = false;
                        break;
                    }
                if (ok && ! search(i + 1))
                    return false;
            }
            return true;
        };
        search(0);
        return nonAbelian.empty() ? abelian : nonAbelian;
    }

    bool isRep(const GroupPresentation& p, const Rep& r) {
        const Perm id = permIdentity(r.k);
        for (const auto& rel : p.relations())
            if (evaluate(rel, r.images, r.k) != id)
                return false;
        return true;
    }

    // Finite quotients of a presentation: representations in S_3, S_4 and
    // S_5, found for a simplified copy and pulled back to p.
    std::vector<Rep> finiteQuotients(const GroupPresentation& p) {
        GroupPresentation s(p);
        std::optional<HomGroupPresentation> h = s.simplify();
        std::vector<Rep> ans;
        for (size_t k : { 3, 4, 5 })
            for (const auto& r : findReps(s, k, 3, 400000)) {
                Rep pulled { k, {} };
                for (size_t i = 0; i < p.countGenerators(); ++i)
                    pulled.images.push_back(h ?
                        evaluate(h->evaluate(i), r.images, k) : r.images[i]);
                ans.push_back(std::move(pulled));
            }
        return ans;
    }

    // Caches the finite quotients of the presentations met in one test.
    class Quotients {
        private:
            std::map<std::string, std::vector<Rep>> cache_;
        public:
            const std::vector<Rep>& of(const GroupPresentation& p) {
                std::string key = p.str();
                auto it = cache_.find(key);
                if (it == cache_.end()) {
                    it = cache_.emplace(key, finiteQuotients(p)).first;
                    for (const auto& r : it->second)
                        EXPECT_TRUE(isRep(p, r));
                }
                return it->second;
            }
    };

    // Whether f sends every relation of its domain to a word that is
    // trivial in the given finite quotients of its codomain.
    bool isHomInQuotients(const HomGroupPresentation& f,
            const std::vector<Rep>& reps) {
        for (const auto& r : reps) {
            const Perm id = permIdentity(r.k);
            for (const auto& rel : f.domain().relations())
                if (evaluate(f.evaluate(rel), r.images, r.k) != id)
                    return false;
        }
        return true;
    }

    // Whether two maps on nGens generators agree in the given finite
    // quotients of their common codomain.
    bool agreeInQuotients(size_t nGens,
            const std::function<GroupExpression(size_t)>& f,
            const std::function<GroupExpression(size_t)>& g,
            const std::vector<Rep>& reps) {
        for (const auto& r : reps)
            for (size_t i = 0; i < nGens; ++i)
                if (evaluate(f(i), r.images, r.k) !=
                        evaluate(g(i), r.images, r.k))
                    return false;
        return true;
    }

    // A corner on boundary component i of the given kind, as Regina
    // numbers it; for an ideal component the corner is an ideal vertex.
    template <int n>
    Corner bdryCorner(const Triangulation<n>& tri, size_t reginaIdx) {
        auto bc = tri.boundaryComponent(reginaIdx);
        if (bc->isIdeal()) {
            const auto& e = bc->vertex(0)->embedding(0);
            return Corner(e.simplex()->index(), e.face());
        }
        const auto& e = bc->facet(0)->embedding(0);
        return Corner(e.simplex()->index(), e.face() == 0 ? 1 : 0, e.face());
    }

    // Boundary components of each kind, numbered as CellularData does.
    template <int n>
    std::vector<size_t> bdryList(const Triangulation<n>& tri, bool ideal) {
        std::vector<size_t> ans;
        for (auto bc : tri.boundaryComponents())
            if (bc->isIdeal() == ideal)
                ans.push_back(bc->index());
        return ans;
    }

    template <int n>
    void checkPresentations(const Named<n>& m) {
        SCOPED_TRACE(m.name);
        CellularData cd(m.tri);
        AbelianGroup h1 = m.tri.group().abelianisation();
        for (Hcs hcs : wholeSystems) {
            SCOPED_TRACE(hcsName(hcs));
            const GroupPresentation* p = cd.groupPresentation(
                PresLocator(hcs));
            ASSERT_NE(p, nullptr);
            EXPECT_EQ(p->abelianisation(), h1);
            EXPECT_EQ(p->abelianisation(), *cd.unmarkedGroup(
                CellularData::GroupLocator(1, CellularData::coVariant,
                hcs, 0)));
            // The same request, with the default corner spelled out, gives
            // the same presentation.
            int v0 = 0;
            for (int a = 0; a <= n; ++a)
                if (! m.tri.simplex(0)->vertex(a)->isIdeal()) {
                    v0 = a;
                    break;
                }
            EXPECT_EQ(cd.groupPresentation(PresLocator(hcs,
                CellularData::whole_manifold, std::nullopt, Corner(0, v0))),
                p);
            // Another corner gives the same group.
            const GroupPresentation* p2 = cd.groupPresentation(PresLocator(
                hcs, CellularData::whole_manifold, std::nullopt,
                Corner(m.tri.size() - 1, n)));
            ASSERT_NE(p2, nullptr);
            EXPECT_EQ(p2->abelianisation(), h1);
            // Requests that make no sense.
            EXPECT_EQ(cd.groupPresentation(PresLocator(hcs,
                CellularData::whole_manifold, 0)), nullptr);
            EXPECT_EQ(cd.groupPresentation(PresLocator(hcs,
                CellularData::standard_boundary)), nullptr);
            EXPECT_EQ(cd.groupPresentation(PresLocator(hcs,
                CellularData::whole_manifold, std::nullopt,
                Corner(m.tri.size(), 0))), nullptr);
            EXPECT_EQ(cd.groupPresentation(PresLocator(hcs,
                CellularData::whole_manifold, std::nullopt,
                Corner(0, n + 1))), nullptr);
        }
        for (Hcs hcs : { CellularData::STD_REL_BDRY_coord,
                CellularData::DUAL_REL_BDRY_coord,
                CellularData::MIX_REL_BDRY_coord })
            EXPECT_EQ(cd.groupPresentation(PresLocator(hcs)), nullptr);

        for (bool ideal : { false, true }) {
            auto kind = (ideal ? CellularData::ideal_boundary :
                CellularData::standard_boundary);
            std::vector<size_t> list = bdryList(m.tri, ideal);
            for (Hcs hcs : bdrySystems) {
                SCOPED_TRACE(hcsName(hcs));
                bool avail = (hcs != CellularData::DUAL_BDRY_coord ||
                    (! ideal && ! m.tri.isIdeal()));
                for (size_t i = 0; i < list.size(); ++i) {
                    SCOPED_TRACE(i);
                    const GroupPresentation* p = cd.groupPresentation(
                        PresLocator(hcs, kind, i));
                    if (! avail) {
                        EXPECT_EQ(p, nullptr);
                        continue;
                    }
                    ASSERT_NE(p, nullptr);
                    EXPECT_EQ(p->abelianisation(),
                        reginaBdryHomology(m.tri, list[i], 1));
                    EXPECT_EQ(p->abelianisation(), *cd.unmarkedGroup(
                        CellularData::GroupLocator(1,
                        CellularData::coVariant, hcs, 0, kind, i)));
                    // An explicit corner on that component.
                    Corner c = bdryCorner(m.tri, list[i]);
                    const GroupPresentation* pc = cd.groupPresentation(
                        PresLocator(hcs, kind, i, c));
                    ASSERT_NE(pc, nullptr);
                    EXPECT_EQ(pc->abelianisation(), p->abelianisation());
                    // A corner of the wrong component.
                    if (list.size() > 1) {
                        Corner other = bdryCorner(m.tri,
                            list[(i + 1) % list.size()]);
                        EXPECT_EQ(cd.groupPresentation(PresLocator(hcs, kind,
                            i, other)), nullptr);
                    }
                }
                const GroupPresentation* only = cd.groupPresentation(
                    PresLocator(hcs, kind));
                if (list.size() == 1 && avail)
                    EXPECT_EQ(only, cd.groupPresentation(
                        PresLocator(hcs, kind, 0)));
                else
                    EXPECT_EQ(only, nullptr);
                EXPECT_EQ(cd.groupPresentation(PresLocator(hcs, kind,
                    list.size())), nullptr);
            }
        }
    }

    template <int n>
    void checkWholeMaps(const Named<n>& m, Quotients& q) {
        SCOPED_TRACE(m.name);
        CellularData cd(m.tri);
        // Two corners of the last simplex.
        unsigned long s = m.tri.size() - 1;
        Corner c1(s, 0), c2(s, n);
        auto loc = [](Hcs h, const Corner& c) {
            return PresLocator(h, CellularData::whole_manifold, std::nullopt,
                c);
        };
        auto hom = [&](Hcs a, const Corner& ca, Hcs b, const Corner& cb) {
            return cd.homGroupPresentation(HomPresLocator(loc(a, ca),
                loc(b, cb)));
        };
        for (Hcs a : wholeSystems)
            for (Hcs b : wholeSystems) {
                SCOPED_TRACE(hcsName(a) + " -> " + hcsName(b));
                const HomGroupPresentation* f = hom(a, c1, b, c1);
                const HomGroupPresentation* g = hom(b, c1, a, c1);
                ASSERT_NE(f, nullptr);
                ASSERT_NE(g, nullptr);
                EXPECT_TRUE(f->markedAbelianisation().isIsomorphism());
                const auto& qa = q.of(f->domain());
                const auto& qb = q.of(f->codomain());
                EXPECT_TRUE(isHomInQuotients(*f, qb));
                // The round trip is the identity.
                EXPECT_TRUE(agreeInQuotients(f->domain().countGenerators(),
                    [&](size_t i) { return g->evaluate(f->evaluate(i)); },
                    [](size_t i) { return GroupExpression(i, 1); }, qa));
                // The map between two corners of one simplex does not
                // depend on the coordinate system it passes through.
                const HomGroupPresentation* direct = hom(a, c1, b, c2);
                ASSERT_NE(direct, nullptr);
                const auto& qb2 = q.of(direct->codomain());
                EXPECT_TRUE(isHomInQuotients(*direct, qb2));
                for (Hcs mid : wholeSystems) {
                    SCOPED_TRACE("via " + hcsName(mid));
                    const HomGroupPresentation* f1 = hom(a, c1, mid, c1);
                    const HomGroupPresentation* f2 = hom(mid, c1, mid, c2);
                    const HomGroupPresentation* f3 = hom(mid, c2, b, c2);
                    ASSERT_NE(f1, nullptr);
                    ASSERT_NE(f2, nullptr);
                    ASSERT_NE(f3, nullptr);
                    EXPECT_TRUE(agreeInQuotients(
                        f->domain().countGenerators(),
                        [&](size_t i) { return direct->evaluate(i); },
                        [&](size_t i) { return f3->evaluate(f2->evaluate(
                            f1->evaluate(i))); }, qb2));
                }
            }
        // Corners in different simplices are not comparable.
        if (m.tri.size() > 1)
            EXPECT_EQ(hom(CellularData::STD_coord, Corner(0, 0),
                CellularData::DUAL_coord, Corner(1, 0)), nullptr);
    }

    template <int n>
    void checkBdryMaps(const Named<n>& m, Quotients& q) {
        SCOPED_TRACE(m.name);
        CellularData cd(m.tri);
        for (bool ideal : { false, true }) {
            auto kind = (ideal ? CellularData::ideal_boundary :
                CellularData::standard_boundary);
            std::vector<size_t> list = bdryList(m.tri, ideal);
            for (size_t i = 0; i < list.size(); ++i) {
                SCOPED_TRACE(std::string(ideal ? "ideal " : "real ") +
                    "component " + std::to_string(i));
                Corner c = bdryCorner(m.tri, list[i]);
                Corner cw(c.simplex, c.vertex);
                std::vector<Hcs> bs;
                for (Hcs h : bdrySystems)
                    if (h != CellularData::DUAL_BDRY_coord ||
                            (! ideal && ! m.tri.isIdeal()))
                        bs.push_back(h);
                auto bloc = [&](Hcs h) {
                    return PresLocator(h, kind, i, c);
                };
                auto wloc = [&](Hcs h) {
                    return PresLocator(h, CellularData::whole_manifold,
                        std::nullopt, cw);
                };
                // Changes of coordinates on the boundary component.
                for (Hcs a : bs)
                    for (Hcs b : bs) {
                        SCOPED_TRACE(hcsName(a) + " -> " + hcsName(b));
                        const auto* f = cd.homGroupPresentation(
                            HomPresLocator(bloc(a), bloc(b)));
                        const auto* g = cd.homGroupPresentation(
                            HomPresLocator(bloc(b), bloc(a)));
                        ASSERT_NE(f, nullptr);
                        ASSERT_NE(g, nullptr);
                        EXPECT_TRUE(f->markedAbelianisation().
                            isIsomorphism());
                        EXPECT_TRUE(isHomInQuotients(*f,
                            q.of(f->codomain())));
                        EXPECT_TRUE(agreeInQuotients(
                            f->domain().countGenerators(),
                            [&](size_t j) {
                                return g->evaluate(f->evaluate(j)); },
                            [](size_t j) { return GroupExpression(j, 1); },
                            q.of(f->domain())));
                    }
                // Inclusions into the whole manifold.  Their abelianisations
                // agree with the inclusion on H_1.
                const auto* h1incl = cd.homGroup(CellularData::HomLocator(
                    CellularData::GroupLocator(1, CellularData::coVariant,
                        CellularData::STD_BDRY_coord, 0, kind, i),
                    CellularData::GroupLocator(1, CellularData::coVariant,
                        CellularData::STD_coord, 0)));
                ASSERT_NE(h1incl, nullptr);
                for (Hcs a : bs)
                    for (Hcs b : wholeSystems) {
                        SCOPED_TRACE(hcsName(a) + " into " + hcsName(b));
                        const auto* f = cd.homGroupPresentation(
                            HomPresLocator(bloc(a), wloc(b)));
                        ASSERT_NE(f, nullptr);
                        // A range with no corner takes the domain's.
                        EXPECT_EQ(cd.homGroupPresentation(HomPresLocator(
                            bloc(a), PresLocator(b)))->codomain().str(),
                            f->codomain().str());
                        auto ab = f->markedAbelianisation();
                        EXPECT_EQ(ab.kernel(), h1incl->kernel());
                        EXPECT_EQ(ab.cokernel(), h1incl->cokernel());
                        EXPECT_EQ(ab.image(), h1incl->image());
                        const auto& qw = q.of(f->codomain());
                        EXPECT_TRUE(isHomInQuotients(*f, qw));
                        // Squares of inclusions and changes of coordinates
                        // commute.
                        for (Hcs a2 : bs)
                            for (Hcs b2 : wholeSystems) {
                                if (a2 == a && b2 == b)
                                    continue;
                                const auto* g1 = cd.homGroupPresentation(
                                    HomPresLocator(bloc(a), bloc(a2)));
                                const auto* g2 = cd.homGroupPresentation(
                                    HomPresLocator(bloc(a2), wloc(b2)));
                                const auto* g3 = cd.homGroupPresentation(
                                    HomPresLocator(wloc(b2), wloc(b)));
                                ASSERT_NE(g1, nullptr);
                                ASSERT_NE(g2, nullptr);
                                ASSERT_NE(g3, nullptr);
                                EXPECT_TRUE(agreeInQuotients(
                                    f->domain().countGenerators(),
                                    [&](size_t j) { return f->evaluate(j); },
                                    [&](size_t j) {
                                        return g3->evaluate(g2->evaluate(
                                            g1->evaluate(j))); },
                                    qw)) << hcsName(a2) << " into "
                                    << hcsName(b2);
                            }
                    }
                // No maps from the whole manifold into a boundary component.
                EXPECT_EQ(cd.homGroupPresentation(HomPresLocator(
                    wloc(CellularData::STD_coord),
                    bloc(CellularData::STD_BDRY_coord))), nullptr);
            }
        }
    }

    std::vector<Named<3>> pi1Cases3() {
        std::vector<Named<3>> v;
        v.push_back({ "Poincare", Example<3>::poincare() });
        v.push_back({ "Weeks", Example<3>::weeks() });
        v.push_back({ "L(7,2)", Example<3>::lens(7, 2) });
        v.push_back({ "S2xS1", Example<3>::s2xs1() });
        v.push_back({ "RP2xS1", Example<3>::rp2xs1() });
        v.push_back({ "trefoil", Example<3>::trefoil() });
        v.push_back({ "Gieseking", Example<3>::gieseking() });
        v.push_back({ "ideal genus 2 handlebody",
            Example<3>::idealGenusTwoHandlebody() });
        for (auto& m : bounded3())
            v.push_back(std::move(m));
        return v;
    }

    std::vector<Named<4>> pi1Cases4() {
        std::vector<Named<4>> v;
        v.push_back({ "CP2", Example<4>::cp2() });
        v.push_back({ "RP4", Example<4>::rp4() });
        v.push_back({ "S3xS1", Example<4>::s3xs1() });
        {
            Triangulation<4> t = Example<4>::iBundle(Example<3>::poincare());
            t.finiteToIdeal();
            t.simplify();
            v.push_back({ "Poincare x I, coned (ideal)", t });
        }
        for (auto& m : bounded4())
            v.push_back(std::move(m));
        return v;
    }
}

TEST(CellularDataPi1Test, presentations3) {
    for (const auto& m : pi1Cases3())
        checkPresentations(m);
}

TEST(CellularDataPi1Test, presentations4) {
    for (const auto& m : pi1Cases4())
        checkPresentations(m);
}

TEST(CellularDataPi1Test, disconnected) {
    Triangulation<3> t = Example<3>::poincare();
    t.insertTriangulation(Example<3>::lst(3, 4));
    CellularData cd(t);
    for (Hcs hcs : wholeSystems)
        EXPECT_EQ(cd.groupPresentation(PresLocator(hcs)), nullptr);
    // The boundary torus is connected, so its group is defined; but it
    // does not include into a connected manifold.
    const GroupPresentation* p = cd.groupPresentation(PresLocator(
        CellularData::STD_BDRY_coord, CellularData::standard_boundary));
    ASSERT_NE(p, nullptr);
    EXPECT_EQ(p->abelianisation(), AbelianGroup(2));
    EXPECT_EQ(cd.homGroupPresentation(HomPresLocator(PresLocator(
        CellularData::STD_BDRY_coord, CellularData::standard_boundary),
        PresLocator(CellularData::STD_coord))), nullptr);
}

TEST(CellularDataPi1Test, mapsOfWholeManifolds3) {
    Quotients q;
    for (const auto& m : pi1Cases3())
        checkWholeMaps(m, q);
}

TEST(CellularDataPi1Test, mapsOfWholeManifolds4) {
    Quotients q;
    for (const auto& m : pi1Cases4())
        checkWholeMaps(m, q);
}

TEST(CellularDataPi1Test, mapsOfBoundaries3) {
    Quotients q;
    for (const auto& m : bounded3())
        checkBdryMaps(m, q);
}

TEST(CellularDataPi1Test, mapsOfBoundaries4) {
    Quotients q;
    for (const auto& m : bounded4())
        checkBdryMaps(m, q);
}

TEST(CellularDataPi1Test, quotientsDetectErrors) {
    // The finite-quotient checks above can tell conjugation by a
    // non-central element from the identity.
    CellularData cd(Example<3>::figureEight());
    const GroupPresentation* p = cd.groupPresentation(PresLocator(
        CellularData::DUAL_coord));
    ASSERT_NE(p, nullptr);
    ASSERT_GT(p->countGenerators(), 0);
    std::vector<Rep> reps = finiteQuotients(*p);
    ASSERT_FALSE(reps.empty());
    for (const auto& r : reps)
        EXPECT_TRUE(isRep(*p, r));
    bool found = false;
    for (size_t x = 0; x < p->countGenerators() && ! found; ++x) {
        auto conj = [&](size_t i) {
            GroupExpression w(x, 1);
            w.addTermLast(i, 1);
            w.addTermLast(x, -1);
            return w;
        };
        if (! agreeInQuotients(p->countGenerators(), conj,
                [](size_t i) { return GroupExpression(i, 1); }, reps))
            found = true;
    }
    EXPECT_TRUE(found);
}

TEST(CellularDataPi1Test, hurewicz) {
    auto check = [](const auto& m) {
        SCOPED_TRACE(m.name);
        CellularData cd(m.tri);
        for (Hcs hcs : wholeSystems) {
            SCOPED_TRACE(hcsName(hcs));
            const auto* h = cd.hurewiczMap(PresLocator(hcs));
            ASSERT_NE(h, nullptr);
            EXPECT_TRUE(h->isCycleMap());
            EXPECT_TRUE(h->isIsomorphism());
            EXPECT_EQ(h->domain().ccRank(), cd.groupPresentation(
                PresLocator(hcs))->countGenerators());
        }
        for (bool ideal : { false, true }) {
            auto kind = (ideal ? CellularData::ideal_boundary :
                CellularData::standard_boundary);
            for (size_t i = 0; i < bdryList(m.tri, ideal).size(); ++i)
                for (Hcs hcs : bdrySystems) {
                    const auto* h = cd.hurewiczMap(PresLocator(hcs, kind, i));
                    if (hcs == CellularData::DUAL_BDRY_coord &&
                            (ideal || m.tri.isIdeal())) {
                        EXPECT_EQ(h, nullptr);
                        continue;
                    }
                    ASSERT_NE(h, nullptr);
                    EXPECT_TRUE(h->isCycleMap());
                    EXPECT_TRUE(h->isIsomorphism());
                }
        }
        EXPECT_TRUE(cd.pi1CoordinateIsomorphismsVerified());
        // Copies keep working.
        CellularData copy(cd);
        EXPECT_TRUE(copy.pi1CoordinateIsomorphismsVerified());
    };
    for (const auto& m : pi1Cases3())
        check(m);
    for (const auto& m : pi1Cases4())
        check(m);

    // A disconnected manifold has no fundamental group, but its boundary
    // components do.
    Triangulation<3> t = Example<3>::poincare();
    t.insertTriangulation(Example<3>::lst(3, 4));
    CellularData cd(t);
    EXPECT_EQ(cd.hurewiczMap(PresLocator(CellularData::STD_coord)), nullptr);
    EXPECT_NE(cd.hurewiczMap(PresLocator(CellularData::STD_BDRY_coord,
        CellularData::standard_boundary)), nullptr);
    EXPECT_TRUE(cd.pi1CoordinateIsomorphismsVerified());
}

namespace {
    // All representations of p in S_k, with the first generator sent to
    // one permutation of each cycle type (so every conjugacy class of
    // representations appears at least once).
    std::vector<Rep> allReps(const GroupPresentation& p, size_t k) {
        size_t g = p.countGenerators();
        std::vector<Rep> ans;
        if (g == 0) {
            ans.push_back({ k, {} });
            return ans;
        }
        std::vector<Perm> all;
        Perm q = permIdentity(k);
        do
            all.push_back(q);
        while (std::next_permutation(q.begin(), q.end()));
        std::vector<Perm> classes;
        std::set<std::vector<int>> types;
        for (const auto& x : all) {
            std::vector<int> type;
            std::vector<bool> done(k, false);
            for (size_t i = 0; i < k; ++i) {
                int len = 0;
                for (size_t j = i; ! done[j]; j = x[j]) {
                    done[j] = true;
                    ++len;
                }
                if (len)
                    type.push_back(len);
            }
            std::sort(type.begin(), type.end());
            if (types.insert(type).second)
                classes.push_back(x);
        }
        std::vector<std::vector<const GroupExpression*>> closeAt(g);
        for (const auto& r : p.relations()) {
            size_t m = 0;
            for (const auto& t : r.terms())
                m = std::max(m, t.generator);
            if (! r.terms().empty())
                closeAt[m].push_back(&r);
        }
        const Perm id = permIdentity(k);
        std::vector<Perm> cur(g);
        std::function<void(size_t)> search = [&](size_t i) {
            if (i == g) {
                ans.push_back({ k, cur });
                return;
            }
            for (const auto& x : (i == 0 ? classes : all)) {
                cur[i] = x;
                bool ok = true;
                for (auto r : closeAt[i])
                    if (evaluate(*r, cur, k) != id) {
                        ok = false;
                        break;
                    }
                if (ok)
                    search(i + 1);
            }
        };
        search(0);
        return ans;
    }

    // A canonical form of a representation under conjugation, or an empty
    // vector if it is not transitive.
    std::vector<int> canonicalForm(const Rep& r) {
        size_t k = r.k, g = r.images.size();
        std::vector<int> best;
        for (size_t start = 0; start < k; ++start) {
            std::vector<int> label(k, -1);
            std::vector<size_t> order { start };
            label[start] = 0;
            for (size_t h = 0; h < order.size(); ++h)
                for (size_t x = 0; x < g; ++x) {
                    size_t y = r.images[x][order[h]];
                    if (label[y] < 0) {
                        label[y] = int(order.size());
                        order.push_back(y);
                    }
                }
            if (order.size() < k)
                return {};
            std::vector<int> form;
            for (size_t x = 0; x < g; ++x)
                for (size_t i = 0; i < k; ++i)
                    form.push_back(label[r.images[x][order[i]]]);
            if (best.empty() || form < best)
                best = std::move(form);
        }
        return best;
    }

    // The transitive representations of p in S_k, one from each
    // conjugacy class, found for a simplified copy and pulled back to p.
    std::vector<std::vector<std::vector<unsigned long>>> transitiveReps(
            const GroupPresentation& p, size_t k) {
        GroupPresentation s(p);
        std::optional<HomGroupPresentation> h = s.simplify();
        std::set<std::vector<int>> seen;
        std::vector<std::vector<std::vector<unsigned long>>> ans;
        for (const auto& r : allReps(s, k)) {
            std::vector<int> form = canonicalForm(r);
            if (form.empty() || ! seen.insert(form).second)
                continue;
            std::vector<std::vector<unsigned long>> pulled;
            for (size_t i = 0; i < p.countGenerators(); ++i) {
                Perm img = (h ? evaluate(h->evaluate(i), r.images, k) :
                    r.images[i]);
                pulled.emplace_back(img.begin(), img.end());
            }
            ans.push_back(std::move(pulled));
        }
        return ans;
    }

    // The abelianisations of the index k subgroups, one from each
    // conjugacy class, as Regina's own enumerateCovers() finds them.
    std::vector<std::string> subgroupH1s(const GroupPresentation& p,
            size_t k) {
        GroupPresentation s(p);
        s.simplify();
        std::vector<std::string> ans;
        auto act = [&](GroupPresentation&& sub) {
            ans.push_back(sub.abelianisation().str());
        };
        switch (k) {
            case 2: s.enumerateCovers<2>(act); break;
            case 3: s.enumerateCovers<3>(act); break;
            case 4: s.enumerateCovers<4>(act); break;
            case 5: s.enumerateCovers<5>(act); break;
            default: break;
        }
        std::sort(ans.begin(), ans.end());
        return ans;
    }

    template <int n>
    void checkCovers(const Named<n>& m, size_t maxDegree) {
        SCOPED_TRACE(m.name);
        CellularData cd(m.tri);
        long chi = 0;
        for (int k = 0; k <= n; ++k) {
            long r = cd.unmarkedGroup(CellularData::GroupLocator(k,
                CellularData::coVariant, CellularData::DUAL_coord, 0))->rank();
            chi += (k % 2 ? -r : r);
        }
        std::vector<PresLocator> locs;
        for (Hcs h : wholeSystems)
            locs.push_back(PresLocator(h));
        locs.push_back(PresLocator(CellularData::STD_coord,
            CellularData::whole_manifold, std::nullopt,
            Corner(m.tri.size() - 1, n)));
        for (size_t d = 2; d <= maxDegree; ++d) {
            SCOPED_TRACE(d);
            std::vector<std::string> expect = subgroupH1s(
                *cd.groupPresentation(PresLocator(CellularData::STD_coord)),
                d);
            for (size_t i = 0; i < locs.size(); ++i) {
                SCOPED_TRACE(i);
                const GroupPresentation* p = cd.groupPresentation(locs[i]);
                ASSERT_NE(p, nullptr);
                std::vector<std::string> got;
                for (const auto& rep : transitiveReps(*p, d)) {
                    std::vector<AbelianGroup> hom =
                        cd.coverHomology(locs[i], rep);
                    ASSERT_EQ(hom.size(), n + 1);
                    EXPECT_EQ(hom[0], AbelianGroup(1));
                    long c = 0;
                    for (int k = 0; k <= n; ++k)
                        c += (k % 2 ? -1 : 1) * long(hom[k].rank());
                    EXPECT_EQ(c, long(d) * chi);
                    got.push_back(hom[1].str());
                }
                std::sort(got.begin(), got.end());
                EXPECT_EQ(got, expect);
            }
        }
        // A representation of MIX_coord, pulled back along the canonical
        // maps, gives the same cover in every coordinate system.
        for (size_t d = 2; d <= maxDegree; ++d) {
            const GroupPresentation* mix = cd.groupPresentation(
                PresLocator(CellularData::MIX_coord));
            for (const auto& rep : transitiveReps(*mix, d)) {
                std::vector<AbelianGroup> want = cd.coverHomology(
                    PresLocator(CellularData::MIX_coord), rep);
                for (Hcs h : { CellularData::STD_coord,
                        CellularData::DUAL_coord }) {
                    const HomGroupPresentation* f = cd.homGroupPresentation(
                        HomPresLocator(PresLocator(h),
                        PresLocator(CellularData::MIX_coord)));
                    ASSERT_NE(f, nullptr);
                    std::vector<Perm> repPerms;
                    for (const auto& x : rep)
                        repPerms.emplace_back(x.begin(), x.end());
                    std::vector<std::vector<unsigned long>> back;
                    for (size_t i = 0; i < f->domain().countGenerators();
                            ++i) {
                        Perm img = evaluate(f->evaluate(i), repPerms, d);
                        back.emplace_back(img.begin(), img.end());
                    }
                    EXPECT_EQ(cd.coverHomology(PresLocator(h), back), want);
                }
            }
        }

        // The trivial cover is the manifold.
        for (const auto& loc : locs) {
            std::vector<std::vector<unsigned long>> triv(
                cd.groupPresentation(loc)->countGenerators(),
                std::vector<unsigned long>{ 0 });
            std::vector<AbelianGroup> hom = cd.coverHomology(loc, triv);
            for (int k = 0; k <= n; ++k)
                EXPECT_EQ(hom[k], *cd.unmarkedGroup(CellularData::GroupLocator(
                    k, CellularData::coVariant, CellularData::DUAL_coord, 0)));
        }
        // Bad requests.
        EXPECT_THROW(cd.coverHomology(PresLocator(CellularData::STD_BDRY_coord),
            {}), regina::InvalidArgument);
        const GroupPresentation* p = cd.groupPresentation(
            PresLocator(CellularData::MIX_coord));
        EXPECT_THROW(cd.coverHomology(PresLocator(CellularData::MIX_coord),
            std::vector<std::vector<unsigned long>>(p->countGenerators() + 1,
            std::vector<unsigned long>{ 0 })), regina::InvalidArgument);
    }
}

TEST(CellularDataPi1Test, covers3) {
    checkCovers(Named<3>{ "figure eight", Example<3>::figureEight() }, 4);
    checkCovers(Named<3>{ "trefoil", Example<3>::trefoil() }, 4);
    checkCovers(Named<3>{ "Gieseking", Example<3>::gieseking() }, 4);
    // The Poincare sphere's first covers have degree 5 (from A_5).
    checkCovers(Named<3>{ "Poincare", Example<3>::poincare() }, 5);
    checkCovers(Named<3>{ "L(8,3)", Example<3>::lens(8, 3) }, 4);
    checkCovers(Named<3>{ "genus 2 handlebody", Example<3>::handlebody(2) },
        3);
    checkCovers(Named<3>{ "solid Klein bottle",
        Example<3>::solidKleinBottle() }, 4);
    {
        Triangulation<3> t = Example<3>::whitehead();
        t.truncate(t.vertex(0));
        t.simplify();
        checkCovers(Named<3>{ "Whitehead, one cusp truncated", t }, 3);
    }
}

TEST(CellularDataPi1Test, covers4) {
    checkCovers(Named<4>{ "RP4", Example<4>::rp4() }, 2);
    {
        Triangulation<4> t = Example<4>::iBundle(Example<3>::poincare());
        t.finiteToIdeal();
        t.simplify();
        checkCovers(Named<4>{ "Poincare x I, coned (ideal)", t }, 3);
    }
    {
        Triangulation<4> t = Example<4>::iBundle(Example<3>::lens(3, 1));
        t.simplify();
        checkCovers(Named<4>{ "L(3,1) x I", t }, 3);
    }
}

// ----------------------------------------------------------------------
// Cells lifted to the universal cover, in every coordinate system
// ----------------------------------------------------------------------

namespace {
    template <int n>
    void checkLifts(const Named<n>& m, Quotients& q) {
        SCOPED_TRACE(m.name);
        if (! m.tri.isConnected())
            return;
        CellularData cd(m.tri);
        for (Hcs h : wholeSystems) {
            SCOPED_TRACE(hcsName(h));
            PresLocator loc(h);
            const GroupPresentation* p = cd.groupPresentation(loc);
            ASSERT_NE(p, nullptr);
            // Forgetting the translates gives the chain complex.
            for (unsigned long k = 1; k <= n; ++k) {
                const regina::MatrixInt* B = cd.integerChainComplex(
                    CellularData::ChainComplexLocator(k, h));
                ASSERT_NE(B, nullptr);
                regina::MatrixInt sum(B->rows(), B->columns());
                for (unsigned long c = 0; c < B->columns(); ++c)
                    for (const auto& f : cd.liftedBoundary(loc, k, c)) {
                        EXPECT_TRUE(f.sign == 1 || f.sign == -1);
                        ASSERT_LT(f.cell, B->rows());
                        for (const auto& t : f.word.terms())
                            ASSERT_LT(t.generator, p->countGenerators());
                        sum(f.cell, c) += f.sign;
                    }
                EXPECT_EQ(sum, *B);
            }
            // In finite quotients the cover is a chain complex.  (The
            // homology of covers is checked against enumerateCovers() in
            // the covers tests; this is a quicker sanity check.)
            // (MIX_coord presentations are large, so finding their finite
            // quotients is slow; MIX_coord covers are checked there too.)
            if (h == CellularData::MIX_coord)
                continue;
            size_t used = 0;
            for (const auto& r : q.of(*p)) {
                if (r.k > 4)
                    continue;
                if (++used > 2)
                    break;
                std::vector<std::vector<unsigned long>> rep;
                for (const auto& x : r.images)
                    rep.emplace_back(x.begin(), x.end());
                for (unsigned long k = 1; k < n; ++k) {
                    regina::MatrixInt a = cd.coverBoundaryMap(loc, rep, k);
                    regina::MatrixInt b = cd.coverBoundaryMap(loc, rep, k + 1);
                    EXPECT_TRUE((a * b).isZero());
                }
            }
        }
        EXPECT_THROW(cd.liftedBoundary(PresLocator(
            CellularData::STD_BDRY_coord), 1, 0), regina::InvalidArgument);
        EXPECT_THROW(cd.liftedBoundary(PresLocator(CellularData::MIX_coord),
            n + 1, 0), regina::InvalidArgument);
    }
}

TEST(CellularDataPi1Test, liftedCells3) {
    Quotients q;
    for (const auto& m : pi1Cases3())
        checkLifts(m, q);
}

TEST(CellularDataPi1Test, liftedCells4) {
    Quotients q;
    for (const auto& m : pi1Cases4())
        checkLifts(m, q);
}

// ----------------------------------------------------------------------
// Finite abelian covers
// ----------------------------------------------------------------------

namespace {
    using regina::HomMarkedAbelianGroup;
    using regina::MarkedAbelianGroup;
    using regina::Vector;
    using regina::Integer;

    // Whether two SNF vectors of g describe the same element.
    bool sameElement(const MarkedAbelianGroup& g, const Vector<Integer>& a,
            const Vector<Integer>& b) {
        for (size_t j = 0; j < g.snfRank(); ++j) {
            Integer d = a[j] - b[j];
            if (j < g.countInvariantFactors()) {
                if (d % g.invariantFactor(j) != 0)
                    return false;
            } else if (d != 0)
                return false;
        }
        return true;
    }

    // Whether f(x) = sum of g(x) over the maps g, for every SNF generator.
    bool equalsSum(const HomMarkedAbelianGroup& f,
            const std::vector<HomMarkedAbelianGroup>& gs) {
        const MarkedAbelianGroup& dom = f.domain();
        for (size_t j = 0; j < dom.snfRank(); ++j) {
            Vector<Integer> e(dom.snfRank());
            e[j] = 1;
            Vector<Integer> sum(f.codomain().snfRank());
            for (const auto& g : gs)
                sum += g.evalSNF(e);
            if (! sameElement(f.codomain(), f.evalSNF(e), sum))
                return false;
        }
        return true;
    }

    // General checks on an abelian cover.
    template <int n>
    void checkAbelianCover(const CellularData& cd, Hcs h,
            const CellularData::AbelianCover& c, long chi) {
        SCOPED_TRACE(hcsName(h));
        unsigned long order = 1;
        for (auto x : c.invariants)
            order *= x;
        ASSERT_EQ(c.homology.size(), n + 1);
        ASSERT_EQ(c.deck.size(), n + 1);
        ASSERT_EQ(c.projection.size(), n + 1);
        ASSERT_EQ(c.transfer.size(), n + 1);
        EXPECT_EQ(c.homology[0].rank(), c.components);
        long e = 0;
        for (int k = 0; k <= n; ++k)
            e += (k % 2 ? -1 : 1) * long(c.homology[k].rank());
        EXPECT_EQ(e, long(order) * chi);
        for (int k = 0; k <= n; ++k) {
            SCOPED_TRACE(k);
            const MarkedAbelianGroup& base = *cd.markedGroup(
                CellularData::GroupLocator(k, CellularData::coVariant, h, 0));
            // Each deck transformation is an automorphism of the right
            // order, and they commute.
            for (size_t i = 0; i < c.invariants.size(); ++i) {
                const auto& g = c.deck[k][i];
                EXPECT_TRUE(g.isCycleMap());
                EXPECT_TRUE(g.isIsomorphism());
                HomMarkedAbelianGroup pw = g;
                for (unsigned long t = 1; t < c.invariants[i]; ++t)
                    pw = g * pw;
                EXPECT_TRUE(pw.isIdentity());
                for (size_t i2 = 0; i2 < i; ++i2)
                    EXPECT_TRUE(equalsSum(g * c.deck[k][i2],
                        { c.deck[k][i2] * g }));
                // The covering map does not see the deck group.
                EXPECT_TRUE(equalsSum(c.projection[k] * g,
                    { c.projection[k] }));
            }
            // projection o transfer is multiplication by |A|.
            EXPECT_TRUE(equalsSum(c.projection[k] * c.transfer[k],
                std::vector<HomMarkedAbelianGroup>(order,
                HomMarkedAbelianGroup(base, base,
                regina::MatrixInt::identity(base.ccRank())))));
            // transfer o projection is the sum over the deck group (for a
            // cyclic group).
            if (c.invariants.size() == 1) {
                std::vector<HomMarkedAbelianGroup> powers;
                HomMarkedAbelianGroup pw(c.homology[k], c.homology[k],
                    regina::MatrixInt::identity(c.homology[k].ccRank()));
                for (unsigned long t = 0; t < order; ++t) {
                    powers.push_back(pw);
                    pw = c.deck[k][0] * pw;
                }
                EXPECT_TRUE(equalsSum(c.transfer[k] * c.projection[k],
                    powers));
            }
        }
    }

    template <int n>
    long eulerChar(const CellularData& cd) {
        long chi = 0;
        for (int k = 0; k <= n; ++k)
            chi += (k % 2 ? -1 : 1) * long(cd.unmarkedGroup(
                CellularData::GroupLocator(k, CellularData::coVariant,
                CellularData::DUAL_coord, 0))->rank());
        return chi;
    }

    // The n-fold cyclic covers of a knot complement (H_1 = Z): H_1 of the
    // cover is Z + H_1 of the branched cover.
    void checkCyclic(const Triangulation<3>& tri, const char* name,
            unsigned long deg, const AbelianGroup& expectH1) {
        SCOPED_TRACE(name);
        SCOPED_TRACE(deg);
        CellularData cd(tri);
        long chi = eulerChar<3>(cd);
        for (Hcs h : wholeSystems) {
            auto c = cd.abelianCover(h, { deg }, { { 1 } });
            EXPECT_EQ(c.components, 1);
            EXPECT_EQ(c.homology[1].unmarked(), expectH1);
            checkAbelianCover<3>(cd, h, c, chi);
        }
    }
}

TEST(CellularDataPi1Test, abelianCoversOfKnots) {
    // The branched double and triple covers of the figure eight knot are
    // L(5,2) and the Hantzsche-Wendt manifold; those of the trefoil are
    // L(3,1) and the quaternionic manifold S^3/Q8.
    checkCyclic(Example<3>::figureEight(), "figure eight", 2,
        AbelianGroup(1, { 5 }));
    checkCyclic(Example<3>::figureEight(), "figure eight", 3,
        AbelianGroup(1, { 4, 4 }));
    checkCyclic(Example<3>::trefoil(), "trefoil", 2,
        AbelianGroup(1, { 3 }));
    checkCyclic(Example<3>::trefoil(), "trefoil", 3,
        AbelianGroup(1, { 2, 2 }));
    // The trefoil's 6-fold branched cover has H_1 = Z^2.
    checkCyclic(Example<3>::trefoil(), "trefoil", 6, AbelianGroup(3));
    // Degree 1 is the manifold itself.
    checkCyclic(Example<3>::trefoil(), "trefoil", 1, AbelianGroup(1));
}

TEST(CellularDataPi1Test, abelianCoversOfClosedManifolds) {
    {
        SCOPED_TRACE("L(8,3)");
        CellularData cd(Example<3>::lens(8, 3));
        long chi = eulerChar<3>(cd);
        for (Hcs h : wholeSystems) {
            // The universal cover is S^3.
            auto c = cd.abelianCover(h, { 8 }, { { 1 } });
            EXPECT_EQ(c.components, 1);
            EXPECT_EQ(c.homology[1].unmarked(), AbelianGroup());
            EXPECT_EQ(c.homology[3].unmarked(), AbelianGroup(1));
            checkAbelianCover<3>(cd, h, c, chi);
            // The 4-fold cover is L(2,1).
            c = cd.abelianCover(h, { 4 }, { { 3 } });
            EXPECT_EQ(c.homology[1].unmarked(), AbelianGroup(0, { 2 }));
            checkAbelianCover<3>(cd, h, c, chi);
            // A homomorphism that is not onto: two copies of L(4,3).
            c = cd.abelianCover(h, { 2, 2 }, { { 1, 0 } });
            EXPECT_EQ(c.components, 2);
            EXPECT_EQ(c.homology[1].unmarked(), AbelianGroup(0, { 4, 4 }));
            checkAbelianCover<3>(cd, h, c, chi);
        }
        // Not a homomorphism: Z_8 -> Z_3.
        EXPECT_THROW(cd.abelianCover(CellularData::STD_coord, { 3 },
            { { 1 } }), regina::InvalidArgument);
        // Wrong sizes and systems.
        EXPECT_THROW(cd.abelianCover(CellularData::STD_coord, { 2 }, {}),
            regina::InvalidArgument);
        EXPECT_THROW(cd.abelianCover(CellularData::STD_coord, { 2 },
            { { 1, 1 } }), regina::InvalidArgument);
        EXPECT_THROW(cd.abelianCover(CellularData::STD_coord, { 0 },
            { { 0 } }), regina::InvalidArgument);
        EXPECT_THROW(cd.abelianCover(CellularData::STD_BDRY_coord, { 2 },
            { { 0 } }), regina::InvalidArgument);
    }
    {
        // T^3 -> T^3, the 2 x 3 cover.
        SCOPED_TRACE("T3");
        Triangulation<3> t = Example<3>::threeTorus();
        CellularData cd(t);
        long chi = eulerChar<3>(cd);
        for (Hcs h : wholeSystems) {
            auto c = cd.abelianCover(h, { 2, 3 },
                { { 1, 0 }, { 0, 1 }, { 0, 0 } });
            EXPECT_EQ(c.components, 1);
            EXPECT_EQ(c.homology[1].unmarked(), AbelianGroup(3));
            EXPECT_EQ(c.homology[2].unmarked(), AbelianGroup(3));
            checkAbelianCover<3>(cd, h, c, chi);
        }
    }
    {
        SCOPED_TRACE("RP4");
        CellularData cd(Example<4>::rp4());
        long chi = eulerChar<4>(cd);
        for (Hcs h : wholeSystems) {
            auto c = cd.abelianCover(h, { 2 }, { { 1 } });
            EXPECT_EQ(c.components, 1);
            EXPECT_EQ(c.homology[1].unmarked(), AbelianGroup());
            EXPECT_EQ(c.homology[2].unmarked(), AbelianGroup());
            EXPECT_EQ(c.homology[4].unmarked(), AbelianGroup(1));
            checkAbelianCover<4>(cd, h, c, chi);
        }
    }
    {
        SCOPED_TRACE("S3xS1");
        CellularData cd(Example<4>::s3xs1());
        long chi = eulerChar<4>(cd);
        for (Hcs h : wholeSystems) {
            auto c = cd.abelianCover(h, { 5 }, { { 1 } });
            EXPECT_EQ(c.homology[1].unmarked(), AbelianGroup(1));
            EXPECT_EQ(c.homology[3].unmarked(), AbelianGroup(1));
            checkAbelianCover<4>(cd, h, c, chi);
        }
    }
}

// ----------------------------------------------------------------------
// Covering spaces as triangulations
// ----------------------------------------------------------------------

namespace {
    template <int n>
    std::vector<AbelianGroup> homologyOf(const Triangulation<n>& t) {
        CellularData cd(t);
        std::vector<AbelianGroup> ans;
        for (int k = 0; k <= n; ++k)
            ans.push_back(*cd.unmarkedGroup(CellularData::GroupLocator(k,
                CellularData::coVariant, CellularData::DUAL_coord, 0)));
        return ans;
    }

    // Checks that simplex s * d + i of the cover lies over simplex s, with
    // the gluings of the base.
    template <int n>
    void checkProjection(const Triangulation<n>& base,
            const Triangulation<n>& cover, size_t d) {
        ASSERT_EQ(cover.size(), base.size() * d);
        for (size_t c = 0; c < cover.size(); ++c) {
            const auto* s = cover.simplex(c);
            const auto* b = base.simplex(c / d);
            for (int f = 0; f <= n; ++f) {
                ASSERT_EQ(s->adjacentSimplex(f) == nullptr,
                    b->adjacentSimplex(f) == nullptr);
                if (! b->adjacentSimplex(f))
                    continue;
                EXPECT_EQ(s->adjacentSimplex(f)->index() / d,
                    b->adjacentSimplex(f)->index());
                EXPECT_EQ(s->adjacentGluing(f), b->adjacentGluing(f));
            }
        }
    }

    template <int n>
    void checkCoverTriangulations(const Named<n>& m, size_t maxDegree) {
        SCOPED_TRACE(m.name);
        CellularData cd(m.tri);
        std::vector<PresLocator> locs;
        for (Hcs h : wholeSystems)
            locs.push_back(PresLocator(h));
        locs.push_back(PresLocator(CellularData::MIX_coord,
            CellularData::whole_manifold, std::nullopt,
            Corner(m.tri.size() - 1, n)));
        for (size_t d = 1; d <= maxDegree; ++d) {
            SCOPED_TRACE(d);
            for (size_t i = 0; i < locs.size(); ++i) {
                SCOPED_TRACE(i);
                const GroupPresentation* p = cd.groupPresentation(locs[i]);
                ASSERT_NE(p, nullptr);
                for (const auto& rep : transitiveReps(*p, d)) {
                    Triangulation<n> t = cd.template coverTriangulation<n>(
                        locs[i], rep);
                    EXPECT_TRUE(t.isValid());
                    EXPECT_TRUE(t.isConnected());
                    if (m.tri.isOrientable())
                        EXPECT_TRUE(t.isOrientable());
                    checkProjection(m.tri, t, d);
                    std::vector<AbelianGroup> want =
                        cd.coverHomology(locs[i], rep);
                    EXPECT_EQ(homologyOf(t), want);
                    // And independently of CellularData:
                    EXPECT_EQ(t.template homology<1>(), want[1]);
                }
            }
        }
    }
}

TEST(CellularDataPi1Test, coverTriangulations3) {
    checkCoverTriangulations(Named<3>{ "figure eight",
        Example<3>::figureEight() }, 3);
    checkCoverTriangulations(Named<3>{ "Gieseking", Example<3>::gieseking() },
        3);
    checkCoverTriangulations(Named<3>{ "L(8,3)", Example<3>::lens(8, 3) }, 4);
    checkCoverTriangulations(Named<3>{ "genus 2 handlebody",
        Example<3>::handlebody(2) }, 3);
    checkCoverTriangulations(Named<3>{ "solid Klein bottle",
        Example<3>::solidKleinBottle() }, 3);
    // The Poincare sphere's 5-fold cover (from A_5 acting on 5 points).
    checkCoverTriangulations(Named<3>{ "Poincare", Example<3>::poincare() },
        5);
}

TEST(CellularDataPi1Test, coverTriangulations4) {
    checkCoverTriangulations(Named<4>{ "RP4", Example<4>::rp4() }, 2);
    {
        Triangulation<4> t = Example<4>::iBundle(Example<3>::lens(3, 1));
        t.simplify();
        checkCoverTriangulations(Named<4>{ "L(3,1) x I", t }, 3);
    }
}

TEST(CellularDataPi1Test, coverTriangulationSpecialCases) {
    // The orientation double cover, from w1 on pi_1.
    for (const auto& tri : { Example<3>::gieseking(),
            Example<3>::solidKleinBottle(), Example<3>::rp2xs1() }) {
        CellularData cd(tri);
        PresLocator g(CellularData::DUAL_coord);
        std::vector<std::vector<unsigned long>> rep;
        for (bool w : cd.pi1StiefelWhitney1(g))
            rep.push_back(w ? std::vector<unsigned long>{ 1, 0 } :
                std::vector<unsigned long>{ 0, 1 });
        Triangulation<3> t = cd.coverTriangulation<3>(g, rep);
        EXPECT_TRUE(t.isOrientable());
        EXPECT_TRUE(t.isConnected());
        EXPECT_EQ(homologyOf(t), homologyOf(tri.doubleCover()));
    }
    // The universal cover of L(8,3) is S^3; finite abelian covers come
    // from AbelianCover::representation.
    {
        CellularData cd(Example<3>::lens(8, 3));
        for (Hcs h : wholeSystems) {
            auto c = cd.abelianCover(h, { 8 }, { { 1 } });
            Triangulation<3> t = cd.coverTriangulation<3>(PresLocator(h),
                c.representation);
            EXPECT_TRUE(t.isSphere());
            c = cd.abelianCover(h, { 2, 2 }, { { 1, 0 } });
            t = cd.coverTriangulation<3>(PresLocator(h), c.representation);
            EXPECT_EQ(t.countComponents(), c.components);
            std::vector<AbelianGroup> want;
            for (const auto& g : c.homology)
                want.push_back(g.unmarked());
            EXPECT_EQ(homologyOf(t)[1], want[1]);
        }
    }
    // A cover of a bounded manifold keeps its boundary.
    {
        CellularData cd(Example<3>::handlebody(2));
        auto c = cd.abelianCover(CellularData::STD_coord, { 3 },
            { { 1 }, { 0 } });
        Triangulation<3> t = cd.coverTriangulation<3>(
            PresLocator(CellularData::STD_coord), c.representation);
        EXPECT_EQ(t.countBoundaryComponents(), 1);
        // A genus 2 handlebody's 3-fold cover is a genus 4 handlebody.
        EXPECT_EQ(t.homology<1>(), AbelianGroup(4));
    }
    // Bad requests.
    {
        CellularData cd(Example<3>::lens(8, 3));
        EXPECT_THROW(cd.coverTriangulation<4>(
            PresLocator(CellularData::STD_coord), {}),
            regina::InvalidArgument);
        EXPECT_THROW(cd.coverTriangulation<3>(
            PresLocator(CellularData::STD_BDRY_coord), {}),
            regina::InvalidArgument);
        const GroupPresentation* p = cd.groupPresentation(
            PresLocator(CellularData::STD_coord));
        EXPECT_THROW(cd.coverTriangulation<3>(
            PresLocator(CellularData::STD_coord),
            std::vector<std::vector<unsigned long>>(p->countGenerators() + 1,
            std::vector<unsigned long>{ 0 })), regina::InvalidArgument);
        CellularData empty((Triangulation<3>()));
        EXPECT_THROW(empty.coverTriangulation<3>(
            PresLocator(CellularData::DUAL_coord), {}),
            regina::InvalidArgument);
    }
}

// ----------------------------------------------------------------------
// Covers from homomorphisms onto finite groups
// ----------------------------------------------------------------------

namespace {
    using FG = CellularData::finite_group_type;

    // Counts the classes, and checks that each representation is a
    // transitive homomorphism whose covers are connected and agree with
    // coverHomology().  Returns H_1 of each natural-action cover.
    template <int n>
    std::vector<std::string> checkQuotients(const Triangulation<n>& tri,
            FG type, unsigned long param, size_t expectCount,
            unsigned long expectOrder) {
        CellularData cd(tri);
        std::vector<std::string> h1s;
        for (Hcs h : wholeSystems) {
            SCOPED_TRACE(hcsName(h));
            PresLocator g(h);
            auto qs = cd.finiteQuotients(g, type, param);
            EXPECT_EQ(qs.size(), expectCount);
            std::vector<std::string> mine;
            for (const auto& q : qs) {
                EXPECT_EQ(q.order, expectOrder);
                EXPECT_EQ(q.regularRepresentation.size(),
                    cd.groupPresentation(g)->countGenerators());
                for (const auto* rep : { &q.representation,
                        &q.regularRepresentation }) {
                    // Dense Smith normal forms make the larger regular
                    // covers slow, so check those in DUAL_coord only.
                    if (rep == &q.regularRepresentation &&
                            (expectOrder > 60 || h != CellularData::DUAL_coord))
                        continue;
                    Triangulation<n> t =
                        cd.template coverTriangulation<n>(g, *rep);
                    EXPECT_TRUE(t.isConnected());
                    EXPECT_EQ(t.size(), tri.size() * (*rep)[0].size());
                    EXPECT_EQ(t.template homology<1>(),
                        cd.coverHomology(g, *rep)[1]);
                }
                if (q.regularRepresentation.front().size() != expectOrder)
                    ADD_FAILURE() << "regular cover has the wrong degree";
                mine.push_back(cd.coverHomology(g, q.representation)[1]
                    .str());
            }
            std::sort(mine.begin(), mine.end());
            if (h == CellularData::STD_coord)
                h1s = mine;
            else
                EXPECT_EQ(mine, h1s);
        }
        return h1s;
    }
}

TEST(CellularDataPi1Test, finiteQuotients) {
    // Figure eight knot: determinant 5, so two classes onto D5 (they
    // differ by an outer automorphism) and none onto S3 = D3.
    checkQuotients(Example<3>::figureEight(), CellularData::dihedral_group,
        5, 2, 10);
    checkQuotients(Example<3>::figureEight(), CellularData::dihedral_group,
        3, 0, 6);
    // Trefoil: one 3-colouring class onto S3.
    checkQuotients(Example<3>::trefoil(), CellularData::symmetric_group,
        3, 1, 6);
    // Poincare sphere: pi_1 = SL(2,5), the binary icosahedral group.
    // Onto A5 = PSL(2,5) in two classes (Out(A5) = Z2).  The point
    // stabilisers of A5 on 5 points and of PSL(2,5) on 6 points pull back
    // to SL(2,3) (H_1 = Z3) and the binary dihedral group of order 20
    // (H_1 = Z4).
    {
        Triangulation<3> p = Example<3>::poincare();
        auto a5 = checkQuotients(p, CellularData::alternating_group, 5, 2,
            60);
        EXPECT_EQ(a5, std::vector<std::string>(2, "Z_3"));
        auto psl = checkQuotients(p, CellularData::PSL2_group, 5, 2, 60);
        EXPECT_EQ(psl, std::vector<std::string>(2, "Z_4"));
        // Onto SL(2,5) itself: the automorphisms, two classes.  Its
        // stabiliser of a non-zero vector is Z5, so the 24-fold cover is
        // a lens space.
        auto sl = checkQuotients(p, CellularData::SL2_group, 5, 2, 120);
        EXPECT_EQ(sl, std::vector<std::string>(2, "Z_5"));
        // The regular cover for A5 is SO(3) = RP^3, and for SL(2,5) S^3.
        CellularData cd(p);
        PresLocator g(CellularData::DUAL_coord);
        auto q = cd.finiteQuotients(g, CellularData::alternating_group, 5);
        ASSERT_FALSE(q.empty());
        EXPECT_EQ(cd.coverHomology(g, q[0].regularRepresentation)[1],
            AbelianGroup(0, { 2 }));
        q = cd.finiteQuotients(g, CellularData::SL2_group, 5);
        ASSERT_FALSE(q.empty());
        EXPECT_TRUE(cd.coverTriangulation<3>(g, q[0].regularRepresentation)
            .isSphere());
        // Nothing onto S5 or PGL(2,5) (both have A5 of index 2, and pi_1
        // is perfect).
        EXPECT_TRUE(cd.finiteQuotients(g, CellularData::symmetric_group,
            5).empty());
        EXPECT_TRUE(cd.finiteQuotients(g, CellularData::PGL2_group,
            5).empty());
    }
    // Field arithmetic over F_4 and F_9: PSL(2,4) = A5 and PSL(2,9) = A6
    // have the right orders, and the Poincare sphere maps onto
    // PSL(2,4) = A5 (twice).
    {
        CellularData cd(Example<3>::poincare());
        PresLocator g(CellularData::DUAL_coord);
        auto q = cd.finiteQuotients(g, CellularData::PSL2_group, 4);
        EXPECT_EQ(q.size(), 2);
        for (const auto& x : q)
            EXPECT_EQ(x.order, 60);
        CellularData rp3(Example<3>::lens(2, 1));
        EXPECT_TRUE(rp3.finiteQuotients(PresLocator(CellularData::DUAL_coord),
            CellularData::PSL2_group, 9).empty());
    }
    // A 4-manifold: RP4 has no non-abelian quotients, and L(3,1) x I has
    // none onto S3.
    checkQuotients(Example<4>::rp4(), CellularData::dihedral_group, 3, 0, 6);
    // Bad requests.
    CellularData cd(Example<3>::figureEight());
    PresLocator g(CellularData::DUAL_coord);
    EXPECT_THROW(cd.finiteQuotients(g, CellularData::PSL2_group, 6),
        regina::InvalidArgument);
    EXPECT_THROW(cd.finiteQuotients(g, CellularData::dihedral_group, 2),
        regina::InvalidArgument);
    EXPECT_THROW(cd.finiteQuotients(g, CellularData::GL2_group, 17),
        regina::InvalidArgument);
    EXPECT_THROW(cd.finiteQuotients(PresLocator(CellularData::STD_BDRY_coord),
        CellularData::symmetric_group, 3), regina::InvalidArgument);
}

TEST(CellularDataPi1Test, abelianCoverFromHomomorphism) {
    // L(8,3): H_1 = Z8 onto Z4 and onto Z8, given as maps of marked groups.
    CellularData cd(Example<3>::lens(8, 3));
    for (Hcs h : wholeSystems) {
        SCOPED_TRACE(hcsName(h));
        const MarkedAbelianGroup* h1 = cd.markedGroup(
            CellularData::GroupLocator(1, CellularData::coVariant, h, 0));
        ASSERT_EQ(h1->snfRank(), 1);
        for (unsigned long m : { 4, 8 }) {
            MarkedAbelianGroup A(1, m);
            // A chain map: project each chain to the cycles, read off its
            // SNF coordinate, and send it there.
            regina::MatrixInt mat(A.ccRank(), h1->ccRank());
            for (size_t c = 0; c < h1->ccRank(); ++c)
                mat(0, c) = h1->snfRep(h1->cycleProjection(c))[0];
            HomMarkedAbelianGroup phi(*h1, A, mat);
            auto c1 = cd.abelianCover(h, phi);
            auto c2 = cd.abelianCover(h, { m }, { { 1 } });
            EXPECT_EQ(c1.representation, c2.representation);
            EXPECT_EQ(c1.components, 1);
            Triangulation<3> t = cd.coverTriangulation<3>(PresLocator(h),
                c1.representation);
            EXPECT_EQ(t.homology<1>(), m == 8 ? AbelianGroup() :
                AbelianGroup(0, { 2 }));
        }
        // The codomain must be finite, and the domain H_1.
        EXPECT_THROW(cd.abelianCover(h, HomMarkedAbelianGroup(*h1,
            MarkedAbelianGroup(1, 0), regina::MatrixInt(1, h1->ccRank()))),
            regina::InvalidArgument);
    }
}
