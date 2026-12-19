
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

#include "maths/primes.h"

#include <cmath>
#include <map>
#include "link/examplelink.h"
#include "link/link.h"
#include "maths/circlepacking.h"
#include "triangulation/example2.h"
#include "triangulation/example3.h"
#include "triangulation/example4.h"

#include "testhelper.h"

using regina::Example;
using regina::ExampleLink;
using regina::FailedPrecondition;
using regina::Link;
using regina::Triangulation;

static size_t count(const std::string& s, const std::string& pattern) {
    size_t ans = 0;
    for (size_t pos = s.find(pattern); pos != std::string::npos;
            pos = s.find(pattern, pos + 1))
        ++ans;
    return ans;
}

static bool wellFormed(const std::string& s) {
    return s.starts_with("<svg ") && s.ends_with("</svg>\n");
}

TEST(DiagramsTest, packDisc) {
    // A hexagonal disc of radius k, with its triangles anticlockwise.
    for (int k = 1; k <= 4; ++k) {
        std::map<std::pair<int, int>, size_t> id;
        auto inside = [k](int q, int r) {
            return std::max({ std::abs(q), std::abs(r), std::abs(q + r) }) <= k;
        };
        for (int q = -k; q <= k; ++q)
            for (int r = -k; r <= k; ++r)
                if (inside(q, r))
                    id[{q, r}] = id.size();
        std::vector<std::array<size_t, 3>> tris;
        for (int q = -k - 1; q <= k; ++q)
            for (int r = -k - 1; r <= k; ++r) {
                if (inside(q, r) && inside(q + 1, r) && inside(q, r + 1))
                    tris.push_back({ id[{q, r}], id[{q + 1, r}],
                        id[{q, r + 1}] });
                if (inside(q + 1, r) && inside(q + 1, r + 1) &&
                        inside(q, r + 1))
                    tris.push_back({ id[{q + 1, r}], id[{q + 1, r + 1}],
                        id[{q, r + 1}] });
            }
        std::vector<size_t> boundary;
        for (const auto& [p, v] : id)
            if (std::max({ std::abs(p.first), std::abs(p.second),
                    std::abs(p.first + p.second) }) == k)
                boundary.push_back(v);

        auto pack = regina::detail::packDisc(id.size(), tris, boundary);
        SCOPED_TRACE_NUMERIC(k);
        EXPECT_LT(pack.error, 1e-8);
        for (const auto& t : tris) {
            for (int i = 0; i < 3; ++i) {
                size_t a = t[i], b = t[(i + 1) % 3];
                double d = std::hypot(pack.centre[a][0] - pack.centre[b][0],
                    pack.centre[a][1] - pack.centre[b][1]);
                EXPECT_NEAR(d, pack.radius[a] + pack.radius[b],
                    1e-6 * (pack.radius[a] + pack.radius[b]));
            }
            // Anticlockwise triangles stay anticlockwise.
            const auto& A = pack.centre[t[0]];
            const auto& B = pack.centre[t[1]];
            const auto& C = pack.centre[t[2]];
            EXPECT_GT((B[0] - A[0]) * (C[1] - A[1]) -
                (B[1] - A[1]) * (C[0] - A[0]), 0);
        }
    }
}

TEST(DiagramsTest, triangulation2) {
    auto verify = [](const Triangulation<2>& tri, const char* name) {
        SCOPED_TRACE_CSTRING(name);
        auto s = tri.svg();
        ASSERT_TRUE(s.has_value());
        EXPECT_TRUE(wellFormed(*s));
        // One blue dot per vertex.
        EXPECT_EQ(count(*s, "fill=\"#1f5fbf\""), tri.countVertices());

        auto plain = tri.svg(600, false);
        ASSERT_TRUE(plain.has_value());
        EXPECT_EQ(count(*plain, "<text"), 0);
    };

    verify(Example<2>::sphereOctahedron(), "Octahedron");
    verify(Example<2>::sphereTetrahedron(), "Tetrahedron");
    verify(Example<2>::sphere(), "Two-triangle sphere");
    verify(Example<2>::disc(), "Disc");
    {
        Triangulation<2> t = Example<2>::sphereOctahedron();
        t.subdivide();
        verify(t, "Subdivided octahedron");
        t.removeTriangleAt(0);
        verify(t, "Subdivided octahedron minus a triangle");
    }
    {
        Triangulation<2> t = Example<2>::sphere();
        t.subdivide();
        verify(t, "Subdivided two-triangle sphere");
    }

    EXPECT_FALSE(Example<2>::torus().svg().has_value());
    EXPECT_FALSE(Example<2>::rp2().svg().has_value());
    EXPECT_FALSE(Example<2>::annulus().svg().has_value());
    EXPECT_FALSE(Triangulation<2>().svg().has_value());
    {
        Triangulation<2> t = Example<2>::sphereOctahedron();
        t.insertTriangulation(Example<2>::disc());
        EXPECT_FALSE(t.svg().has_value());
    }
}

TEST(DiagramsTest, faceLinks) {
    {
        auto tri = Example<3>::poincare();
        for (auto v : tri.vertices()) {
            auto s = v->linkSVG();
            ASSERT_TRUE(s.has_value());
            EXPECT_TRUE(wellFormed(*s));
            EXPECT_EQ(count(*s, "fill=\"#1f5fbf\""),
                v->buildLink().countVertices());
            EXPECT_NE(s->find("link of vertex"), std::string::npos);
        }
    }
    {
        auto tri = Example<3>::figureEight();
        for (auto v : tri.vertices())
            EXPECT_FALSE(v->linkSVG().has_value());
    }
    {
        auto tri = Example<3>::ball();
        tri.subdivide();
        for (auto v : tri.vertices())
            EXPECT_TRUE(v->linkSVG().has_value());
    }
    for (const auto& tri : { Example<4>::cp2(), Example<4>::rp4(),
            Example<4>::s2xs2() }) {
        for (auto e : tri.edges()) {
            auto s = e->linkSVG();
            ASSERT_TRUE(s.has_value());
            EXPECT_TRUE(wellFormed(*s));
            EXPECT_NE(s->find("link of edge"), std::string::npos);
        }
    }
}

TEST(DiagramsTest, links) {
    auto verify = [](const Link& link, const char* name) {
        SCOPED_TRACE_CSTRING(name);
        std::string s = link.svg();
        EXPECT_TRUE(wellFormed(s));
        // One closed path per traversal of a component through crossings,
        // one round circle per zero-crossing unknot, and one patch per
        // over-crossing.
        size_t unknots = 0;
        for (size_t i = 0; i < link.countComponents(); ++i)
            if (! link.component(i))
                ++unknots;
        EXPECT_EQ(count(s, "stroke-linejoin"),
            link.countComponents() - unknots);
        EXPECT_EQ(count(s, "<circle"), unknots);
        EXPECT_EQ(count(s, "stroke-linecap"), link.size());
    };

    verify(ExampleLink::unknot(), "Unknot");
    verify(ExampleLink::trefoil(), "Trefoil");
    verify(ExampleLink::figureEight(), "Figure eight");
    verify(ExampleLink::whitehead(), "Whitehead");
    verify(ExampleLink::borromean(), "Borromean");
    verify(ExampleLink::conway(), "Conway");
    verify(ExampleLink::gst(), "GST");
    {
        Link l = ExampleLink::trefoil();
        l.composeWith(ExampleLink::figureEight());
        verify(l, "Trefoil # figure eight");
    }
    {
        Link l = ExampleLink::figureEight();
        l.r1(l.crossing(0)->upper(), 0, 1);
        l.r1(l.crossing(2)->upper(), 1, -1);
        verify(l, "Figure eight with kinks");
    }
    {
        Link l = ExampleLink::unknot();
        l.r1(l.component(0), 0, 1);
        l.r1(l.crossing(0)->upper(), 1, 1);
        verify(l, "Unknot with two kinks");
    }
    {
        Link l = ExampleLink::trefoil();
        l.insertLink(ExampleLink::figureEight());
        l.insertLink(ExampleLink::unknot());
        verify(l, "Split link");
    }

    EXPECT_THROW({ ExampleLink::virtualTrefoil().svg(); }, FailedPrecondition);
}
