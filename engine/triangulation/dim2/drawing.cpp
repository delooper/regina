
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

#include <algorithm>
#include <cmath>
#include <deque>
#include <map>
#include <set>
#include "maths/circlepacking.h"
#include "triangulation/dim2.h"
#include "utilities/svgdraw.h"

namespace regina {

namespace {
    using detail::svg::Pt;
    using detail::svg::Cubic;
    using Tri = std::array<size_t, 3>;

    /**
     * The complex that we pack, built from a 2-dimensional triangulation.
     */
    struct Complex {
        size_t n { 0 };                 // number of vertices
        std::vector<Tri> tris;          // anticlockwise
        std::vector<size_t> boundary;   // boundary of the packed disc
        std::vector<long> centre;       // cone vertex for each triangle, or -1

        // Adds the cone over the anticlockwise walk w (with a collar first
        // if w repeats a vertex, so that the result stays simplicial).
        // Returns the cone vertex.
        size_t cone(std::vector<size_t> w) {
            collar(w);
            size_t z = n++;
            for (size_t i = 0; i < w.size(); ++i)
                tris.push_back({ w[i], w[(i + 1) % w.size()], z });
            return z;
        }

        // If w repeats a vertex, adds a collar and replaces w by the inner
        // ring of the collar.
        void collar(std::vector<size_t>& w) {
            std::set<size_t> distinct(w.begin(), w.end());
            if (distinct.size() == w.size())
                return;
            size_t k = w.size();
            std::vector<size_t> u(k);
            for (size_t i = 0; i < k; ++i)
                u[i] = n++;
            for (size_t i = 0; i < k; ++i) {
                size_t j = (i + 1) % k;
                tris.push_back({ w[i], w[j], u[j] });
                tris.push_back({ w[i], u[j], u[i] });
            }
            w = u;
        }
    };

    bool isSimplicial(const Triangulation<2>& tri) {
        std::set<std::pair<size_t, size_t>> edges;
        for (auto e : tri.edges()) {
            size_t a = e->vertex(0)->index(), b = e->vertex(1)->index();
            if (a == b)
                return false;
            if (! edges.insert({ std::min(a, b), std::max(a, b) }).second)
                return false;
        }
        std::set<std::array<size_t, 3>> faces;
        for (auto t : tri.triangles()) {
            std::array<size_t, 3> f { t->vertex(0)->index(),
                t->vertex(1)->index(), t->vertex(2)->index() };
            std::sort(f.begin(), f.end());
            if (f[0] == f[1] || f[1] == f[2])
                return false;
            if (! faces.insert(f).second)
                return false;
        }
        return true;
    }

    /**
     * For each triangle, its three vertex numbers (0,1,2) in anticlockwise
     * order for a fixed orientation of the (orientable, connected)
     * triangulation.  We do not reorient the triangulation itself, so that
     * all labels refer to the original numbering.
     */
    std::vector<std::array<int, 3>> orientation(const Triangulation<2>& tri) {
        std::vector<int> sgn(tri.size(), 0);
        sgn[0] = 1;
        std::deque<size_t> queue { 0 };
        while (! queue.empty()) {
            size_t t = queue.front();
            queue.pop_front();
            const Triangle<2>* s = tri.triangle(t);
            for (int i = 0; i < 3; ++i) {
                const Triangle<2>* adj = s->adjacentTriangle(i);
                if (! adj || sgn[adj->index()])
                    continue;
                // Odd gluings preserve orientation.
                sgn[adj->index()] = sgn[t] * (- s->adjacentGluing(i).sign());
                queue.push_back(adj->index());
            }
        }
        std::vector<std::array<int, 3>> ans(tri.size());
        for (size_t t = 0; t < tri.size(); ++t)
            ans[t] = (sgn[t] > 0 ? std::array<int, 3>{ 0, 1, 2 } :
                std::array<int, 3>{ 0, 2, 1 });
        return ans;
    }

    /**
     * Builds the complex to pack.
     *
     * straight: pack the triangulation itself (it must be simplicial).
     * Otherwise: vertex v -> v, edge e -> points V+2e (near e's vertex 0) and
     * V+2e+1 (near e's vertex 1), and each triangle is coned off.
     *
     * outer: for a sphere, the triangle that goes to infinity.
     */
    Complex build(const Triangulation<2>& tri,
            const std::vector<std::array<int, 3>>& ccw, bool straight,
            bool sphere, size_t outer) {
        Complex c;
        size_t V = tri.countVertices();
        c.centre.assign(tri.size(), -1);
        if (straight) {
            c.n = V;
            for (auto t : tri.triangles()) {
                const auto& o = ccw[t->index()];
                Tri f { t->vertex(o[0])->index(), t->vertex(o[1])->index(),
                    t->vertex(o[2])->index() };
                if (sphere && t->index() == outer)
                    c.boundary.assign(f.begin(), f.end());
                else
                    c.tris.push_back(f);
            }
            if (! sphere)
                for (auto v : tri.vertices())
                    if (v->isBoundary())
                        c.boundary.push_back(v->index());
            return c;
        }

        c.n = V + 2 * tri.countEdges();
        for (auto t : tri.triangles()) {
            const auto& o = ccw[t->index()];
            std::vector<size_t> w;
            for (int k = 0; k < 3; ++k) {
                int a = o[k], b = o[(k + 1) % 3];
                int opp = 3 - a - b;
                const Edge<2>* e = t->edge(opp);
                int ja = (t->edgeMapping(opp)[0] == a ? 0 : 1);
                w.push_back(t->vertex(a)->index());
                w.push_back(V + 2 * e->index() + ja);
                w.push_back(V + 2 * e->index() + (1 - ja));
            }
            if (sphere && t->index() == outer) {
                c.collar(w);
                c.boundary = w;
            } else
                c.centre[t->index()] = c.cone(w);
        }
        if (! sphere) {
            for (auto v : tri.vertices())
                if (v->isBoundary())
                    c.boundary.push_back(v->index());
            for (auto e : tri.edges())
                if (e->isBoundary()) {
                    c.boundary.push_back(V + 2 * e->index());
                    c.boundary.push_back(V + 2 * e->index() + 1);
                }
        }
        return c;
    }

    /**
     * Radial map |z| -> |z|^a about the median of the points: a
     * homeomorphism of the plane that spreads out nested rings.
     */
    void fisheye(std::vector<Pt>& pts, const std::vector<bool>& use, double a) {
        std::vector<double> xs, ys;
        for (size_t i = 0; i < pts.size(); ++i)
            if (use[i]) {
                xs.push_back(pts[i][0]);
                ys.push_back(pts[i][1]);
            }
        if (xs.empty())
            return;
        std::nth_element(xs.begin(), xs.begin() + xs.size() / 2, xs.end());
        std::nth_element(ys.begin(), ys.begin() + ys.size() / 2, ys.end());
        Pt c { xs[xs.size() / 2], ys[ys.size() / 2] };
        double rmax = 0;
        for (size_t i = 0; i < pts.size(); ++i)
            if (use[i])
                rmax = std::max(rmax, detail::svg::dist(pts[i], c));
        if (rmax <= 0)
            return;
        for (auto& p : pts) {
            double d = detail::svg::dist(p, c);
            if (d <= 0)
                continue;
            double k = std::pow(d / rmax, a - 1);
            p = { c[0] + (p[0] - c[0]) * k, c[1] + (p[1] - c[1]) * k };
        }
    }

    // Do two segments cross at a point interior to both?
    bool segmentsCross(const Pt& a, const Pt& b, const Pt& c, const Pt& d) {
        auto orient = [](const Pt& p, const Pt& q, const Pt& r) {
            return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0]);
        };
        double d1 = orient(c, d, a), d2 = orient(c, d, b);
        double d3 = orient(a, b, c), d4 = orient(a, b, d);
        return ((d1 > 0 && d2 < 0) || (d1 < 0 && d2 > 0)) &&
            ((d3 > 0 && d4 < 0) || (d3 < 0 && d4 > 0));
    }

    /**
     * Do any two of the given polylines cross?  Polylines that share an
     * endpoint vertex are allowed to touch there.  Returns true (meaning
     * "assume they might") if there are too many segments to check.
     */
    bool anyCrossing(const std::vector<detail::svg::Curve>& curves) {
        size_t total = 0;
        for (const auto& c : curves)
            total += c.poly.size();
        if (total > 6000)
            return true;
        for (size_t i = 0; i < curves.size(); ++i)
            for (size_t j = i + 1; j < curves.size(); ++j) {
                const auto& p = curves[i].poly;
                const auto& q = curves[j].poly;
                for (size_t x = 0; x + 1 < p.size(); ++x)
                    for (size_t y = 0; y + 1 < q.size(); ++y)
                        if (segmentsCross(p[x], p[x + 1], q[y], q[y + 1]))
                            return true;
            }
        return false;
    }

    void text(detail::svg::Canvas& cv, const Pt& at, const std::string& s,
            double font, const char* colour, bool halo,
            const char* extra = "") {
        Pt q = cv.p(at);
        std::string x = detail::svg::Canvas::num(q[0]);
        std::string y = detail::svg::Canvas::num(q[1] + 0.35 * font);
        std::string f = detail::svg::Canvas::num(font);
        std::string esc = detail::svg::escape(s);
        if (halo)
            cv.body << "<text x=\"" << x << "\" y=\"" << y
                << "\" font-size=\"" << f << "\" text-anchor=\"middle\" "
                "fill=\"white\" stroke=\"white\" stroke-width=\"3\""
                << extra << ">" << esc << "</text>\n";
        cv.body << "<text x=\"" << x << "\" y=\"" << y << "\" font-size=\""
            << f << "\" text-anchor=\"middle\" fill=\"" << colour << "\""
            << extra << ">" << esc << "</text>\n";
    }
} // anonymous namespace

std::optional<std::string> detail::drawTriangulation2(
        const Triangulation<2>& tri, double size, const Tri2Labels* labels,
        const std::string& title) {
    if (tri.isEmpty() || ! tri.isConnected())
        return std::nullopt;
    bool sphere = tri.isSphere();
    if (! sphere && ! tri.isBall())
        return std::nullopt;

    auto ccw = orientation(tri);
    bool straight = isSimplicial(tri);
    size_t V = tri.countVertices();

    // Choose the outer triangle (spheres only).
    size_t outer = 0;
    Complex best;
    DiscPacking bestPack;
    if (sphere) {
        std::vector<size_t> cand(tri.size());
        for (size_t i = 0; i < cand.size(); ++i)
            cand[i] = i;
        auto weight = [&](size_t t) {
            size_t w = 0;
            for (int i = 0; i < 3; ++i)
                w += tri.triangle(t)->vertex(i)->degree();
            return w;
        };
        std::stable_sort(cand.begin(), cand.end(),
            [&](size_t a, size_t b) { return weight(a) > weight(b); });
        cand.resize(std::min<size_t>(cand.size(), straight ? 12 : 4));
        double bestScore = -1;
        for (size_t t : cand) {
            Complex c = build(tri, ccw, straight, true, t);
            DiscPacking p = packDisc(c.n, c.tris, c.boundary);
            double xmin = 1e300, xmax = -1e300, ymin = 1e300, ymax = -1e300;
            for (size_t v = 0; v < c.n; ++v) {
                xmin = std::min(xmin, p.centre[v][0]);
                xmax = std::max(xmax, p.centre[v][0]);
                ymin = std::min(ymin, p.centre[v][1]);
                ymax = std::max(ymax, p.centre[v][1]);
            }
            double ext = std::max(xmax - xmin, ymax - ymin);
            double rmin = 1e300;
            for (size_t v = 0; v < V; ++v)
                rmin = std::min(rmin, p.radius[v]);
            double score = rmin / ext;
            if (score > bestScore) {
                bestScore = score;
                outer = t;
                best = std::move(c);
                bestPack = std::move(p);
            }
        }
    } else {
        best = build(tri, ccw, straight, false, 0);
        bestPack = packDisc(best.n, best.tris, best.boundary);
    }

    // The curves for each edge, for a given set of positions.
    std::vector<detail::svg::Curve> curves;
    std::vector<Cubic> cubics;
    auto makeCurves = [&](const std::vector<Pt>& pts) {
        curves.clear();
        cubics.clear();
        for (auto e : tri.edges()) {
            size_t a = e->vertex(0)->index(), b = e->vertex(1)->index();
            Cubic c;
            if (straight)
                c = { pts[a], detail::svg::lerp(pts[a], pts[b], 1.0 / 3),
                    detail::svg::lerp(pts[a], pts[b], 2.0 / 3), pts[b] };
            else
                c = { pts[a], pts[V + 2 * e->index()],
                    pts[V + 2 * e->index() + 1], pts[b] };
            cubics.push_back(c);
            curves.push_back({ a, b, straight ?
                std::vector<Pt>{ pts[a], pts[b] } :
                detail::svg::sampleCubic(c) });
        }
    };

    // The fisheye map spreads out nested rings.  It is a homeomorphism of
    // the plane, but we only move vertices and control points, so straight
    // or Bezier edges could in principle cross afterwards: check, and keep
    // the unmapped picture if they do (or if the picture is too large to
    // check).
    std::vector<Pt> pts(bestPack.centre.begin(), bestPack.centre.end());
    {
        std::vector<Pt> fish = pts;
        fisheye(fish, std::vector<bool>(fish.size(), true), 0.45);
        makeCurves(fish);
        if (anyCrossing(curves))
            makeCurves(pts);
        else
            pts = std::move(fish);
    }
    std::vector<Pt> all;
    for (const auto& c : curves)
        all.insert(all.end(), c.poly.begin(), c.poly.end());
    std::vector<Pt> vpos(pts.begin(), pts.begin() + V);
    all.insert(all.end(), vpos.begin(), vpos.end());

    detail::svg::Canvas cv;
    cv.fit(all, size);
    std::vector<std::string> vlab(V);
    for (size_t v = 0; v < V; ++v)
        vlab[v] = (labels ? labels->vertex(v) : std::string());
    auto dots = detail::svg::fitDots(cv, vpos, curves, vlab);

    for (auto e : tri.edges()) {
        const Cubic& c = cubics[e->index()];
        cv.body << "<path d=\"" << (straight ?
                "M" + cv.fmt(c[0]) + " L" + cv.fmt(c[3]) :
                detail::svg::cubicPath(cv, c, true))
            << "\" fill=\"none\" stroke=\"#333\" stroke-width=\""
            << (e->isBoundary() ? "2.4" : "1.4") << "\"/>\n";
    }
    if (labels) {
        for (auto e : tri.edges())
            text(cv, detail::svg::cubicAt(cubics[e->index()], 0.5),
                labels->edge(e->index()), dots.otherFont - 1, "#b03a2e",
                true);
        for (auto t : tri.triangles()) {
            if (sphere && t->index() == outer)
                continue;
            Pt at;
            if (straight) {
                at = { 0, 0 };
                for (int i = 0; i < 3; ++i) {
                    at[0] += pts[t->vertex(i)->index()][0] / 3;
                    at[1] += pts[t->vertex(i)->index()][1] / 3;
                }
            } else
                at = pts[best.centre[t->index()]];
            text(cv, at, labels->triangle(t->index()), dots.otherFont,
                "#1e8449", false, " font-style=\"italic\"");
        }
    }
    for (size_t v = 0; v < V; ++v) {
        Pt q = cv.p(vpos[v]);
        cv.body << "<circle cx=\"" << detail::svg::Canvas::num(q[0])
            << "\" cy=\"" << detail::svg::Canvas::num(q[1]) << "\" r=\""
            << detail::svg::Canvas::num(dots.dot)
            << "\" fill=\"#1f5fbf\"/>\n";
        if (labels)
            text(cv, vpos[v], vlab[v], dots.vertexFont, "white", false);
    }
    if (sphere && labels)
        cv.body << "<text x=\"8\" y=\"" << detail::svg::Canvas::num(
                cv.height - 8) << "\" font-size=\"11\" fill=\"#1e8449\" "
            "font-style=\"italic\">outer face: triangle "
            << detail::svg::escape(labels->triangle(outer)) << "</text>\n";
    if (! title.empty())
        cv.body << "<text x=\"8\" y=\"16\" font-size=\"12\" fill=\"#333\">"
            << detail::svg::escape(title) << "</text>\n";
    return cv.svg();
}

std::optional<std::string> Triangulation<2>::svg(double size, bool labels)
        const {
    if (! labels)
        return detail::drawTriangulation2(*this, size, nullptr, {});
    auto str = [](size_t i) { return std::to_string(i); };
    detail::Tri2Labels l { str, str, str };
    return detail::drawTriangulation2(*this, size, &l, {});
}

} // namespace regina
