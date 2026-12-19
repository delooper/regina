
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

/*! \file utilities/svgdraw.h
 *  \brief Internal: small helpers for writing SVG drawings.
 *
 *  This header is internal to Regina's engine; it is not installed.
 */

#ifndef __REGINA_SVGDRAW_H
#ifndef __DOXYGEN
#define __REGINA_SVGDRAW_H
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

namespace regina::detail::svg {

using Pt = std::array<double, 2>;
using Cubic = std::array<Pt, 4>;

inline Pt lerp(const Pt& a, const Pt& b, double t) {
    return { a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1]) };
}

inline double dist(const Pt& a, const Pt& b) {
    return std::hypot(a[0] - b[0], a[1] - b[1]);
}

/**
 * Maps world coordinates to SVG pixels, with y pointing upwards in the
 * world and downwards in the SVG.
 */
class Canvas {
    public:
        double x0 { 0 }, y1 { 0 }, s { 1 }, m { 30 };
        double width { 600 }, height { 600 };
        std::ostringstream body;

        /** Fits the given world points into a size x size square. */
        void fit(const std::vector<Pt>& pts, double size, double margin = 30) {
            double xmin = std::numeric_limits<double>::max(), xmax = -xmin;
            double ymin = xmin, ymax = -xmin;
            for (const auto& p : pts) {
                xmin = std::min(xmin, p[0]); xmax = std::max(xmax, p[0]);
                ymin = std::min(ymin, p[1]); ymax = std::max(ymax, p[1]);
            }
            if (pts.empty()) { xmin = ymin = -1; xmax = ymax = 1; }
            double span = std::max({ xmax - xmin, ymax - ymin, 1e-12 });
            m = margin;
            s = (size - 2 * margin) / span;
            // Centre the drawing in the square.
            x0 = xmin - ((span - (xmax - xmin)) / 2);
            y1 = ymax + ((span - (ymax - ymin)) / 2);
            width = height = size;
        }

        /** Zooms everything (scale, margin and page size) by the factor z. */
        void zoom(double z) {
            s *= z; m *= z; width *= z; height *= z;
        }

        Pt p(const Pt& z) const {
            return { m + (z[0] - x0) * s, m + (y1 - z[1]) * s };
        }

        std::string fmt(const Pt& z) const {
            Pt q = p(z);
            char buf[64];
            std::snprintf(buf, sizeof(buf), "%.2f,%.2f", q[0], q[1]);
            return buf;
        }

        std::string svg() const {
            std::ostringstream out;
            out << "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\""
                << num(width) << "\" height=\"" << num(height)
                << "\" viewBox=\"0 0 " << num(width) << ' ' << num(height)
                << "\">\n<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n"
                << body.str() << "</svg>\n";
            return out.str();
        }

        static std::string num(double x) {
            char buf[32];
            std::snprintf(buf, sizeof(buf), "%.2f", x);
            return buf;
        }
};

/** Path data for one cubic, optionally starting with a move. */
inline std::string cubicPath(const Canvas& cv, const Cubic& c, bool move) {
    std::string ans;
    if (move)
        ans = "M" + cv.fmt(c[0]) + " ";
    return ans + "C" + cv.fmt(c[1]) + " " + cv.fmt(c[2]) + " " + cv.fmt(c[3]);
}

/** Closed centripetal Catmull-Rom spline through the points, as cubics. */
inline std::vector<Cubic> catmullRom(const std::vector<Pt>& pts,
        double alpha = 0.5) {
    size_t m = pts.size();
    std::vector<Cubic> segs;
    segs.reserve(m);
    for (size_t i = 0; i < m; ++i) {
        const Pt& p0 = pts[(i + m - 1) % m];
        const Pt& p1 = pts[i];
        const Pt& p2 = pts[(i + 1) % m];
        const Pt& p3 = pts[(i + 2) % m];
        double d1 = std::pow(std::max(dist(p1, p0), 1e-12), alpha);
        double d2 = std::pow(std::max(dist(p2, p1), 1e-12), alpha);
        double d3 = std::pow(std::max(dist(p3, p2), 1e-12), alpha);
        Pt b1, b2;
        for (int k = 0; k < 2; ++k) {
            b1[k] = (d1 * d1 * p2[k] - d2 * d2 * p0[k] +
                (2 * d1 * d1 + 3 * d1 * d2 + d2 * d2) * p1[k]) /
                (3 * d1 * (d1 + d2));
            b2[k] = (d3 * d3 * p1[k] - d2 * d2 * p3[k] +
                (2 * d3 * d3 + 3 * d3 * d2 + d2 * d2) * p2[k]) /
                (3 * d3 * (d3 + d2));
        }
        segs.push_back({ p1, b1, b2, p2 });
    }
    return segs;
}

inline Pt cubicAt(const Cubic& c, double t) {
    double u = 1 - t;
    double a = u * u * u, b = 3 * u * u * t, d = 3 * u * t * t, e = t * t * t;
    return { a * c[0][0] + b * c[1][0] + d * c[2][0] + e * c[3][0],
             a * c[0][1] + b * c[1][1] + d * c[2][1] + e * c[3][1] };
}

inline std::vector<Pt> sampleCubic(const Cubic& c, int n = 16) {
    std::vector<Pt> ans;
    for (int i = 0; i <= n; ++i)
        ans.push_back(cubicAt(c, double(i) / n));
    return ans;
}

/** Distance from a point to a polyline. */
inline double polyDist(const Pt& p, const std::vector<Pt>& poly) {
    double best = std::numeric_limits<double>::max();
    if (poly.size() == 1)
        return dist(p, poly[0]);
    for (size_t i = 0; i + 1 < poly.size(); ++i) {
        const Pt& a = poly[i];
        const Pt& b = poly[i + 1];
        double vx = b[0] - a[0], vy = b[1] - a[1];
        double l2 = vx * vx + vy * vy;
        double t = (l2 > 0 ?
            ((p[0] - a[0]) * vx + (p[1] - a[1]) * vy) / l2 : 0);
        t = std::max(0.0, std::min(1.0, t));
        best = std::min(best, std::hypot(a[0] + t * vx - p[0],
            a[1] + t * vy - p[1]));
    }
    return best;
}

/** Escapes text for use inside an SVG element. */
inline std::string escape(const std::string& s) {
    std::string ans;
    for (char c : s) {
        switch (c) {
            case '&': ans += "&amp;"; break;
            case '<': ans += "&lt;"; break;
            case '>': ans += "&gt;"; break;
            case '"': ans += "&quot;"; break;
            default: ans += c;
        }
    }
    return ans;
}

/**
 * A curve in a drawing of a graph, as used by fitDots().
 */
struct Curve {
    size_t a, b;               /**< The vertices at its ends. */
    std::vector<Pt> poly;      /**< Sample points along it. */
};

/**
 * Sizes for vertex dots and labels, from fitDots().
 */
struct DotSizes {
    double dot;          /**< Dot radius in pixels. */
    double vertexFont;   /**< Font size for labels inside dots. */
    double otherFont;    /**< Font size for edge and face labels. */
};

/**
 * Chooses the size of the vertex dots so that any two dots are at least one
 * dot diameter apart, and no dot comes within one dot radius of a curve that
 * does not end at it.  Labels are fitted inside the dots; if they would be
 * too small to read, the whole canvas is zoomed (by at most maxZoom).
 */
inline DotSizes fitDots(Canvas& cv, const std::vector<Pt>& vpos,
        const std::vector<Curve>& curves, const std::vector<std::string>& labels,
        double maxPx = 12, double minFont = 6.5, double maxZoom = 8) {
    double rho = std::numeric_limits<double>::max();
    for (size_t i = 0; i < vpos.size(); ++i)
        for (size_t j = i + 1; j < vpos.size(); ++j)
            rho = std::min(rho, dist(vpos[i], vpos[j]) / 4);
    for (const auto& c : curves)
        for (size_t v = 0; v < vpos.size(); ++v)
            if (v != c.a && v != c.b)
                rho = std::min(rho, polyDist(vpos[v], c.poly) / 2);
    double rhoPx = std::min(rho * cv.s, maxPx);
    size_t len = 1;
    for (const auto& l : labels)
        len = std::max(len, l.size());
    double font = std::min(1.25 * rhoPx, 1.7 * rhoPx / (0.6 * len));
    if (font < minFont) {
        double z = std::min(minFont / std::max(font, 1e-9), maxZoom);
        cv.zoom(z);
        rhoPx *= z;
        font *= z;
    }
    return { rhoPx, font, std::max(minFont, std::min(10.0, font)) };
}

} // namespace regina::detail::svg

#endif
