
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
#include <deque>
#include <map>
#include "maths/circlepacking.h"

namespace regina::detail {

DiscPacking packDisc(size_t n, const std::vector<std::array<size_t, 3>>& tris,
        const std::vector<size_t>& boundary, double tol, size_t maxIter) {
    DiscPacking ans;
    ans.radius.assign(n, 0.0);
    ans.centre.assign(n, {0.0, 0.0});
    if (tris.empty())
        return ans;

    std::vector<double> deg(n, 0.0);
    std::vector<bool> used(n, false);
    for (const auto& t : tris)
        for (auto v : t) {
            deg[v] += 1;
            used[v] = true;
        }

    std::vector<double> aim(n, 2 * M_PI);
    if (! boundary.empty()) {
        double b = M_PI - 2 * M_PI / boundary.size();
        for (auto v : boundary)
            aim[v] = b;
    }

    std::vector<double>& r = ans.radius;
    for (size_t v = 0; v < n; ++v)
        if (used[v])
            r[v] = 1.0;

    // Uniform neighbour model (Collins & Stephenson), in Jacobi form.
    // The angle at x in the triangle (x,y,z) uses the half-angle formula
    // sin(θ/2) = sqrt(r_y r_z / ((r_x + r_y)(r_x + r_z))), which stays
    // accurate for very small circles.
    std::vector<double> theta(n);
    size_t it = 0;
    double err = 0;
    for (it = 0; it < maxIter; ++it) {
        std::fill(theta.begin(), theta.end(), 0.0);
        for (const auto& t : tris)
            for (int i = 0; i < 3; ++i) {
                size_t x = t[i], y = t[(i + 1) % 3], z = t[(i + 2) % 3];
                double s = std::sqrt(r[y] * r[z] /
                    ((r[x] + r[y]) * (r[x] + r[z])));
                theta[x] += 2 * std::asin(std::min(1.0, s));
            }
        err = 0;
        for (size_t v = 0; v < n; ++v)
            if (used[v])
                err = std::max(err, std::abs(theta[v] - aim[v]));
        if (err < tol)
            break;
        double rmax = 0;
        for (size_t v = 0; v < n; ++v) {
            if (! used[v])
                continue;
            double beta = std::sin(theta[v] / (2 * deg[v]));
            double delta = std::sin(aim[v] / (2 * deg[v]));
            r[v] = beta * r[v] / (1 - beta) * (1 - delta) / delta;
            rmax = std::max(rmax, r[v]);
        }
        for (size_t v = 0; v < n; ++v)
            r[v] /= rmax;
    }
    ans.iterations = it;
    ans.error = err;

    // Layout: walk across triangles.
    std::map<std::pair<size_t, size_t>, size_t> edgeTri;
    for (size_t i = 0; i < tris.size(); ++i)
        for (int j = 0; j < 3; ++j)
            edgeTri[{tris[i][j], tris[i][(j + 1) % 3]}] = i;

    std::vector<bool> placed(n, false), done(tris.size(), false);
    auto& P = ans.centre;
    {
        size_t a = tris[0][0], b = tris[0][1];
        P[a] = {0.0, 0.0};
        P[b] = {r[a] + r[b], 0.0};
        placed[a] = placed[b] = true;
    }
    std::deque<size_t> queue { 0 };
    while (! queue.empty()) {
        size_t i = queue.front();
        queue.pop_front();
        if (done[i])
            continue;
        const auto& t = tris[i];
        int k;
        for (k = 0; k < 3; ++k)
            if (placed[t[k]] && placed[t[(k + 1) % 3]])
                break;
        if (k == 3)
            continue;   // not reachable yet; requeued from a neighbour later
        size_t p = t[k], q = t[(k + 1) % 3], w = t[(k + 2) % 3];
        if (! placed[w]) {
            double dpq = r[p] + r[q], dpw = r[p] + r[w], dqw = r[q] + r[w];
            double c = (dpq * dpq + dpw * dpw - dqw * dqw) / (2 * dpq * dpw);
            double ang = std::acos(std::max(-1.0, std::min(1.0, c)));
            double ux = P[q][0] - P[p][0], uy = P[q][1] - P[p][1];
            double len = std::hypot(ux, uy);
            ux /= len; uy /= len;
            double ca = std::cos(ang), sa = std::sin(ang);
            P[w] = { P[p][0] + dpw * (ux * ca - uy * sa),
                     P[p][1] + dpw * (ux * sa + uy * ca) };
            placed[w] = true;
        }
        done[i] = true;
        for (int j = 0; j < 3; ++j) {
            auto f = edgeTri.find({t[(j + 1) % 3], t[j]});
            if (f != edgeTri.end() && ! done[f->second])
                queue.push_back(f->second);
        }
    }
    return ans;
}

} // namespace regina::detail
