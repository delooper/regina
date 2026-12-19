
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
#include <map>
#include <set>
#include "link/link.h"
#include "maths/circlepacking.h"
#include "utilities/svgdraw.h"

namespace regina {

namespace {
    using detail::svg::Pt;
    using detail::svg::Cubic;
    using Tri = std::array<size_t, 3>;
    using Split = std::map<std::pair<size_t, size_t>, size_t>;

    constexpr const char* palette[] = {
        "#1f5fbf", "#c0392b", "#1e8449", "#8e44ad", "#d35400", "#117a8b" };

    std::pair<size_t, size_t> key(size_t a, size_t b) {
        return { std::min(a, b), std::max(a, b) };
    }

    struct Complex {
        size_t n { 0 };
        std::vector<Tri> tris;
        std::vector<size_t> boundary;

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

        size_t cone(std::vector<size_t> w) {
            collar(w);
            size_t z = n++;
            for (size_t i = 0; i < w.size(); ++i)
                tris.push_back({ w[i], w[(i + 1) % w.size()], z });
            return z;
        }

        /**
         * Barycentric subdivision of the triangles in S.  Shared edges get
         * one midpoint; triangles outside S with a split edge are cut in
         * two.  New midpoints are recorded in split.  Returns the new small
         * triangles.
         */
        std::vector<Tri> subdivide(const std::vector<Tri>& S, Split& split) {
            std::set<Tri> inS(S.begin(), S.end());
            Split mids;
            for (const Tri& t : S)
                for (int i = 0; i < 3; ++i) {
                    auto k = key(t[i], t[(i + 1) % 3]);
                    if (! mids.count(k)) {
                        mids[k] = n;
                        split[k] = n;
                        ++n;
                    }
                }
            std::vector<Tri> keep, fresh;
            for (const Tri& t : tris) {
                if (inS.count(t)) {
                    size_t g = n++;
                    for (int i = 0; i < 3; ++i) {
                        size_t x = t[i], y = t[(i + 1) % 3];
                        size_t m = mids[key(x, y)];
                        fresh.push_back({ x, m, g });
                        fresh.push_back({ m, y, g });
                    }
                } else {
                    int which = -1;
                    for (int i = 0; i < 3; ++i)
                        if (mids.count(key(t[i], t[(i + 1) % 3])))
                            which = i;
                    if (which < 0) {
                        keep.push_back(t);
                        continue;
                    }
                    // Only one edge of t can be split here, since S is a
                    // triangle or the six pieces of one triangle.
                    size_t x = t[which], y = t[(which + 1) % 3],
                        z = t[(which + 2) % 3];
                    size_t m = mids[key(x, y)];
                    keep.push_back({ x, m, z });
                    keep.push_back({ m, y, z });
                }
            }
            keep.insert(keep.end(), fresh.begin(), fresh.end());
            tris = std::move(keep);
            return fresh;
        }
    };

    void expandInto(size_t x, size_t y, const Split& split,
            std::vector<size_t>& out) {
        auto it = split.find(key(x, y));
        if (it == split.end())
            out.push_back(y);
        else {
            expandInto(x, it->second, split, out);
            expandInto(it->second, y, split, out);
        }
    }

    std::vector<size_t> expand(const std::vector<size_t>& seq,
            const Split& split) {
        std::vector<size_t> out { seq.front() };
        for (size_t i = 0; i + 1 < seq.size(); ++i)
            expandInto(seq[i], seq[i + 1], split, out);
        return out;
    }

    /**
     * One connected piece of the diagram, drawn into its own canvas.
     *
     * Darts: 4*n + k is arc k leaving crossing n (in ModelLinkGraph's
     * numbering, so odd k are on the upper strand).  partner[d] is the dart
     * at the other end of the same arc.
     */
    detail::svg::Canvas drawPiece(const std::vector<size_t>& nodes,
            const std::vector<size_t>& partner,
            const std::vector<int>& colourOf, size_t nCrossings,
            double size) {
        std::map<size_t, size_t> local;
        for (size_t i = 0; i < nodes.size(); ++i)
            local[nodes[i]] = i;
        std::vector<size_t> darts;
        for (size_t n : nodes)
            for (int k = 0; k < 4; ++k)
                darts.push_back(4 * n + k);

        // Faces: anticlockwise, face on the left; the dart after arriving
        // at arc e of a crossing is arc e+1 of that crossing.
        std::vector<std::vector<size_t>> faces;
        std::set<size_t> seen;
        for (size_t d : darts) {
            if (seen.count(d))
                continue;
            std::vector<size_t> f;
            size_t x = d;
            do {
                f.push_back(x);
                seen.insert(x);
                size_t e = partner[x];
                x = 4 * (e / 4) + (e % 4 + 1) % 4;
            } while (x != d);
            faces.push_back(std::move(f));
        }

        // Vertices: crossings, then two points along each arc.
        size_t nv = nodes.size();
        std::map<size_t, std::array<size_t, 2>> arcpts;
        for (size_t d : darts) {
            if (arcpts.count(d))
                continue;
            arcpts[d] = { nv, nv + 1 };
            arcpts[partner[d]] = { nv + 1, nv };
            nv += 2;
        }
        auto nodeId = [&](size_t d) { return local[d / 4]; };
        std::vector<std::vector<size_t>> walks;
        for (const auto& f : faces) {
            std::vector<size_t> w;
            for (size_t d : f) {
                w.push_back(nodeId(d));
                w.push_back(arcpts[d][0]);
                w.push_back(arcpts[d][1]);
            }
            walks.push_back(std::move(w));
        }

        // Candidate outer faces: the longest non-monogon faces.
        std::vector<size_t> cand;
        for (size_t i = 0; i < faces.size(); ++i)
            if (faces[i].size() > 1)
                cand.push_back(i);
        std::stable_sort(cand.begin(), cand.end(), [&](size_t a, size_t b) {
            return faces[a].size() > faces[b].size(); });
        if (cand.size() > 3)
            cand.resize(3);

        double bestScore = -1;
        detail::DiscPacking best;
        Split bestSplit;
        for (size_t outer : cand) {
            Complex c;
            c.n = nv;
            std::vector<size_t> centre(faces.size(), 0);
            for (size_t i = 0; i < faces.size(); ++i) {
                if (i == outer) {
                    std::vector<size_t> w = walks[i];
                    c.collar(w);
                    c.boundary = w;
                } else
                    centre[i] = c.cone(walks[i]);
            }
            // Kinks: subdivide the triangle at the crossing inside each
            // loop twice, so that the loop opens up.
            Split split;
            for (size_t i = 0; i < faces.size(); ++i) {
                if (faces[i].size() != 1)
                    continue;
                const auto& w = walks[i];
                std::vector<Tri> S { Tri{ w[0], w[1], centre[i] } };
                for (int level = 0; level < 2; ++level)
                    S = c.subdivide(S, split);
            }
            detail::DiscPacking p = detail::packDisc(c.n, c.tris, c.boundary);

            double xmin = 1e300, xmax = -1e300, ymin = 1e300, ymax = -1e300;
            for (size_t v = 0; v < c.n; ++v) {
                xmin = std::min(xmin, p.centre[v][0]);
                xmax = std::max(xmax, p.centre[v][0]);
                ymin = std::min(ymin, p.centre[v][1]);
                ymax = std::max(ymax, p.centre[v][1]);
            }
            double diam = std::max(xmax - xmin, ymax - ymin);
            double score = 1e300;
            for (size_t d : darts)
                score = std::min(score, detail::svg::dist(
                    p.centre[nodeId(d)], p.centre[arcpts[d][0]]) / diam);
            if (score > bestScore) {
                bestScore = score;
                best = std::move(p);
                bestSplit = std::move(split);
            }
        }
        const auto& P = best.centre;
        const auto& r = best.radius;

        // Trace each strand: crossing, then tangency points of consecutive
        // circles along the arc, then the next crossing (straight through).
        struct Strand {
            std::vector<Pt> pts;
            std::vector<bool> over;
            int colour;
        };
        std::vector<Strand> strands;
        std::set<size_t> used;
        std::vector<Pt> all;
        for (size_t start : darts) {
            if (used.count(start))
                continue;
            Strand s;
            s.colour = colourOf[start];
            size_t d = start;
            do {
                used.insert(d);
                size_t e = partner[d];
                used.insert(e);
                s.pts.push_back(P[nodeId(d)]);
                s.over.push_back(d % 2 == 1);
                std::vector<size_t> seq { nodeId(d), arcpts[d][0],
                    arcpts[d][1], nodeId(e) };
                auto V = expand(seq, bestSplit);
                for (size_t i = 1; i + 2 < V.size(); ++i) {
                    size_t a = V[i], b = V[i + 1];
                    s.pts.push_back(detail::svg::lerp(P[a], P[b],
                        r[a] / (r[a] + r[b])));
                    s.over.push_back(false);
                }
                d = 4 * (e / 4) + (e % 4 + 2) % 4;
            } while (d != start);
            all.insert(all.end(), s.pts.begin(), s.pts.end());
            strands.push_back(std::move(s));
        }

        detail::svg::Canvas cv;
        cv.fit(all, size);
        double width = std::max(1.5, std::min(5.0,
            120.0 / std::sqrt(double(std::max<size_t>(nCrossings, 1))) / 6))
            * size / 600;
        double gap = 3.2 * width;
        std::ostringstream patches;
        for (const auto& s : strands) {
            auto segs = detail::svg::catmullRom(s.pts);
            const char* col = palette[s.colour % 6];
            cv.body << "<path d=\"";
            for (size_t i = 0; i < segs.size(); ++i)
                cv.body << (i ? " " : "") <<
                    detail::svg::cubicPath(cv, segs[i], i == 0);
            cv.body << " Z\" fill=\"none\" stroke=\"" << col
                << "\" stroke-width=\"" << detail::svg::Canvas::num(width)
                << "\" stroke-linejoin=\"round\"/>\n";
            size_t m = segs.size();
            for (size_t i = 0; i < m; ++i)
                if (s.over[i]) {
                    std::string dd = detail::svg::cubicPath(cv,
                        segs[(i + m - 1) % m], true) + " " +
                        detail::svg::cubicPath(cv, segs[i], false);
                    patches << "<path d=\"" << dd << "\" fill=\"none\" "
                        "stroke=\"white\" stroke-width=\""
                        << detail::svg::Canvas::num(gap) << "\"/>\n"
                        << "<path d=\"" << dd << "\" fill=\"none\" stroke=\""
                        << col << "\" stroke-width=\""
                        << detail::svg::Canvas::num(width)
                        << "\" stroke-linecap=\"round\"/>\n";
                }
        }
        cv.body << patches.str();
        return cv;
    }
} // anonymous namespace

std::string Link::svg(double size) const {
    if (! isClassical())
        throw FailedPrecondition("Link::svg() requires a classical "
            "(not virtual) link diagram");

    size_t N = crossings_.size();
    std::vector<detail::svg::Canvas> parts;

    // Colours by link component, for each dart.
    std::vector<int> colourOf(4 * N, 0);
    size_t nUnknots = 0;
    for (size_t i = 0; i < components_.size(); ++i) {
        StrandRef s = components_[i];
        if (! s) {
            ++nUnknots;
            continue;
        }
        StrandRef it = s;
        do {
            // Leaving crossing it.crossing() along strand it.strand():
            // ModelLinkGraph arc 0 is the outgoing lower strand, and the
            // outgoing upper strand is arc 1 or 3.  We colour all four arcs
            // of each strand visit, which covers both conventions.
            size_t c = it.crossing()->index();
            if (it.strand() == 0) {
                colourOf[4 * c + 0] = colourOf[4 * c + 2] = i;
            } else {
                colourOf[4 * c + 1] = colourOf[4 * c + 3] = i;
            }
            ++it;
        } while (it != s);
    }

    if (N > 0) {
        ModelLinkGraph g = graph();
        std::vector<size_t> partner(4 * N);
        for (size_t n = 0; n < N; ++n)
            for (int k = 0; k < 4; ++k) {
                const auto& a = g.node(n)->adj(k);
                partner[4 * n + k] = 4 * a.node()->index() + a.arc();
            }
        // Connected pieces of the diagram.
        std::vector<long> piece(N, -1);
        long nPieces = 0;
        for (size_t n = 0; n < N; ++n) {
            if (piece[n] >= 0)
                continue;
            std::vector<size_t> stack { n };
            piece[n] = nPieces;
            while (! stack.empty()) {
                size_t x = stack.back();
                stack.pop_back();
                for (int k = 0; k < 4; ++k) {
                    size_t y = partner[4 * x + k] / 4;
                    if (piece[y] < 0) {
                        piece[y] = nPieces;
                        stack.push_back(y);
                    }
                }
            }
            ++nPieces;
        }
        for (long p = 0; p < nPieces; ++p) {
            std::vector<size_t> nodes;
            for (size_t n = 0; n < N; ++n)
                if (piece[n] == p)
                    nodes.push_back(n);
            parts.push_back(drawPiece(nodes, partner, colourOf, N, size));
        }
    }

    // Zero-crossing unknots.
    {
        size_t col = 0;
        for (size_t i = 0; i < components_.size(); ++i) {
            if (components_[i])
                continue;
            detail::svg::Canvas cv;
            cv.fit({ { -1, -1 }, { 1, 1 } }, size);
            Pt c = cv.p({ 0, 0 });
            cv.body << "<circle cx=\"" << detail::svg::Canvas::num(c[0])
                << "\" cy=\"" << detail::svg::Canvas::num(c[1])
                << "\" r=\"" << detail::svg::Canvas::num(0.7 * cv.s)
                << "\" fill=\"none\" stroke=\"" << palette[i % 6]
                << "\" stroke-width=\""
                << detail::svg::Canvas::num(5.0 * size / 600) << "\"/>\n";
            parts.push_back(std::move(cv));
            ++col;
        }
    }

    // Assemble the parts side by side.
    double W = 0, H = (parts.empty() ? size : 0);
    for (const auto& p : parts) {
        W += p.width;
        H = std::max(H, p.height);
    }
    if (parts.empty())
        W = size;
    std::ostringstream out;
    out << "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\""
        << detail::svg::Canvas::num(W) << "\" height=\""
        << detail::svg::Canvas::num(H) << "\" viewBox=\"0 0 "
        << detail::svg::Canvas::num(W) << ' ' << detail::svg::Canvas::num(H)
        << "\">\n<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n";
    double x = 0;
    for (const auto& p : parts) {
        out << "<g transform=\"translate(" << detail::svg::Canvas::num(x)
            << ",0)\">\n" << p.body.str() << "</g>\n";
        x += p.width;
    }
    out << "</svg>\n";
    return out.str();
}

} // namespace regina
