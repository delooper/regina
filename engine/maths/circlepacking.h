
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

/*! \file maths/circlepacking.h
 *  \brief Internal: Euclidean circle packings of triangulated discs, used
 *  for drawing link diagrams and 2-dimensional triangulations.
 *
 *  This header is internal to Regina's engine; it is not installed.
 */

#ifndef __REGINA_CIRCLEPACKING_H
#ifndef __DOXYGEN
#define __REGINA_CIRCLEPACKING_H
#endif

#include <array>
#include <cstddef>
#include <vector>
#include "regina-core.h"

namespace regina::detail {

/**
 * The result of packDisc().
 *
 * \nopython
 */
struct DiscPacking {
    std::vector<double> radius;
        /**< The radius of each circle; 0 for unused vertices. */
    std::vector<std::array<double, 2>> centre;
        /**< The centre of each circle. */
    size_t iterations { 0 };
        /**< The number of iterations used. */
    double error { 0 };
        /**< The largest angle-sum error at the end, in radians. */
};

/**
 * Computes a Euclidean circle packing for a triangulated disc, following
 * Collins and Stephenson's uniform neighbour model.
 *
 * Each interior vertex receives angle sum 2π.  Each boundary vertex receives
 * angle sum π - 2π/k, where k is the number of boundary vertices; the
 * boundary centres therefore form a convex polygon that is close to a
 * regular k-gon.
 *
 * The triangles must form a simplicial disc (no two triangles share more
 * than one edge, no edge is a loop), and must all be listed anticlockwise
 * (that is, consistently oriented).  The packing is then laid out in the
 * plane by walking across triangles, which places every triangle
 * anticlockwise.
 *
 * \nopython
 *
 * \param nVertices the number of vertices; vertices are 0..nVertices-1.
 * Vertices that appear in no triangle are given radius 0 and centre (0,0).
 * \param tris the triangles, each listed anticlockwise.
 * \param boundary the boundary vertices, in any order.
 * \param tol the angle-sum tolerance at which to stop.
 * \param maxIter the largest number of iterations to run.
 * \return the packing.
 */
DiscPacking packDisc(size_t nVertices,
    const std::vector<std::array<size_t, 3>>& tris,
    const std::vector<size_t>& boundary,
    double tol = 1e-9, size_t maxIter = 200000);

} // namespace regina::detail

#endif
