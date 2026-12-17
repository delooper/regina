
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

/*! \file algebra/cellulardata-cubes.h
 *  \brief Internal helpers for working with the cells of the MIX_coord
 *  (cubical) decomposition.  Not part of the public API, and not installed.
 *
 *  The MIX_coord k-cells are the cubes C(tau, rho) for faces tau <= rho of
 *  the triangulation with dim rho - dim tau = k.  They are indexed in
 *  blocks by t = dim tau: within block t, the cell C(tau, rho) has index
 *  (position of rho in nicIx[k+t]) * binomial(k+t+1, t+1) + (the face
 *  number of tau as a t-face of rho, using rho's own vertex numbering).
 *  Ideal cells come after all of the blocks.
 */

#ifndef __REGINA_CELLULARDATA_CUBES_H_DETAIL
#define __REGINA_CELLULARDATA_CUBES_H_DETAIL

#include <algorithm>
#include <array>
#include <bit>
#include <utility>
#include <vector>

#include "triangulation/facenumbering.h"
#include "triangulation/generic.h"

namespace regina::cubes {

/**
 * Calls f(std::integral_constant<int, d>{}) for the given runtime value
 * d in the range 0..max.
 */
template <int max, typename F>
void dispatch(int d, F&& f) {
    [&]<int... ds>(std::integer_sequence<int, ds...>) {
        (void)((ds == d ? (f(std::integral_constant<int, ds>{}), true) : false)
            || ...);
    }(std::make_integer_sequence<int, max + 1>{});
}

/**
 * The permutation of {0,...,N-1} that sends 0,1,... first to the
 * elements of the given bitmask in increasing order, and then to the
 * remaining elements in increasing order.
 */
template <int N>
inline Perm<N> permFromMask(unsigned mask) {
    std::array<int, N> img;
    int pos = 0;
    for (int i = 0; i < N; ++i)
        if (mask & (1u << i))
            img[pos++] = i;
    for (int i = 0; i < N; ++i)
        if (! (mask & (1u << i)))
            img[pos++] = i;
    return Perm<N>(img);
}

/**
 * The sign of the permutation that sorts the given sequence of distinct
 * integers into increasing order.
 */
inline int sortSign(const std::vector<int>& seq) {
    int inv = 0;
    for (size_t i = 0; i < seq.size(); ++i)
        for (size_t j = i + 1; j < seq.size(); ++j)
            if (seq[i] > seq[j])
                ++inv;
    return (inv % 2 ? -1 : 1);
}

inline unsigned long binomial(int n, int k) {
    if (k < 0 || k > n)
        return 0;
    unsigned long ans = 1;
    for (int i = 1; i <= k; ++i)
        ans = ans * (n - k + i) / i;
    return ans;
}

/**
 * A representative of a MIX_coord cell C(tau, rho): a top-dimensional
 * simplex s together with the vertex sets T <= R of tau and rho inside s.
 * The field fs is the sign relating the orientation of the cube given by
 * ordering its coordinates R \ T by the vertex numbering of s, to the
 * canonical orientation (ordering them by the vertex numbering of rho).
 */
template <int n>
struct CubeRep {
    const Simplex<n>* s { nullptr };
    unsigned T { 0 };
    unsigned R { 0 };
    int fs { 0 };
};

template <int n>
class MixCubes {
    private:
        const std::vector<std::vector<unsigned long>>& nicIx_;
        unsigned long blockOff_[n + 1][n + 2];
        unsigned long nonIdealCount_[n + 1];

    public:
        MixCubes(const std::vector<std::vector<unsigned long>>& nicIx) :
                nicIx_(nicIx) {
            for (int k = 0; k <= n; ++k) {
                unsigned long off = 0;
                for (int t = 0; t <= n - k; ++t) {
                    blockOff_[k][t] = off;
                    off += binomial(k + t + 1, t + 1) * nicIx_[k + t].size();
                }
                blockOff_[k][n - k + 1] = off;
                nonIdealCount_[k] = off;
            }
        }

        unsigned long nonIdealCount(int k) const {
            return nonIdealCount_[k];
        }

        /**
         * The index of the first k-cell C(tau, rho) with dim tau == t.
         */
        unsigned long blockOffset(int k, int t) const {
            return blockOff_[k][t];
        }

        /**
         * For a non-ideal MIX k-cell, returns dim tau; for an ideal
         * cell returns -1.
         */
        int tauDim(int k, unsigned long idx) const {
            if (idx >= nonIdealCount_[k])
                return -1;
            int t = 0;
            while (t < n - k && idx >= blockOff_[k][t + 1])
                ++t;
            return t;
        }

        /**
         * Finds the face of s spanned by the vertices in mask: returns its
         * dimension, and sets fidx to its index in the triangulation.
         */
        static int faceOf(const Simplex<n>* s, unsigned mask, size_t& fidx) {
            int d = std::popcount(mask) - 1;
            dispatch<n>(d, [&](auto dc) {
                constexpr int dd = decltype(dc)::value;
                if constexpr (dd == n)
                    fidx = s->index();
                else
                    fidx = s->template face<dd>(FaceNumbering<n, dd>::
                        faceNumber(permFromMask<n + 1>(mask)))->index();
            });
            return d;
        }

        /**
         * Finds the MIX_coord index of the cube C(T, R) inside the simplex
         * s, where T <= R are vertex sets of s, together with the frame
         * sign fs (see CubeRep).  Returns false if the face spanned by R
         * is not a non-ideal face (this happens only for an ideal vertex).
         */
        bool cell(const Simplex<n>* s, unsigned T, unsigned R,
                unsigned long& idx, int& fs) const {
            int d = std::popcount(R) - 1;
            int t = std::popcount(T) - 1;
            int k = d - t;

            size_t fidx = 0;
            Perm<n + 1> m; // face-local vertex j -> vertex m[j] of s
            dispatch<n>(d, [&](auto dc) {
                constexpr int dd = decltype(dc)::value;
                if constexpr (dd == n) {
                    fidx = s->index();
                    m = Perm<n + 1>();
                } else {
                    int f = FaceNumbering<n, dd>::faceNumber(
                        permFromMask<n + 1>(R));
                    fidx = s->template face<dd>(f)->index();
                    m = s->template faceMapping<dd>(f);
                }
            });

            auto it = std::lower_bound(nicIx_[d].begin(), nicIx_[d].end(),
                fidx);
            if (it == nicIx_[d].end() || *it != fidx)
                return false;
            unsigned long pos = it - nicIx_[d].begin();

            unsigned tauL = 0;
            for (int j = 0; j <= d; ++j)
                if (T & (1u << m[j]))
                    tauL |= (1u << j);

            int local = 0;
            if (t < d)
                dispatch<n>(d, [&](auto dc) {
                    constexpr int dd = decltype(dc)::value;
                    if constexpr (dd >= 1)
                        dispatch<dd - 1>(t, [&](auto tc) {
                            constexpr int tt = decltype(tc)::value;
                            local = FaceNumbering<dd, tt>::faceNumber(
                                permFromMask<dd + 1>(tauL));
                        });
                });

            idx = blockOff_[k][t] + pos * binomial(d + 1, t + 1) + local;

            std::vector<int> seq;
            for (int a = 0; a <= n; ++a)
                if ((R & ~T) & (1u << a))
                    seq.push_back(m.pre(a));
            fs = sortSign(seq);
            return true;
        }
};

} // namespace regina::cubes

#endif
