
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

/*! \file algebra/cellulardata-spin.h
 *  \brief Internal helpers for spin structures in CellularData: the
 *  Clifford algebra of R^N, and the binary symmetric groups.
 *
 *  This header is internal to the CellularData implementation and its
 *  tests; it is not installed.
 *
 *  References are to R. Budney, "Combinatorial spin structures on
 *  triangulated manifolds".
 */

#ifndef __REGINA_CELLULARDATA_SPIN_H
#ifndef __DOXYGEN
#define __REGINA_CELLULARDATA_SPIN_H
#endif

#include <array>
#include <bit>
#include <cmath>
#include <vector>
#include "maths/perm.h"

namespace regina::spin {

/**
 * An element of the real Clifford algebra of R^N with the negative
 * definite form, so that e_i^2 = -1.  Basis blades are indexed by
 * bitmasks.
 *
 * Products of unit vectors act on R^N by x -> s x s^{-1}; with this
 * convention a product a b of two unit vectors acts as the composition
 * refl(a) o refl(b) of the reflections in the hyperplanes orthogonal to
 * a and b.  So Spin(N) is the group of even products of unit vectors,
 * and the inverse of such an element is its reverse.
 */
template <int N>
struct Cliff {
    static constexpr int size = (1 << N);
    std::array<double, size> c {};

    static Cliff scalar(double x) {
        Cliff ans;
        ans.c[0] = x;
        return ans;
    }

    static Cliff vector(const std::array<double, N>& v) {
        Cliff ans;
        for (int i = 0; i < N; ++i)
            ans.c[1 << i] = v[i];
        return ans;
    }

    /**
     * The sign of the product of basis blades a and b.
     */
    static int bladeSign(unsigned a, unsigned b) {
        int swaps = 0;
        unsigned x = a >> 1;
        while (x) {
            swaps += std::popcount(x & b);
            x >>= 1;
        }
        swaps += std::popcount(a & b); // e_i^2 = -1
        return (swaps % 2 ? -1 : 1);
    }

    Cliff operator * (const Cliff& rhs) const {
        Cliff ans;
        for (unsigned a = 0; a < size; ++a) {
            if (c[a] == 0)
                continue;
            for (unsigned b = 0; b < size; ++b)
                if (rhs.c[b] != 0)
                    ans.c[a ^ b] += bladeSign(a, b) * c[a] * rhs.c[b];
        }
        return ans;
    }

    Cliff operator - () const {
        Cliff ans;
        for (int i = 0; i < size; ++i)
            ans.c[i] = -c[i];
        return ans;
    }

    /**
     * The reverse, which for an element of Spin(N) is its inverse.
     */
    Cliff reverse() const {
        Cliff ans;
        for (unsigned a = 0; a < size; ++a) {
            int g = std::popcount(a);
            ans.c[a] = ((g * (g - 1) / 2) % 2 ? -c[a] : c[a]);
        }
        return ans;
    }

    double dot(const Cliff& rhs) const {
        double ans = 0;
        for (int i = 0; i < size; ++i)
            ans += c[i] * rhs.c[i];
        return ans;
    }

    /**
     * Is this +1 or -1, up to rounding error?  Returns +1, -1, or 0 if
     * it is neither.
     */
    int unitSign(double eps = 1e-6) const {
        for (int i = 1; i < size; ++i)
            if (std::fabs(c[i]) > eps)
                return 0;
        if (std::fabs(c[0] - 1) < eps)
            return 1;
        if (std::fabs(c[0] + 1) < eps)
            return -1;
        return 0;
    }

    /**
     * Applies this element of Spin(N) to a vector: x -> s x s^{-1}.
     */
    std::array<double, N> act(const std::array<double, N>& x) const {
        Cliff r = (*this) * vector(x) * reverse();
        std::array<double, N> ans;
        for (int i = 0; i < N; ++i)
            ans[i] = r.c[1 << i];
        return ans;
    }
};

template <int N>
using RotMatrix = std::array<std::array<double, N>, N>; // [row][column]

/**
 * A lift to Spin(N) of the given rotation matrix, determined up to sign.
 * This writes the matrix as a product of Householder reflections.
 */
template <int N>
Cliff<N> liftRotation(RotMatrix<N> q) {
    Cliff<N> ans = Cliff<N>::scalar(1);
    int count = 0;
    for (int i = 0; i < N; ++i) {
        // the i-th column of q, which should become e_i
        std::array<double, N> v;
        double len = 0;
        for (int r = 0; r < N; ++r) {
            v[r] = q[r][i] - (r == i ? 1 : 0);
            len += v[r] * v[r];
        }
        if (len < 1e-20)
            continue;
        len = std::sqrt(len);
        for (int r = 0; r < N; ++r)
            v[r] /= len;
        // q <- refl(v) q
        for (int col = 0; col < N; ++col) {
            double d = 0;
            for (int r = 0; r < N; ++r)
                d += v[r] * q[r][col];
            for (int r = 0; r < N; ++r)
                q[r][col] -= 2 * d * v[r];
        }
        // now refl(v) ... = previous, so the original matrix is
        // refl(v_1) o refl(v_2) o ... in the order found.
        ans = ans * Cliff<N>::vector(v);
        ++count;
    }
    // count is even, since the matrix has determinant +1
    return ans;
}

/**
 * The unit vector (e_a - e_b) / sqrt(2).
 */
template <int N>
std::array<double, N> transpositionVector(int a, int b) {
    std::array<double, N> v {};
    v[a] = M_SQRT1_2;
    v[b] = -M_SQRT1_2;
    return v;
}

/**
 * The unit diagonal vector (1, ..., 1) / sqrt(N).
 */
template <int N>
std::array<double, N> diagonal() {
    std::array<double, N> v;
    for (auto& x : v)
        x = 1.0 / std::sqrt(double(N));
    return v;
}

/**
 * The element [a b] of the motion group: the lift of the symmetry of the
 * simplex that swaps vertices a and b.  As in Section 3 of the paper this
 * acts on R^N = A + D by the transposition on A and by -1 on the diagonal
 * D, so it is the product of the unit vectors (e_a - e_b)/sqrt(2) and the
 * unit diagonal.  Note [b a] = -[a b] and [a b]^2 = -1.
 */
template <int N>
Cliff<N> transpositionLift(int a, int b) {
    return Cliff<N>::vector(transpositionVector<N>(a, b)) *
        Cliff<N>::vector(diagonal<N>());
}

/**
 * The canonical lift of a permutation: write it as a product of
 * transpositions by sorting, and multiply the lifts of the transpositions.
 */
template <int N>
Cliff<N> canonicalLift(Perm<N> p) {
    // p = t_1 t_2 ... t_k  (composition right to left)
    // Find transpositions with t_k ... t_1 p = id, then p = t_1 ... t_k.
    Cliff<N> ans = Cliff<N>::scalar(1);
    std::array<int, N> img;
    for (int i = 0; i < N; ++i)
        img[i] = p[i];
    // Left-multiplying by the transposition (x y) swaps the values x, y.
    for (int i = 0; i < N; ++i)
        if (img[i] != i) {
            int x = img[i];
            // swap values x and i
            for (int j = 0; j < N; ++j) {
                if (img[j] == i)
                    img[j] = x;
                else if (img[j] == x)
                    img[j] = i;
            }
            // p = (x i) . (new p), so the transposition goes on the right
            // of everything found so far.
            ans = ans * transpositionLift<N>(x, i);
        }
    return ans;
}

/**
 * The permutation matrix of p, composed with -1 on the diagonal when p is
 * odd: the action of the motion group on R^N.
 */
template <int N>
RotMatrix<N> motionMatrix(Perm<N> p) {
    RotMatrix<N> m {};
    for (int i = 0; i < N; ++i)
        m[p[i]][i] = 1;
    if (p.sign() < 0)
        for (int r = 0; r < N; ++r)
            for (int c = 0; c < N; ++c)
                m[r][c] -= 2.0 / N;
    return m;
}

/**
 * An element of the binary symmetric group of the paper (written there
 * as the extension of S_N in which lifted transpositions have order four),
 * stored exactly as a permutation together with a sign relative to the
 * canonical lift.
 *
 * Multiplication uses a 2-cocycle computed once from the Clifford algebra.
 */
template <int N>
class BinarySym {
    public:
        Perm<N> perm;
        bool negative { false };

        BinarySym() = default;
        BinarySym(Perm<N> p, bool neg = false) : perm(p), negative(neg) {}

        static BinarySym minusOne() { return BinarySym(Perm<N>(), true); }

        /**
         * The element [a_1 a_2 ... a_k] of Proposition 3.1, defined as
         * [a_1 a_2][a_2 a_3]...[a_{k-1} a_k].
         */
        static BinarySym cycle(std::initializer_list<int> a) {
            BinarySym ans;
            auto it = a.begin();
            int prev = *it++;
            for ( ; it != a.end(); ++it) {
                ans = ans * transposition(prev, *it);
                prev = *it;
            }
            return ans;
        }

        static BinarySym transposition(int a, int b) {
            Cliff<N> l = transpositionLift<N>(a, b);
            Perm<N> p(a, b);
            int s = (l.dot(canonicalLift<N>(p)) > 0 ? 1 : -1);
            return BinarySym(p, s < 0);
        }

        BinarySym operator * (const BinarySym& rhs) const {
            const auto& t = table();
            bool neg = negative ^ rhs.negative ^
                t[perm.SnIndex()][rhs.perm.SnIndex()];
            return BinarySym(perm * rhs.perm, neg);
        }

        BinarySym inverse() const {
            // x * y = (id, c) with y = (perm^-1, ?)
            BinarySym y(perm.inverse(), false);
            BinarySym prod = (*this) * y;
            y.negative = prod.negative;
            return y;
        }

        bool operator == (const BinarySym&) const = default;

        bool isMinusOne() const { return perm.isIdentity() && negative; }
        bool isOne() const { return perm.isIdentity() && ! negative; }

        Cliff<N> clifford() const {
            Cliff<N> l = canonicalLift<N>(perm);
            return negative ? -l : l;
        }

    private:
        /**
         * table()[i][j] is true when L(p_i) L(p_j) = -L(p_i p_j), where
         * L is the canonical lift and p_i = Perm<N>::Sn[i].
         */
        static const std::vector<std::vector<bool>>& table() {
            static const std::vector<std::vector<bool>> t = [] {
                constexpr int n = Perm<N>::nPerms;
                std::vector<Cliff<N>> lift(n);
                for (int i = 0; i < n; ++i)
                    lift[i] = canonicalLift<N>(Perm<N>::Sn[i]);
                std::vector<std::vector<bool>> ans(n, std::vector<bool>(n));
                for (int i = 0; i < n; ++i)
                    for (int j = 0; j < n; ++j) {
                        int k = (Perm<N>::Sn[i] * Perm<N>::Sn[j]).SnIndex();
                        ans[i][j] = ((lift[i] * lift[j]).dot(lift[k]) < 0);
                    }
                return ans;
            }();
            return t;
        }
};

} // namespace regina::spin

#endif
