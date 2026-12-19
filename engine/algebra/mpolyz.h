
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

/*! \file algebra/mpolyz.h
 *  \brief Sparse multivariate polynomials over the integers with packed
 *  exponents, for the Alexander routines of CellularData.
 *
 *  This is an internal header: it is not installed, and its classes may
 *  change without notice.
 */

#ifndef __REGINA_MPOLYZ_H
#ifndef __DOXYGEN
#define __REGINA_MPOLYZ_H
#endif

#include <cstdint>
#include <vector>
#include "regina-core.h"
#include "maths/integer.h"

namespace regina {

class LaurentMV;

namespace detail {

/**
 * How monomials in a fixed number of variables are packed into machine
 * words.
 *
 * Each exponent occupies a field of \a bits bits, of which the top bit is
 * a guard bit that is always zero in a valid monomial.  Fields do not
 * straddle words, and variable 0 sits in the most significant field of
 * word 0, so comparing the words of two monomials as unsigned integers,
 * in order, is the lexicographic order with x_0 > x_1 > ... (the order
 * FLINT calls ORD_LEX).  The guard bits detect overflow when monomials
 * are multiplied and failure when one is divided by another.
 */
class MPolyCtx {
    public:
        size_t nVars;
        unsigned bits;          // per field, including the guard bit
        unsigned fieldsPerWord;
        size_t words;           // per monomial
        std::vector<uint64_t> guard; // the guard bits of each word

        /**
         * A context in which every exponent up to \a maxDeg fits.
         */
        MPolyCtx(size_t nVars, unsigned long maxDeg);

        unsigned shift(size_t v) const {
            return (fieldsPerWord - 1 - unsigned(v % fieldsPerWord)) * bits;
        }
        unsigned long get(const uint64_t* m, size_t v) const {
            return (m[v / fieldsPerWord] >> shift(v)) &
                ((uint64_t(1) << (bits - 1)) - 1);
        }
        void add(uint64_t* m, size_t v, unsigned long e) const {
            m[v / fieldsPerWord] += (uint64_t(e) << shift(v));
        }
        void clear(uint64_t* m, size_t v) const {
            m[v / fieldsPerWord] &= ~(((uint64_t(1) << bits) - 1) << shift(v));
        }
        /** Does every exponent fit in this context? */
        unsigned long maxExponent() const {
            return (uint64_t(1) << (bits - 1)) - 1;
        }
};

/**
 * Thrown internally when an exponent outgrows its field; the caller
 * starts again with a wider context.
 */
struct MPolyOverflow {};

/**
 * A polynomial over Z in the variables of an MPolyCtx: its terms in
 * strictly decreasing lexicographic order, with non-zero coefficients.
 */
class MPolyZ {
    public:
        const MPolyCtx* ctx;
        std::vector<uint64_t> e;  // ctx->words words per term
        std::vector<Integer> c;

        explicit MPolyZ(const MPolyCtx& ctx) : ctx(&ctx) {}

        size_t size() const { return c.size(); }
        bool isZero() const { return c.empty(); }
        /** Is this the constant 1? */
        bool isOne() const;
        const uint64_t* exp(size_t i) const {
            return e.data() + i * ctx->words;
        }

        /** Converts p, whose exponents must all be non-negative. */
        static MPolyZ fromLaurent(const LaurentMV& p, const MPolyCtx& ctx);
        LaurentMV toLaurent() const;

        MPolyZ operator - () const;
};

/** a - b. */
MPolyZ sub(const MPolyZ& a, const MPolyZ& b);
/** a * b, by Johnson's heap algorithm.  Throws MPolyOverflow. */
MPolyZ mul(const MPolyZ& a, const MPolyZ& b);
/**
 * Sets q = a / b and returns true if b divides a exactly; returns false
 * otherwise (q is then undefined).  Uses a heap of the products of the
 * terms of b with the terms of q found so far, so a - q b is never
 * written out.
 */
bool divExact(MPolyZ& q, const MPolyZ& a, const MPolyZ& b);
/**
 * The gcd of a and b, with positive leading coefficient (zero if both
 * are zero).  Uses primitive pseudo-remainder sequences, recursively in
 * the variables.  Throws MPolyOverflow.
 */
MPolyZ gcd(const MPolyZ& a, const MPolyZ& b);
/**
 * The determinant of a square matrix, by fraction-free (Bareiss)
 * elimination.  The matrix is destroyed.  Throws MPolyOverflow.
 */
MPolyZ determinant(std::vector<std::vector<MPolyZ>>& m, const MPolyCtx& ctx);

} } // namespace regina::detail

#endif
