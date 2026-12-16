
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


/*! \file algebra/laurentideal.h
 *  \brief Ideals in the Laurent polynomial ring Z[t, t^-1], as used for
 *  computing Alexander ideals.
 */

#ifndef __REGINA_LAURENTIDEAL_H
#ifndef __DOXYGEN
#define __REGINA_LAURENTIDEAL_H
#endif

#include <list>
#include <tuple>
#include <utility>
#include <vector>
#include "regina-core.h"
#include "maths/integer.h"
#include "maths/laurent.h"

namespace regina {

/**
 * Describes a finitely generated ideal in Z[t, t^-1] (or in Z[t]) by
 * listing its generators.
 *
 * \ingroup algebra
 */
using LaurentIdeal = std::list<Laurent<Integer>>;

/**
 * Returns the number of non-zero terms in the given Laurent polynomial.
 *
 * \param p the polynomial to examine.
 * \return the number of non-zero coefficients in \a p.
 *
 * \ingroup algebra
 */
size_t countTerms(const Laurent<Integer>& p);

/**
 * Returns the difference between the largest and smallest exponents of
 * the given Laurent polynomial.  The zero polynomial has width 0.
 *
 * \param p the polynomial to examine.
 * \return the width of \a p.
 *
 * \ingroup algebra
 */
inline long width(const Laurent<Integer>& p) {
    return p.maxExp() - p.minExp();
}

/**
 * Returns whichever of the smallest or largest exponents of the given
 * Laurent polynomial has the larger absolute value.  If there is a tie,
 * the smallest exponent is returned.  The zero polynomial has degree 0.
 *
 * \param p the polynomial to examine.
 * \return the extreme exponent of \a p, as described above.
 *
 * \ingroup algebra
 */
inline long extremeDegree(const Laurent<Integer>& p) {
    long lo = p.minExp(), hi = p.maxExp();
    return ((hi < 0 ? -hi : hi) > (lo < 0 ? -lo : lo)) ? hi : lo;
}

/**
 * Counts sign changes in the coefficients of p(t) minus the number of sign
 * changes in the coefficients of p(-t).  If every root of \a p is real
 * (for instance, if \a p is the characteristic polynomial of a symmetric
 * matrix), then by Descartes' rule of signs this is the number of positive
 * roots minus the number of negative roots, counted with multiplicity.
 *
 * \param p the polynomial to examine.
 * \return the difference in sign changes, as described above.
 *
 * \ingroup algebra
 */
long descartesDifference(const Laurent<Integer>& p);

/**
 * Normalises the given polynomial so that its smallest exponent is zero,
 * and so that it evaluates to a non-negative integer at t = 1.  This
 * changes \a p only by a unit of Z[t, t^-1].
 *
 * \param p the polynomial to normalise; this will be modified directly.
 *
 * \ingroup algebra
 */
void normaliseUnit(Laurent<Integer>& p);

/**
 * Computes the greatest common divisor of the given integers, along with
 * coefficients that express this as a linear combination.
 *
 * If the return value is \a g, then on return we will have
 * `sum_i input[i] * coeffs[i] == g`.  Moreover, if there are at least two
 * inputs then \a kernel will be a non-zero vector with
 * `sum_i input[i] * kernel[i] == 0`; if there is only one input then
 * \a kernel will be zero.
 *
 * \pre The vector \a input is non-empty.
 *
 * \param input the integers whose gcd we wish to compute.
 * \return a tuple (\a g, \a coeffs, \a kernel) as described above.
 *
 * \ingroup algebra
 */
std::tuple<Integer, std::vector<Integer>, std::vector<Integer>>
    gcdWithCoefficients(const std::vector<Integer>& input);

/**
 * Attempts to reduce the given element to zero by taking remainders
 * modulo the generators of the given ideal.
 *
 * \param ideal the generators of the ideal.
 * \param elt the element to reduce; this will be modified directly.
 * \param laurent \c true if reductions may cancel either the highest or
 * the lowest term, or \c false if only the highest term may be cancelled.
 * Note that even when this is \c false, generators may still be shifted by
 * negative powers of t, so this does \e not give reduction in Z[t].
 * \return \c true if and only if \a elt was reduced to zero.
 *
 * \ingroup algebra
 */
bool reduceByIdeal(const LaurentIdeal& ideal, Laurent<Integer>& elt,
    bool laurent = true);

/**
 * Replaces the given generators with a Gröbner basis for the same ideal.
 *
 * This uses the algorithms of Pauer and Unterkircher, "Gröbner bases for
 * ideals in Laurent polynomial rings and their application to systems of
 * difference equations", AAECC 9 (1999), 271-291.  Since these can be
 * very expensive for large ideals, the generators are first broken into
 * small blocks which are reduced against each other.
 *
 * \param ideal the generators of the ideal; this list will be modified
 * directly.
 * \param laurent \c true if reductions may cancel either the highest or
 * the lowest term, or \c false if only the highest term may be cancelled.
 * Note that even when this is \c false, generators may still be shifted by
 * negative powers of t, so this does \e not give reduction in Z[t].
 *
 * \ingroup algebra
 */
void reduceIdeal(LaurentIdeal& ideal, bool laurent = true);

/**
 * Determines whether the ideal generated by \a a is contained in the
 * ideal generated by \a b.
 *
 * \pre \a b is a Gröbner basis, as produced by reduceIdeal().
 *
 * \param a the generators of the first ideal.
 * \param b the generators of the second ideal.
 * \return \c true if and only if every generator of \a a reduces to
 * zero modulo \a b.
 *
 * \ingroup algebra
 */
bool isSubIdeal(const LaurentIdeal& a, const LaurentIdeal& b);

} // namespace regina

#endif
