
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


/*! \file algebra/groebner.h
 *  \brief Strong Gröbner bases over the integers, for ideals of
 *  Z[t_1, ..., t_n] and of the Laurent ring Z[t_1^±1, ..., t_n^±1].
 */

#ifndef __REGINA_GROEBNER_H
#ifndef __DOXYGEN
#define __REGINA_GROEBNER_H
#endif

#include <string>
#include <vector>
#include "algebra/laurentmv.h"

namespace regina {

/**
 * Options for strongGroebnerBasis() and LaurentIdealMV.
 *
 * \ingroup algebra
 */
struct GroebnerOptions {
    /**
     * The ways in which LaurentIdealMV can saturate an ideal I of
     * Z[t_1, ..., t_n] by t_1 ... t_n.  They all give the same ideal.
     */
    enum class Saturation {
        /**
         * Try Product first.  If its Gröbner basis computation does more
         * than saturationWorkLimit work, give up on it and use
         * EachVariable instead.
         */
        Auto,
        /**
         * Eliminate s from I + (s t_1 ... t_n - 1), all at once.
         */
        Product,
        /**
         * Saturate by t_1, then by t_2, and so on, each time eliminating
         * s from I + (s t_i - 1).  This takes n Gröbner bases instead of
         * one.  It is usually slower than Product, but on some ideals it
         * is much faster.
         */
        EachVariable
    };

    /**
     * Use the safe pruning rules: for each pair of basis elements compute
     * only the S-polynomial (if one leading coefficient divides the other)
     * or only the G-polynomial (otherwise), as in Lichtblau, Illinois J.
     * Math. 56 (2012), Thm 10, and Eder-Pfister-Popescu, arXiv:1811.05736,
     * Thm 17; and skip pairs whose leading monomials are coprime and one
     * of whose leading coefficients is a unit (Aichinger, arXiv:2406.06994,
     * Thm 5.5).  If false, both polynomials of every pair are reduced;
     * this is slow and is meant for testing.
     */
    bool prune = true;
    /**
     * When pruning, also skip a pair {f1, f2} if some third element f3
     * has a leading monomial dividing lcm(lm(f1), lm(f2)), the pairs
     * {f1, f3} and {f2, f3} have already been dealt with, and the leading
     * coefficients (with |c1| <= |c2|) satisfy c3 | c1 | c2 or
     * c1 | c3 | c2 when c1 | c2 (Lichtblau, Thm 12), or c3 | gcd(c1, c2)
     * otherwise (Lichtblau, Thm 13).  These are Buchberger's chain
     * criterion adapted to the integers; see also Eder-Pfister-Popescu,
     * Lemmas 15-16.  Ignored if prune is false.
     */
    bool chainCriteria = true;
    /**
     * If non-zero, give up (throwing UnsolvedCase) after reducing this
     * many pairs.  Pairs discarded by the pruning rules do not count.
     * LaurentIdealMV applies this limit to each Gröbner basis that it
     * computes.
     */
    size_t maxPairs = 0;
    /**
     * If non-zero, give up (throwing UnsolvedCase) once the reductions
     * have written more than this many polynomial terms.  This measures
     * the work done better than maxPairs, since the cost of a pair can
     * vary enormously.  LaurentIdealMV applies this limit to each Gröbner
     * basis that it computes.
     */
    size_t maxWork = 0;
    /**
     * How LaurentIdealMV saturates by t_1 ... t_n.  strongGroebnerBasis()
     * ignores this.
     */
    Saturation saturation = Saturation::Auto;
    /**
     * For Saturation::Auto, the work (as for maxWork) after which
     * Product gives way to EachVariable.  Zero means that it never does.
     * strongGroebnerBasis() ignores this.
     */
    size_t saturationWorkLimit = 10000000;
};

/**
 * Computes the reduced strong Gröbner basis over the integers of the
 * ideal of Z[t_1, ..., t_n] generated by the given polynomials.
 *
 * The polynomials are given as LaurentMV objects in n variables, all of
 * whose exponents must be non-negative.
 *
 * The monomial order is graded reverse lexicographic with
 * t_1 > t_2 > ... > t_n.  If \a eliminate is non-zero then the order is
 * instead the block order that compares t_1, ..., t_eliminate first (by
 * grevlex) and breaks ties by grevlex on the remaining variables; the
 * elements of the result that do not involve t_1, ..., t_eliminate then
 * form a strong Gröbner basis of the elimination ideal.
 *
 * The result is the reduced strong Gröbner basis: every leading
 * coefficient is positive; no leading term divides another (both the
 * monomial and the coefficient); and every other coefficient c of a
 * monomial m lies in [0, d), where d is the smallest leading coefficient
 * of a basis element whose leading monomial divides m (if there is no such
 * element, the coefficient is arbitrary).  This basis depends only on the
 * ideal and the monomial order.  The elements are sorted by increasing
 * leading monomial.  The zero ideal gives an empty basis, and the unit
 * ideal gives the basis {1}.
 *
 * \exception InvalidArgument some generator has a negative exponent, or the
 * generators do not all have the same number of variables.
 * \exception UnsolvedCase options.maxPairs or options.maxWork was reached.
 *
 * \ingroup algebra
 */
std::vector<LaurentMV> strongGroebnerBasis(
    const std::vector<LaurentMV>& generators, size_t eliminate = 0,
    const GroebnerOptions& options = GroebnerOptions());

/**
 * Reduces a polynomial modulo a reduced strong Gröbner basis, as returned
 * by strongGroebnerBasis() with the same \a eliminate argument.  The result
 * is the canonical representative of f modulo the ideal: every coefficient
 * c of a monomial m lies in [0, d), where d is the smallest leading
 * coefficient of a basis element whose leading monomial divides m.  In
 * particular f lies in the ideal if and only if the result is zero.
 *
 * \pre \a basis is a strong Gröbner basis for this monomial order.
 *
 * \ingroup algebra
 */
LaurentMV strongNormalForm(const LaurentMV& f,
    const std::vector<LaurentMV>& basis, size_t eliminate = 0);

/**
 * Does the given set satisfy the strong Gröbner basis criterion, i.e.
 * do all S-polynomials and G-polynomials of pairs reduce to zero?
 * This is an independent check, used in testing.
 *
 * \ingroup algebra
 */
bool isStrongGroebnerBasis(const std::vector<LaurentMV>& basis,
    size_t eliminate = 0);

/**
 * An ideal of the Laurent polynomial ring Z[t_1^±1, ..., t_n^±1], stored
 * in canonical form.
 *
 * The canonical form is the reduced strong Gröbner basis (see
 * strongGroebnerBasis()) of the contraction J = I ∩ Z[t_1, ..., t_n].
 * This is the saturation by t_1 ... t_n of the ideal of Z[t_1, ..., t_n]
 * generated by the generators, each multiplied by a monomial to clear
 * negative exponents.  It is computed by eliminating an extra variable s
 * with the generator s t_1 ... t_n - 1, or one variable at a time (see
 * GroebnerOptions::saturation).  Two ideals are equal if and only if
 * their bases are equal, so operator == decides ideal equality.
 *
 * \ingroup algebra
 */
class LaurentIdealMV {
    private:
        size_t nVars_;
        std::vector<LaurentMV> basis_;

    public:
        /**
         * The zero ideal in the given number of variables.
         */
        explicit LaurentIdealMV(size_t nVars = 0) : nVars_(nVars) {}

        /**
         * The ideal generated by the given Laurent polynomials, which must
         * all have \a nVars variables.
         *
         * \exception InvalidArgument a generator has the wrong number of
         * variables.
         * \exception UnsolvedCase options.maxPairs or options.maxWork was
         * reached.  With Saturation::Auto, this means that EachVariable
         * reached it as well as Product.
         */
        LaurentIdealMV(size_t nVars, const std::vector<LaurentMV>& generators,
            const GroebnerOptions& options = GroebnerOptions());

        LaurentIdealMV(const LaurentIdealMV&) = default;
        LaurentIdealMV(LaurentIdealMV&&) noexcept = default;
        LaurentIdealMV& operator = (const LaurentIdealMV&) = default;
        LaurentIdealMV& operator = (LaurentIdealMV&&) noexcept = default;

        size_t countVariables() const { return nVars_; }
        /**
         * The reduced strong Gröbner basis of the contraction of this
         * ideal to Z[t_1, ..., t_n], in grevlex order with
         * t_1 > ... > t_n.  It also generates this ideal.
         */
        const std::vector<LaurentMV>& basis() const { return basis_; }

        bool isZero() const { return basis_.empty(); }
        bool isUnit() const;

        /**
         * Does this ideal contain the given Laurent polynomial?
         */
        bool contains(const LaurentMV& f) const;
        /**
         * Does this ideal contain the given ideal?
         */
        bool contains(const LaurentIdealMV& other) const;

        /**
         * The ideal generated by this and the given polynomial.
         */
        LaurentIdealMV operator + (const LaurentMV& f) const;

        bool operator == (const LaurentIdealMV& rhs) const {
            return nVars_ == rhs.nVars_ && basis_ == rhs.basis_;
        }

        /**
         * The image under t_i -> t_i^-1 for all i.
         */
        LaurentIdealMV inverted() const;

        /**
         * The generators, as "(g1, g2, ...)"; the zero ideal is "(0)".
         */
        std::string str() const;
};

std::ostream& operator << (std::ostream& out, const LaurentIdealMV& I);

} // namespace regina

#endif
