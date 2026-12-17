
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

/*! \file algebra/laurentmv.h
 *  \brief Laurent polynomials in several variables with integer
 *  coefficients, as used for multivariable Alexander polynomials.
 */

#ifndef __REGINA_LAURENTMV_H
#ifndef __DOXYGEN
#define __REGINA_LAURENTMV_H
#endif

#include <map>
#include <string>
#include <vector>
#include "maths/integer.h"
#include "maths/matrix.h"

namespace regina {

/**
 * An element of the Laurent polynomial ring Z[t_1^±1, ..., t_n^±1].
 *
 * Terms are stored sparsely, keyed by exponent vector (each of length n).
 * Zero coefficients are never stored.
 *
 * \ingroup algebra
 */
class LaurentMV {
    public:
        using Exponent = std::vector<long>;

    private:
        size_t nVars_;
        std::map<Exponent, Integer> terms_;

    public:
        /**
         * The zero polynomial in the given number of variables.
         */
        explicit LaurentMV(size_t nVars = 0) : nVars_(nVars) {}

        /**
         * The monomial c * t^e.
         */
        LaurentMV(const Exponent& e, const Integer& c);

        LaurentMV(const LaurentMV&) = default;
        LaurentMV(LaurentMV&&) noexcept = default;
        LaurentMV& operator = (const LaurentMV&) = default;
        LaurentMV& operator = (LaurentMV&&) noexcept = default;

        size_t countVariables() const { return nVars_; }
        size_t countTerms() const { return terms_.size(); }
        bool isZero() const { return terms_.empty(); }
        /**
         * Is this a unit, i.e. of the form ±t^e?
         */
        bool isUnit() const;
        const std::map<Exponent, Integer>& terms() const { return terms_; }

        /**
         * The coefficient of t^e (zero if there is no such term).
         */
        Integer coefficient(const Exponent& e) const;
        /**
         * Adds c t^e to this polynomial.
         */
        void addTerm(const Exponent& e, const Integer& c);

        LaurentMV& operator += (const LaurentMV& rhs);
        LaurentMV& operator -= (const LaurentMV& rhs);
        LaurentMV operator + (const LaurentMV& rhs) const;
        LaurentMV operator - (const LaurentMV& rhs) const;
        LaurentMV operator - () const;
        LaurentMV operator * (const LaurentMV& rhs) const;

        bool operator == (const LaurentMV& rhs) const {
            return nVars_ == rhs.nVars_ && terms_ == rhs.terms_;
        }

        /**
         * Multiplies by the unit sign * t^e.
         */
        void shift(const Exponent& e, int sign = 1);

        /**
         * The image under t_i -> t_i^-1 for all i.
         */
        LaurentMV inverted() const;

        /**
         * Normalises this polynomial up to units ±t^e: afterwards the
         * minimum exponent of each variable is 0, and the coefficient of
         * the lexicographically largest term is positive.
         */
        void normalise();

        /**
         * Is this polynomial equal to the given one up to multiplication
         * by a unit ±t^e?
         */
        bool equalUpToUnits(const LaurentMV& other) const;

        /**
         * Changes variables by the monomial substitution
         * t_i -> t_1^{m(0,i)} ... t_k^{m(k-1,i)}, where m has
         * countVariables() columns and k rows.  The result has k variables.
         */
        LaurentMV substitute(const MatrixInt& m) const;

        /**
         * A human-readable form, with variables t1, t2, ...  (or t if
         * there is only one variable).
         */
        std::string str() const;
};

/**
 * Writes the polynomial in human-readable form.
 */
std::ostream& operator << (std::ostream& out, const LaurentMV& p);

} // namespace regina

#endif
