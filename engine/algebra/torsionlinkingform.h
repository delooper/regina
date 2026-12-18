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

/*! \file algebra/torsionlinkingform.h
 *  \brief Torsion linking forms and their Kawauchi-Kojima invariants.
 */

#ifndef __REGINA_TORSIONLINKINGFORM_H
#ifndef __DOXYGEN
#define __REGINA_TORSIONLINKINGFORM_H
#endif

#include <optional>
#include <string>
#include <utility>
#include <vector>
#include "regina-core.h"
#include "core/output.h"
#include "utilities/exception.h"
#include "maths/integer.h"
#include "maths/matrix.h"
#include "maths/rational.h"

namespace regina {

/**
 * A torsion linking form: a finite abelian group \a G together with a
 * symmetric bilinear pairing `f : G × G → Q/Z`.  The linking pairing on
 * the torsion of `H_1` of a closed oriented 3-manifold is the motivating
 * example; it is nonsingular.  For a 3-manifold with boundary the linking
 * pairing on the torsion of `H_1` is still defined, but may be singular.
 *
 * Most of what this class computes is only defined for nonsingular forms:
 * see isNonsingular().  Since the primary parts `G_p` are orthogonal, the
 * form is nonsingular if and only if it is nonsingular on each `G_p`, and
 * the invariants for a prime \a p only need `G_p` to be nonsingular.  The
 * rank vector (which depends only on \a G) and the 2-torsion condition
 * satisfiesKKTwoTorsion() are defined for all forms.
 *
 * This class computes the complete system of invariants of Kawauchi and
 * Kojima, "Algebraic classification of linking pairings on 3-manifolds",
 * Math. Ann. 253 (1980), 29--42 (Theorem 4.1).  We use the paper's
 * notation: for a prime \a p, `G_p` is the \a p-primary part of \a G,
 * `G_p^k` is its subgroup of elements killed by `p^k`,
 * `G~_p^k = G_p^k / (G_p^(k-1) + p G_p^(k+1))`, and
 * `f~^k([x],[y]) = p^(k-1) f(x,y)` is the induced nonsingular form on the
 * `Z_p`-vector space `G~_p^k`.
 *
 * - The _rank vector_ lists, for each prime \a p dividing `|G|`, the
 *   numbers `r^k_p = dim G~_p^k` for `k = 1, ..., m_p`, where `p^(m_p)`
 *   is the largest order of an element of `G_p`.  Equivalently, `r^k_p`
 *   is the number of `Z_(p^k)` summands of \a G.
 *
 * - The _Legendre vector_ lists, for each odd prime \a p dividing `|G|`,
 *   the symbols `chi^k_p` for `k = 1, ..., m_p` (Definition 1.1): the
 *   Legendre symbol of `det f~^k`, where `f~^k` is read in `Z_p` via
 *   `1/p ↦ 1`.  When `r^k_p = 0` the determinant of the empty matrix is 1,
 *   and so `chi^k_p = 1`.
 *
 * - The _sigma vector_ lists `sigma_k` for `k = 1, ..., m_2`
 *   (Definition 2.1), each an element of `Z_8 ∪ {∞}`.  Here `sigma_k = ∞`
 *   if the characteristic element of `f~^k` (on `G~_2^k`) is non-zero;
 *   otherwise `sigma_k` is the angle, in units of `2π/8`, of the
 *   non-zero Gauss sum `Σ exp(2πi 2^(k-1) f(x,x))` over `G_2 / G_2^k`.
 *   For `k > m_2` one always has `sigma_k = 0`, so these are not listed.
 *
 * Two torsion linking forms are isomorphic if and only if they have the
 * same rank, Legendre and sigma vectors; this is what the equality
 * operators test.
 *
 * The sigma vector is computed exactly, using integer arithmetic in the
 * ring of `2^m`-th roots of unity: there is no floating-point
 * approximation and no tolerance.  The cost is one pass through the
 * 2-primary part `G_2` and an array of `2^(m_2)` counters, so this is only
 * practical for small 2-primary parts; see sigmaVector() for the limits.
 *
 * This class implements C++ move semantics and adheres to the C++
 * Swappable requirement.  It is designed to avoid deep copies wherever
 * possible, even when passing or returning objects by value.
 *
 * \author Ryan Budney
 *
 * \ingroup algebra
 */
class TorsionLinkingForm : public ShortOutput<TorsionLinkingForm> {
    public:
        /**
         * The type used for the rank vector.  Each element is a pair
         * (\a p, \a r), where \a p is a prime and `r[k-1] = r^k_p`.
         * Primes appear in increasing order.
         */
        using RankVector =
            std::vector<std::pair<Integer, std::vector<unsigned long>>>;
        /**
         * The type used for the Legendre vector.  Each element is a pair
         * (\a p, \a chi), where \a p is an odd prime and
         * `chi[k-1] = chi^k_p` is 1 or -1.  Primes appear in increasing
         * order.
         */
        using LegendreVector =
            std::vector<std::pair<Integer, std::vector<int>>>;

        /**
         * The largest 2-primary exponent \a m for which sigmaVector()
         * will run.  It needs an array of `2^m` counters.
         */
        static constexpr unsigned long maxSigmaExponent = 24;

    private:
        /**
         * The p-primary part of the form, in a basis of generators of
         * prime power order sorted by increasing order.
         */
        struct Primary {
            Integer prime;
            std::vector<unsigned long> exponents;
                /**< The generator i has order prime^exponents[i]. */
            Matrix<Rational> gram;
                /**< f(e_i, e_j), reduced into [0,1). */
            bool nonsingular;
                /**< Is f nonsingular on this primary part? */
        };

        std::vector<Integer> orders_;
            /**< The orders of the generators passed to the constructor. */
        Matrix<Rational> gram_;
            /**< The Gram matrix passed to the constructor. */
        std::vector<Primary> primary_;
            /**< The primary parts, ordered by increasing prime. */

        bool nonsingular_;
            /**< Is the pairing nonsingular? */
        RankVector rank_;
        LegendreVector legendre_;
            /**< Only computed for nonsingular forms. */
        bool kkTwoTorsion_;
            /**< The condition of Kawauchi-Kojima, Corollary 6.1. */
        std::string rankString_;
        std::string legendreString_;

        mutable std::optional<std::vector<LargeInteger>> sigma_;
            /**< Computed on demand, since this is the expensive part. */
        mutable std::optional<std::string> sigmaString_;

    public:
        /**
         * Creates the torsion linking form on
         * `G = Z_(orders[0]) ⊕ ... ⊕ Z_(orders[n-1])` whose value on the
         * standard generators `e_i`, `e_j` is `gram(i, j)` (taken mod 1).
         *
         * The orders need not be prime powers, and need not satisfy any
         * divisibility conditions; generators of order 1 are allowed.
         *
         * \exception InvalidArgument The matrix is not square of the right
         * size, some order is not positive, some `orders[i] * gram(i, j)`
         * is not an integer, or the matrix is not symmetric mod 1.
         *
         * \python The argument \a gram should be a list of rows, each
         * a list of Rational objects, since Regina does not offer
         * `Matrix<Rational>` in Python.  The argument \a orders may be any
         * list of integers.
         *
         * \param orders the orders of the generators of \a G.
         * \param gram the values `f(e_i, e_j)`.
         */
        TorsionLinkingForm(std::vector<Integer> orders,
            Matrix<Rational> gram);

        /**
         * Creates a new copy of the given form.
         */
        TorsionLinkingForm(const TorsionLinkingForm&) = default;
        /**
         * Moves the given form into this new form.
         */
        TorsionLinkingForm(TorsionLinkingForm&&) noexcept = default;
        /**
         * Sets this to be a copy of the given form.
         */
        TorsionLinkingForm& operator = (const TorsionLinkingForm&) = default;
        /**
         * Moves the given form into this form.
         */
        TorsionLinkingForm& operator = (TorsionLinkingForm&&) noexcept =
            default;
        /**
         * Swaps the contents of this and the given form.
         */
        void swap(TorsionLinkingForm& other) noexcept;

        /**
         * Returns the orders of the generators, as passed to the
         * constructor.
         */
        const std::vector<Integer>& orders() const;
        /**
         * Returns the Gram matrix, as passed to the constructor.
         *
         * \python This returns a list of rows, each a list of Rational
         * objects, since Regina does not offer `Matrix<Rational>` in
         * Python.
         */
        const Matrix<Rational>& gram() const;

        /**
         * Is the pairing nonsingular?  That is, is the adjoint map
         * `G → Hom(G, Q/Z)` an isomorphism?
         *
         * The equality test and the split and hyperbolic tests are only
         * defined for nonsingular forms.
         */
        bool isNonsingular() const;
        /**
         * Is the pairing nonsingular on the \a p-primary part `G_p`?
         * The sigma vector needs this for `p = 2`, and the Legendre
         * symbols `chi^k_p` need this for odd \a p.
         *
         * \param p a prime.
         * \return \c true if the restriction of the pairing to `G_p` is
         * nonsingular (in particular, if `G_p` is trivial).
         */
        bool isNonsingular(const Integer& p) const;

        /**
         * Returns the rank vector `r^k_p`.  See the class notes.
         * This depends only on the group \a G, and is available for
         * singular forms also.
         */
        const RankVector& rankVector() const;
        /**
         * Returns the Legendre vector `chi^k_p` of Kawauchi and Kojima,
         * Definition 1.1.  See the class notes.
         *
         * If the form is singular on `G_p` (see isNonsingular(p)) then
         * the symbols for \a p are undefined, and are all given as 0.
         */
        const LegendreVector& legendreVector() const;
        /**
         * Returns the sigma vector `sigma_k` of Kawauchi and Kojima,
         * Definition 2.1, for `k = 1, ..., m_2`.  Each entry is an integer
         * between 0 and 7 inclusive, or infinity.  If \a G has no
         * 2-torsion then the vector is empty.
         *
         * This is computed (and cached) on first use.  It takes one pass
         * through the 2-primary part `G_2`, and an array of `2^(m_2)`
         * 64-bit counters.
         *
         * \exception FailedPrecondition The form is singular on the
         * 2-primary part; see isNonsingular(p).
         * \exception UnsolvedCase The exponent `m_2` exceeds
         * maxSigmaExponent.
         */
        const std::vector<LargeInteger>& sigmaVector() const;

        /**
         * Returns the rank vector in the form `2(0 0 1) 3(1)`, or
         * `no torsion` if \a G is trivial.
         */
        const std::string& rankString() const;
        /**
         * Returns the sigma vector in the form `7 7 inf`, or
         * `no 2-torsion` if \a G has no 2-torsion, or
         * `2-primary part is singular` if the form is singular on the
         * 2-primary part.
         *
         * \exception UnsolvedCase See sigmaVector().
         */
        const std::string& sigmaString() const;
        /**
         * Returns the Legendre vector in the form `3(1 -1) 5(1)`, or
         * `no odd p-torsion` if \a G has no odd torsion.  See
         * legendreVector() for singular forms.
         */
        const std::string& legendreString() const;

        /**
         * Is this form split?  That is, does \a G have a direct summand
         * that is its own orthogonal complement?  This uses the criterion
         * of Kawauchi-Kojima, Proposition 5.1: every `r^k_p` is even,
         * every `chi^k_p` is `(-1)^(r^k_p (p-1)/4)`, and every `sigma_k`
         * is 0 or infinity.
         *
         * A split form is nonsingular by definition, so this returns
         * \c false for a singular form.
         *
         * \exception UnsolvedCase See sigmaVector(); this can only happen
         * if the conditions on ranks and Legendre symbols all hold.
         */
        bool isSplit() const;
        /**
         * Is this form hyperbolic?  That is, is it a block sum of forms
         * with matrix `( 0 p^-k | p^-k 0 )`?  This uses the criterion of
         * Kawauchi-Kojima, Corollary 5.1: as for isSplit(), except that
         * every `sigma_k` must be 0.
         *
         * A hyperbolic form is nonsingular by definition, so this returns
         * \c false for a singular form.
         *
         * \exception UnsolvedCase See sigmaVector(); this can only happen
         * if the conditions on ranks and Legendre symbols all hold.
         */
        bool isHyperbolic() const;
        /**
         * Does this form satisfy the 2-torsion condition of
         * Kawauchi-Kojima, Corollary 6.1?  That is, is
         * `2^(k-1) f(x,x) = 0` for every \a k and every \a x with
         * `2^k x = 0`?  This is necessary for a punctured 3-manifold with
         * this linking form to embed in a homology 4-sphere.
         *
         * Unlike most tests in this class, this is defined (and used, by
         * Kawauchi and Kojima) for singular forms also.  For a
         * nonsingular form it is equivalent to no `sigma_k` being
         * infinite (but this routine does not compute the sigma vector).
         */
        bool satisfiesKKTwoTorsion() const;

        /**
         * Returns the form `-f` on the same group.  This is the linking
         * form of the same 3-manifold with the opposite orientation.
         */
        TorsionLinkingForm reverse() const;

        /**
         * Determines whether this and the given form are isomorphic, by
         * comparing their Kawauchi-Kojima invariants (Theorem 4.1).
         *
         * \exception FailedPrecondition Either form is singular.
         * \exception UnsolvedCase See sigmaVector().
         */
        bool operator == (const TorsionLinkingForm& rhs) const;

        /**
         * Writes a short text representation of this object to the
         * given output stream.
         *
         * \param out the output stream to which to write.
         */
        void writeTextShort(std::ostream& out) const;

    private:
        /**
         * Computes the sigma vector, assuming the 2-primary part exists.
         */
        std::vector<LargeInteger> computeSigma(const Primary& two) const;
};

/**
 * Swaps the contents of the two given forms.
 *
 * \ingroup algebra
 */
void swap(TorsionLinkingForm& a, TorsionLinkingForm& b) noexcept;

namespace detail {

/**
 * Builds the human-readable comment on which homology spheres a 3-manifold
 * may or may not embed in, shared by HomologicalData and CellularData.
 *
 * The argument \a src supplies the facts that are needed, on demand, so
 * that expensive facts are only computed when the comment uses them.
 * It must offer these member functions:
 *
 * - `bool isEmpty()`, `bool isOrientable()`, `bool hasBoundary()`;
 * - `bool torsionTrivial()`: is the torsion subgroup of `H_1` trivial?
 * - `bool isKnownSphere()`: is the manifold known to be the 3-sphere?
 * - `bool h1Trivial()`, `bool h1Finite()`: is `H_1` trivial, or finite?
 * - `const TorsionLinkingForm& form()`: the torsion linking form
 *   (orientable case only);
 * - `bool bdryMapEpic()`, `bool bdryMapCokernelFinite()`: is the map
 *   `H_1(∂M) → H_1(M)` onto, or onto up to finite index?
 * - `unsigned long bdryComponents()`, `unsigned long bdryH1Rank()`;
 * - `bool coverHasBoundary()`, `const TorsionLinkingForm& coverForm()`:
 *   the orientable double cover (non-orientable case only).
 *
 * \nopython
 */
template <typename Source>
std::string embeddabilityComment(Source& src) {
    if (src.isEmpty())
        return "Manifold is empty.";

    if (! src.isOrientable()) {
        // A non-orientable manifold embeds in no rational homology
        // 3-sphere, so we look at the orientable double cover.
        if (! src.coverHasBoundary()) {
            if (src.coverForm().isHyperbolic())
                return "Orientation cover has hyperbolic torsion linking form.";
            return "Does not embed in homology 4-sphere.";
        }
        if (src.coverForm().satisfiesKKTwoTorsion())
            return "Orientation cover satisfies KK 2-torsion condition.";
        return "Does not embed in homology 4-sphere.";
    }

    if (! src.hasBoundary()) {
        if (src.torsionTrivial()) {
            if (src.isKnownSphere())
                return "This manifold is S^3.";
            if (src.h1Trivial())
                return "Manifold is a homology 3-sphere.";
            return "No information.";
        }
        std::string ans;
        if (! src.form().satisfiesKKTwoTorsion())
            ans = "This manifold, once-punctured, "
                "does not embed in a homology 4-sphere.";
        else if (! src.form().isHyperbolic())
            ans = "Does not embed in homology 4-sphere.";
        else
            ans = "The torsion linking form is of hyperbolic type.";
        if (src.h1Finite())
            ans += "  Manifold is a rational homology sphere.";
        return ans;
    }

    if (src.torsionTrivial()) {
        // We have no 4-dimensional tests here (that would need Kojima's
        // Alexander polynomials).  The boundary map on H_1 is onto iff M
        // embeds in a homology 3-sphere, and has finite cokernel iff M
        // embeds in a rational homology 3-sphere.
        std::string ans;
        if (src.bdryMapEpic())
            ans = "Embeds in a homology 3-sphere as a ";
        else if (src.bdryMapCokernelFinite())
            ans = "Embeds in a rational homology 3-sphere as a ";
        else
            return "Does not embed in a rational homology 3-sphere.";
        if (src.bdryH1Rank() == 2 * src.bdryComponents())
            ans += (src.bdryComponents() == 1 ?
                "knot complement." : "link complement.");
        else
            ans += (src.bdryH1Rank() == 0 ?
                "ball complement." : "graph complement.");
        return ans;
    }

    if (! src.form().satisfiesKKTwoTorsion()) {
        if (src.bdryMapEpic())
            return "Embeds in homology 3-sphere but not homology 4-sphere.";
        if (src.bdryMapCokernelFinite())
            return "Embeds in rational homology 3-sphere but not "
                "homology 4-sphere.";
        return "Does not embed in homology 3-sphere, nor homology 4-sphere.";
    }
    if (src.bdryMapEpic())
        return "Embeds in homology 3-sphere.  KK 2-tor condition satisfied.";
    if (src.bdryMapCokernelFinite())
        return "Embeds in rational homology 3-sphere.  "
            "KK 2-tor condition satisfied.";
    return "Does not embed in homology 3-sphere.  "
        "KK 2-tor condition satisfied.";
}

} // namespace detail

// Inline functions

inline void TorsionLinkingForm::swap(TorsionLinkingForm& other) noexcept {
    orders_.swap(other.orders_);
    gram_.swap(other.gram_);
    primary_.swap(other.primary_);
    rank_.swap(other.rank_);
    legendre_.swap(other.legendre_);
    std::swap(nonsingular_, other.nonsingular_);
    std::swap(kkTwoTorsion_, other.kkTwoTorsion_);
    rankString_.swap(other.rankString_);
    legendreString_.swap(other.legendreString_);
    sigma_.swap(other.sigma_);
    sigmaString_.swap(other.sigmaString_);
}

inline const std::vector<Integer>& TorsionLinkingForm::orders() const {
    return orders_;
}

inline const Matrix<Rational>& TorsionLinkingForm::gram() const {
    return gram_;
}

inline const TorsionLinkingForm::RankVector& TorsionLinkingForm::rankVector()
        const {
    return rank_;
}

inline const TorsionLinkingForm::LegendreVector&
        TorsionLinkingForm::legendreVector() const {
    return legendre_;
}

inline bool TorsionLinkingForm::isNonsingular() const {
    return nonsingular_;
}

inline const std::string& TorsionLinkingForm::rankString() const {
    return rankString_;
}

inline const std::string& TorsionLinkingForm::legendreString() const {
    return legendreString_;
}

inline bool TorsionLinkingForm::satisfiesKKTwoTorsion() const {
    return kkTwoTorsion_;
}

inline void swap(TorsionLinkingForm& a, TorsionLinkingForm& b) noexcept {
    a.swap(b);
}

} // namespace regina

#endif
