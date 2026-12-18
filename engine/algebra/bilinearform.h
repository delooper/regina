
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

/*! \file algebra/bilinearform.h
 *  \brief Deals with bilinear forms -- homomorphisms out of a tensor product
 *   of abelian groups, to an abelian group. 
 */

#ifndef __REGINA_BILINEARFORM_H
#ifndef __DOXYGEN
#define __REGINA_BILINEARFORM_H
#endif

#include "regina-core.h"
#include "maths/sparsegrid.h"
#include "maths/matrix.h"
#include "algebra/markedabeliangroup.h"
#include "algebra/laurentideal.h"
#include "maths/rational.h" 
#include "maths/integer.h"
#include "maths/primes.h"
#include "algebra/torsionlinkingform.h"
#include <optional>
#include <algorithm>
#include <map>
#include <list>
#include <cmath>

namespace regina {

/**
 * \weakgroup algebra
 * @{
 */

/**
 * This class holds general bilinear forms -- homomorphisms from a tensor
 * product of abelian groups, to an abelian group. It allows for the 
 * computation of things such as the signature and Kawauchi-Kojima invariants 
 * of the bilinear forms coming from Poincare duality on a 4 or
 * 3-manifold respectively. 
 *
 * @author Ryan Budney
 */
class BilinearForm : public Output<BilinearForm> {
    private:
        SparseGridRing<Integer> reduced_;
            /**< The pairing in SNF coordinates for all three groups. */
        SparseGridRing<Integer> unreduced_;
            /**< The defining pairing, in chain complex coordinates. */
        MarkedAbelianGroup ldomain_;
            /**< The left domain. */
        MarkedAbelianGroup rdomain_;
            /**< The right domain. */
        MarkedAbelianGroup codomain_;
            /**< The codomain. */

        /**
         * The torsion linking form, built on demand by
         * torsionLinkingForm().
         */
        mutable std::optional<TorsionLinkingForm> kk_;

    public:
        /**
         * Creates the bilinear form `ldomain ⊗ rdomain → codomain`,
         * where the map is described by \a pairing: an n×m×k sparse grid
         * where n, m and k are the ranks of the chain complexes for
         * \a ldomain, \a rdomain and \a codomain respectively.
         *
         * \param ldomain the left domain.
         * \param rdomain the right domain.
         * \param codomain the codomain.
         * \param pairing the pairing in chain complex coordinates.
         *
         * \exception InvalidArgument The grid \a pairing is not
         * 3-dimensional, or some entry has an index that is out of range
         * for the chain complex ranks of \a ldomain, \a rdomain or
         * \a codomain.
         */
        BilinearForm(MarkedAbelianGroup ldomain, MarkedAbelianGroup rdomain,
            MarkedAbelianGroup codomain, SparseGridRing<Integer> pairing);

        /**
         * Creates a new copy of the given bilinear form.
         */
        BilinearForm(const BilinearForm&) = default;
        /**
         * Moves the given bilinear form into this new bilinear form.
         */
        BilinearForm(BilinearForm&&) noexcept = default;
        /**
         * Sets this to be a copy of the given bilinear form.
         */
        BilinearForm& operator = (const BilinearForm&) = default;
        /**
         * Moves the given bilinear form into this bilinear form.
         */
        BilinearForm& operator = (BilinearForm&&) noexcept = default;

        /**
         * Evaluates the bilinear form on an element of the left and right
         * domains, all in chain complex coordinates.
         *
         * \exception InvalidArgument the given vectors do not have the
         * correct lengths.
         *
         * \param lcc a chain complex representative in the left domain.
         * \param rcc a chain complex representative in the right domain.
         * \return a chain complex representative in the codomain.
         */
        Vector<Integer> evalCC(const Vector<Integer>& lcc,
            const Vector<Integer>& rcc) const;

        /**
         * Gives access to the defining pairing, in chain complex coordinates.
         */
        const SparseGrid<Integer>::Storage& unreducedMap() const;

        /**
         * Access to the reducedPairing map.  So if you wanted to iterate 
         * through the values of the bilinear form evaluated on the generators 
         * of the homology of ldomain and rdomain, you'd construct an iterator 
         * to a std::map< MultiIndex< unsigned long >, Integer > type 
         * and iterate through reducedMap(). 
         */
        const SparseGrid<Integer>::Storage& reducedMap() const;

        /**
         * reducedPairing access as an SparseGridRing
        */
        const SparseGridRing<Integer>& reducedSparseGrid() const;
 
        /**
         *  Given a bilinear form whose range is the integers, we can ask 
         * for the maximal dimension (rank) of a subspace on which it is 
         * non-degenerate. This is that number.  Returns zero if your target 
         * space is not the integers.
         */
        unsigned long rank() const;

        /**
         * If this is a symmetric bilinear form with range the integers, we
         * can ask for its  signature.  This routine computes said signature. 
         * See Freedman-Quinn section 10.2 for how rank, signature and type 
         * classify Z forms provided the form is indefinite. For definite forms
         * see the Milnor-Husemoller book for details on enumeration of types.
         * Generally zFormSignature and zFormType are not enough in this case.
         */
        long int zFormSignature() const;

        /**
         * Computes the form type.  This applies to symmetric Z-valued forms.
         * There are two primary invariants, whether the form is even or odd,
         * and the definiteness, i.e. the sign-values achieved by mu(x,x).
         * The bool return value will be false for even, and true for odd. 
         * The int return value will be 1 for positive definite, 
         * -1 for negative-definite, and 0 for indefinite.  Positive definite
         * means mu(x,x) >= 0 for all x in the domain. 
         */
        std::pair< bool, int > zFormType() const;

        /**
         * Returns this form as a torsion linking form, from which all of the
         * Kawauchi-Kojima invariants below are read.
         *
         * The pairing may be singular, as happens for the linking form
         * of a 3-manifold with boundary; see
         * TorsionLinkingForm::isNonsingular() for what is then defined.
         *
         * \pre ldomain() and rdomain() are the same finite group, and
         * codomain() is cyclic.
         *
         * \exception InvalidArgument The pairing is not symmetric.
         */
        const TorsionLinkingForm& torsionLinkingForm() const;

        /**
          * Kawauchi-Kojima torsion rank vector.
          *
          * Returns the torsion form rank vector: the invariants r^k_p of
          * Kawauchi and Kojima, Section 1. It is a notation for the prime
          * power decomposition of the torsion subgroup of H1. Z_8 would be
          * 2(0 0 1), Z_8 + Z_8 would be 2(0 0 2), and Z_12 would be
          * 2(0 1) 3(1). It is a list of elements p(a b c ...), meaning that
          * there are a summands of Z_p, b of Z_{p^2}, c of Z_{p^3}, and so
          * on. Equivalently, the kth entry for the prime p is r^k_p, the
          * dimension over Z_p of G_(p,k). This is orientation-independent, as
          * it only depends on H1 of the manifold.
          *
          * Notation: for a torsion linking form f : G x G --> Q/Z and a prime
          * p, let G_p be the p-primary part of G, G_p,k its subgroup of
          * elements killed by p^k, G_(p,k) = G_p,k / (G_p,k-1 + p G_p,k+1),
          * and f_(p,k)([x],[y]) = p^(k-1) f(x,y) on G_(p,k). References are
          * to Kawauchi and Kojima, "Algebraic classification of linking
          * pairings on 3-manifolds", Math. Ann. 253 (1980), 29--42; together
          * these three invariants form the complete system of Theorem 4.1.
          */
    	const std::string& kkTorRank() const;

        /**
          * Kawauchi-Kojima sigma vector.
          *
          * Returns the 2-torsion sigma vector (sigma_1, ..., sigma_m), where
          * 2^m is the largest power of 2 that is the order of an element of
          * G; this is Definition 2.1 of Kawauchi and Kojima. Each sigma_k
          * takes a value in Z_8 \cup {inf}. For k > m one always has sigma_k
          * = 0, so these entries are omitted. Torsion linking forms with only
          * odd torsion are classified by the rank vector and the Legendre
          * symbol vector alone.
          *
          * The characteristic element c_k of f_(2,k) (Definition 1.2) is the
          * unique element of G_(2,k) with f_(2,k)(c_k, x) = f_(2,k)(x, x) for
          * all x in G_(2,k). If c_k is non-zero, then sigma_k = inf. If c_k
          * is zero, then the function q_k : G_2 / G_2,k --> Q/Z given by
          * q_k([x]) = 2^(k-1) f(x,x) is well defined, and the Gauss sum
          *
          *       GS_k := \Sum_{x in G_2/G_2,k} exp(2 \pi i q_k(x))
          *
          * is non-zero and satisfies GS_k = |GS_k| e^{2 \pi i \sigma_k / 8}
          * (Corollary 2.1); this integer sigma_k mod 8 is the kth entry.
          *
          * Under an orientation reversal, inf is fixed but GS_k is replaced
          * by its complex conjugate, so sigma_k becomes -sigma_k mod 8, i.e.
          * 0<->0, 1<->7, 2<->6, 3<->5, 4<->4.
          */
	    const std::string& kkTorSigma() const;

        /**
          * Kawauchi-Kojima Legendre symbol vector.
          *
          * Returns the odd p-torsion Legendre symbol vector: the invariants
          * chi^k_p of Kawauchi and Kojima, Definition 1.1, which go back to
          * Seifert. For each odd prime p dividing the order of G and each k
          * from 1 up to the largest exponent of p, the nonsingular form
          * f_(p,k) on the Z_p-vector space G_(p,k), read in Z_p via
          * 1/p |--> 1, has a determinant that is non-zero mod p. The entry is
          * the Legendre symbol of this determinant: 1 if it is a quadratic
          * residue mod p and -1 if it is not. If G_(p,k) is trivial (no
          * Z_{p^k} summands), the determinant of the empty matrix is 1, so
          * the entry is 1; this is the convention needed by Proposition 5.1
          * (split linkings) and Corollary 5.1 (hyperbolic linkings).
          *
          * Under an orientation reversal, the kth entry is multiplied by
          * (-1)^{(p-1) r^k_p / 2}.
          */
	    const std::string& kkTorLegendre() const;

      	 /**
          * Kawauchi-Kojima hyperbolicity test: true iff the form is a block
          * sum of forms with matrix ( 0 p^-k | p^-k 0 ).  Uses the criterion
          * of Corollary 5.1: every r^k_p is even, every chi^k_p equals
          * (-1)^{r^k_p (p-1)/4}, and every sigma_k is 0.
          */    	
        bool kkIsHyperbolic() const;

    	 /**
          * Kawauchi-Kojima split test: true iff G has a direct summand equal
          * to its own orthogonal complement.  Uses the criterion of
          * Proposition 5.1: as for kkIsHyperbolic(), except that each
          * sigma_k may be 0 or inf.
          */
        bool kkIsSplit() const;

         /**
          * Kawauchi-Kojima 2-torsion test: true iff 2^(k-1) f(x,x) = 0 for
          * every k and every x with 2^k x = 0 (the condition of
          * Corollary 6.1, necessary for the punctured manifold to embed in
          * S^4).  For a nonsingular form, equivalently, no sigma_k is inf.
          * This is also defined for singular forms.  Note that
          * CellularData::boolInfo(TORFORM_KKtwoTorObstruction) is its
          * negation.
          */
        bool kkTwoTor() const;

	/**
	 * The subgroup of the range generated by the image.
	 */
	AbelianGroup image() const;

	/**
	 * Determines whether or not the form is symmetric.
	 */
	bool isSymmetric() const;

	/**
	 * Determines whether or not the form is anti-symmetric.
	 */
	bool isAntiSymmetric() const;

	/**
	 *  Given a bilinear form A x B --> C and a map A' --> A, there
     *  is a natural composite A' x B --> C
	 */
	BilinearForm lCompose(const HomMarkedAbelianGroup &f) const; 
	/**
	 *  Given a bilinear form A x B --> C and a map B' --> B, there
     *  is a natural composite A x B' --> C
	 */
	BilinearForm rCompose(const HomMarkedAbelianGroup &f) const; 

	/**
	 *  Given a bilinear form A x B --> C and a map C --> C', there
     *  is a natural composite A x B --> C'
	 */
	BilinearForm postCompose(const HomMarkedAbelianGroup &f) const; 

	/**
	 * Given a map A x B --> C, there are two adjoints, 
	 *  this returns A --> Hom(B,C), the "left" adjoint. At present
     *  we use a cheap construction of this so the domain of this map
     *  will not satisfy isEqualTo(A)
	 */
	HomMarkedAbelianGroup leftAdjoint() const;

	/**
	 * Given a map A x B --> C, there are two adjoints, 
     *  this returns B --> Hom(A,C), the "right" adjoint.   
	 */
	HomMarkedAbelianGroup rightAdjoint() const;

	/**
	 * Form is a bilinear function A x B --> C, this returns A.
	 */
	const MarkedAbelianGroup& ldomain() const;
	/**
	 * Form is a bilinear function A x B --> C, this returns B.
	 */
	const MarkedAbelianGroup& rdomain() const;
	/**
	 * Form is a bilinear function A x B --> C, this returns C.
	 */
	const MarkedAbelianGroup& codomain() const;

    /**
     * TODO: maybe talk about nullity, symmetry, l/rdomain, range, etc.
     * various invariants if they make sense, etc.
     */
    void writeTextShort(std::ostream& out) const;

    /**
     * TODO: maybe talk about nullity, symmetry, l/rdomain, range, etc.
     * various invariants if they make sense, etc.
     */
    void writeTextLong(std::ostream& out) const;
};





/*@}*/

inline const SparseGrid<Integer>::Storage& BilinearForm::unreducedMap() const {
    return unreduced_.grid();
}

inline const SparseGrid<Integer>::Storage& BilinearForm::reducedMap() const {
    return reduced_.grid();
}

inline const SparseGridRing<Integer>& BilinearForm::reducedSparseGrid() const {
    return reduced_;
}

inline const MarkedAbelianGroup& BilinearForm::ldomain() const
{ return ldomain_; }
inline const MarkedAbelianGroup& BilinearForm::rdomain() const
{ return rdomain_; }
inline const MarkedAbelianGroup& BilinearForm::codomain() const
{ return codomain_; }


} // namespace regina

#endif

