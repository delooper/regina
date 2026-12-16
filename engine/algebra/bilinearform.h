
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
         * Cached Kawauchi-Kojima invariants for torsion linking forms.
         * These are computed together, on demand, by computeKK().
         */
        mutable bool kkComputed_ { false };
        mutable bool kkIsSplit_ { false };
        mutable bool kkIsHyperbolic_ { false };
        mutable bool kkTwoTorsion_ { false };
        mutable std::string kkRank_;
        mutable std::string kkSigma_;
        mutable std::string kkLegendre_;

        /**
         * Computes and caches the Kawauchi-Kojima invariants, if this
         * has not been done already.
         */
        void computeKK() const;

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
          * Kawauchi-Kojima vector describing the torsion ranks, as prime
          *  powers.
          *
          * Returns the torsion form rank vector. This is one of the three 
          * Kawauchi-Kojima invariants of a torsion linking form.  It is a 
          * notation for the prime power decomposition of the
          * torsion subgroup of H1.  Z_8 would be 2(0 0 1), Z_8 + Z_8 
          * would be 2(0 0 2).  Z_12 would be 2(0 1) 3(1), etc.  It is a 
          * list consisting of p(a b c ... ) elements, meaning the prime p
          * appears in several ways: there are a summands of Z_p, b of Z_{p^2},
          * c of Z_{p^3}, etc.  It can also be seen as the dimension over 
          * Z_(p^k) of G_(p,k) described above.   This is 
          * orientation-independent, as it only depends on H1 of the manifold. 
          */
    	const std::string& kkTorRank() const;

         /**
          * Kawauchi-Kojima sigma vector.
          *
          * Returns the 2-torsion sigma vector.  This is an object that takes
          * values in the set {0,1,2,3,4,5,6,7,inf}, i.e. Z_8 \cup {inf}.  It 
          * is only relevant if H1 has 2-torsion.  Torsion linking forms with 
          * only odd torsion are classified by the power decomposition
          * and the Legendre symbol vector.  This is the part of the 
          * classification of torsion linking forms due to Kawauchi and Kojima. 
          *
          * A characteristic element of f_(2,k) is an element q so that 
          * f_(2,k)(q,x)=f_(2,k)(x,x) for all x in G_(2,k).  It's a fact that 
          * this element exists and it is unique, so we denote it by c_(f,k).  
          *  If c_(f,k) is zero, we make the k-th element of the sigma
          * string infinity.  Otherwise, consider the function 
          * q_k : G_2 / G_2,k--> Q/Z defined
          * by q_k([x]) = 2^(k-1)f(x,x).  It's a fact that the sum 
          *
          *       GS_k := \Sum_{x in G_2/G_2,k} exp(2\pi iq_k(x))
          *
          * satisfies GS_k = |GS_k| e^{2 \pi i \sigma / 8} for some integer j. 
          * This the \sigma_k. 
          *
          * Notice that under an orientation reversal, inf is fixed, but GS_k 
          * is modified by conjugation, which on sigma is the 
          * involution 0<->0, 1<->7, 2<->6, 3<->5, 4<->4. 
          */
	    const std::string& kkTorSigma() const;

    	/**
          * Kawauchi-Kojima Legendre symbol vector
          *
          * Returns the odd p-torsion Legendre symbol vector. This is the part 
          * of the Kawauchi-Kojima classification that's due to Seifert.  If
          * G_(p,k) is a trivial group this is defined as zero, if G_(p,k) is 
          * non-trivial the idea is to think of f_(p,k) as a symmetric bilinear
          * form on G_(p,k).  Plugging in a basis for G_(p,k) you get a square 
          * matrix whose entries are elements of Z_p.  We take the Legendre 
          * symbol of the determinant of this matrix.  This is a number 
          * -1, 0 or 1.   You get 1 if the determinant is a quadratic residue 
          * mod p (i.e. if its congruent mod p to the square of a non-zero 
          * integer), 0 if its congruent to 0 mod p, and -1 otherwise, sometimes
          *  called "a quadratic non-residue mod p". We do this for all k so 
          * that Z_p^k is a subgroup of G. 
          *
          * Under an orientation reversal, at most the sign can change.  And 
          * it does so by a factor of (-1)^{(p-1)rank(G_(p,k))/2}.            
          */
	    const std::string& kkTorLegendre() const;

      	 /**
          * Kawauchi-Kojima hyperbolicity test. 
          */    	
        bool kkIsHyperbolic() const;

    	 /**
          * Kawauchi-Kojima split test.
          */
        bool kkIsSplit() const;

         /**
          * Kawauchi-Kojima 2-torsion test.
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

