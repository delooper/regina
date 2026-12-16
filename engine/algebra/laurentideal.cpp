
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


#include "algebra/laurentideal.h"
#include "maths/matrix.h"

// The algorithms in this file were originally written by Ryan Budney for
// the class SVPolynomialRing; they have been ported to use Regina's own
// Laurent<Integer> class.

namespace regina {

namespace {
    /**
     * Steps through k-element subsets of {0,...,n-1}, represented as sorted
     * vectors, in lexicographic order.  Returns false when there are no
     * more subsets of this size.
     */
    bool nextSubset(std::vector<size_t>& subset, size_t n) {
        size_t k = subset.size();
        for (size_t i = k; i-- > 0; )
            if (subset[i] < n - k + i) {
                ++subset[i];
                for (size_t j = i + 1; j < k; ++j)
                    subset[j] = subset[j - 1] + 1;
                return true;
            }
        return false;
    }

    /**
     * Calls action(subset) for every subset of {0,...,n-1} of size at least
     * 2, ordered first by size and then lexicographically.
     */
    template <typename Action>
    void forEachSubsetOfSizeTwoOrMore(size_t n, Action&& action) {
        for (size_t k = 2; k <= n; ++k) {
            std::vector<size_t> subset(k);
            for (size_t i = 0; i < k; ++i)
                subset[i] = i;
            do {
                action(subset);
            } while (nextSubset(subset, n));
        }
    }

    Laurent<Integer> monomial(const Integer& coeff, long exp) {
        return Laurent<Integer>(exp, { coeff });
    }

    /**
     * A strict weak ordering on polynomials, used to sort ideal generators.
     */
    bool idealLess(const Laurent<Integer>& a, const Laurent<Integer>& b) {
        size_t ta = countTerms(a), tb = countTerms(b);
        if (ta != tb)
            return ta < tb;
        if (width(a) != width(b))
            return width(a) < width(b);
        if (a.maxExp() != b.maxExp())
            return a.maxExp() < b.maxExp();
        Integer la = a[a.maxExp()].abs(), lb = b[b.maxExp()].abs();
        if (la != lb)
            return la < lb;
        // At this point a and b have the same exponent range.
        for (long e = a.minExp(); e <= a.maxExp(); ++e)
            if (a[e] != b[e])
                return a[e] < b[e];
        return false;
    }

    /**
     * Removes zeros, multiplies each generator by a unit so that its lowest
     * term is t^0 with positive coefficient, sorts, and removes duplicates.
     */
    void sortStep(LaurentIdeal& ideal) {
        for (auto it = ideal.begin(); it != ideal.end(); ) {
            if (it->isZero()) {
                it = ideal.erase(it);
                continue;
            }
            long lo = it->minExp();
            bool negative = ((*it)[lo] < 0);
            it->shift(-lo);
            if (negative)
                it->negate();
            ++it;
        }
        ideal.sort(idealLess);
        ideal.unique();
    }

    /**
     * Replaces all constant generators by their gcd, and removes any
     * generator that can be reduced to zero by the others.
     */
    void elementaryReductions(LaurentIdeal& ideal) {
        std::vector<Integer> constants;
        for (const auto& p : ideal)
            if (width(p) == 0)
                constants.push_back(p[p.minExp()]);
        if (constants.size() > 1)
            ideal.push_front(monomial(
                std::get<0>(gcdWithCoefficients(constants)), 0));

        ideal.reverse();
        for (auto it = ideal.begin(); it != ideal.end(); ) {
            LaurentIdeal others;
            for (auto jt = ideal.begin(); jt != ideal.end(); ++jt)
                if (jt != it)
                    others.push_back(*jt);
            Laurent<Integer> test(*it);
            if (reduceByIdeal(others, test))
                it = ideal.erase(it);
            else
                ++it;
        }
        ideal.reverse();
    }

    /**
     * The Pauer-Unterkircher algorithm.  This can be extremely slow for
     * large ideals; reduceIdeal() tries to mitigate this.
     */
    void pauerUnterkircher(LaurentIdeal& ideal, bool laurent) {
        if (ideal.size() < 2)
            return;

        while (true) {
            bool changed = false;
            std::vector<Laurent<Integer>> gens(ideal.begin(), ideal.end());

            // Combinations that kill the leading (rightmost) coefficients.
            forEachSubsetOfSizeTwoOrMore(ideal.size(),
                    [&](const std::vector<size_t>& subset) {
                std::vector<Integer> lead(subset.size());
                long maxExp = gens[0].maxExp();
                for (size_t j = 0; j < subset.size(); ++j) {
                    const auto& g = gens[subset[j]];
                    lead[j] = g[g.maxExp()];
                    if (g.maxExp() > maxExp)
                        maxExp = g.maxExp();
                }
                auto kernel = std::get<2>(gcdWithCoefficients(lead));
                Laurent<Integer> combo;
                for (size_t j = 0; j < kernel.size(); ++j) {
                    const auto& g = gens[subset[j]];
                    combo += monomial(kernel[j], maxExp - g.maxExp()) * g;
                }
                if (! reduceByIdeal(ideal, combo)) {
                    ideal.push_back(combo);
                    gens.push_back(std::move(combo));
                    changed = true;
                }
            });
            if (changed) {
                sortStep(ideal);
                elementaryReductions(ideal);
            }
            if (! laurent) {
                if (changed)
                    continue;
                return;
            }

            // Combinations that kill the trailing (leftmost) coefficients.
            forEachSubsetOfSizeTwoOrMore(ideal.size(),
                    [&](const std::vector<size_t>& subset) {
                std::vector<Integer> lead(subset.size());
                long minExp = gens[0].minExp();
                for (size_t j = 0; j < subset.size(); ++j) {
                    const auto& g = gens[subset[j]];
                    lead[j] = g[g.minExp()];
                    if (g.minExp() < minExp)
                        minExp = g.minExp();
                }
                auto kernel = std::get<2>(gcdWithCoefficients(lead));
                Laurent<Integer> combo;
                for (size_t j = 0; j < kernel.size(); ++j) {
                    const auto& g = gens[subset[j]];
                    combo += monomial(kernel[j], minExp - g.minExp()) * g;
                }
                if (! reduceByIdeal(ideal, combo)) {
                    ideal.push_back(combo);
                    gens.push_back(std::move(combo));
                    changed = true;
                }
            });
            if (! changed)
                return;
            sortStep(ideal);
            elementaryReductions(ideal);
        }
    }

    /**
     * Breaks the given generators into blocks of at most the given size.
     */
    std::list<LaurentIdeal> splitIntoBlocks(LaurentIdeal& ideal,
            size_t blockSize) {
        std::list<LaurentIdeal> blocks;
        LaurentIdeal block;
        while (! ideal.empty()) {
            block.push_back(std::move(ideal.front()));
            ideal.pop_front();
            if (block.size() >= blockSize) {
                blocks.push_back(std::move(block));
                block.clear();
            }
        }
        if (! block.empty())
            blocks.push_back(std::move(block));
        return blocks;
    }
}

size_t countTerms(const Laurent<Integer>& p) {
    if (p.isZero())
        return 0;
    size_t ans = 0;
    for (long e = p.minExp(); e <= p.maxExp(); ++e)
        if (p[e] != 0)
            ++ans;
    return ans;
}

long descartesDifference(const Laurent<Integer>& p) {
    if (p.isZero())
        return 0;
    long ans = 0;
    bool first = true;
    bool prevPos = false, prevNeg = false;
    for (long e = p.minExp(); e <= p.maxExp(); ++e) {
        if (p[e] == 0)
            continue;
        bool pos = (p[e] > 0);
        // The sign of the corresponding coefficient of p(-t):
        bool neg = ((e % 2 == 0) ? pos : ! pos);
        if (! first) {
            if (pos != prevPos)
                ++ans;
            if (neg != prevNeg)
                --ans;
        }
        first = false;
        prevPos = pos;
        prevNeg = neg;
    }
    return ans;
}

void normaliseUnit(Laurent<Integer>& p) {
    if (p.isZero())
        return;
    p.shift(-p.minExp());
    Integer valueAtOne;
    for (long e = p.minExp(); e <= p.maxExp(); ++e)
        valueAtOne += p[e];
    if (valueAtOne < 0)
        p.negate();
}

std::tuple<Integer, std::vector<Integer>, std::vector<Integer>>
        gcdWithCoefficients(const std::vector<Integer>& input) {
    size_t n = input.size();
    std::vector<Integer> coeffs(n), kernel(n);
    if (n == 1) {
        coeffs[0] = 1;
        return { input[0], std::move(coeffs), std::move(kernel) };
    }

    MatrixInt x(1, n);
    for (size_t i = 0; i < n; ++i)
        x(0, i) = input[i];
    // Afterwards, x == (original x) * r.
    MatrixInt r = x.makeSmithCoB(SNFAlgorithm::Metrical)[0];

    for (size_t i = 0; i < n; ++i)
        coeffs[i] = r(i, 0);

    // Choose the "smallest" kernel vector from columns 1..n-1 of r.
    size_t best = 1;
    Integer bestNorm;
    for (size_t j = 1; j < n; ++j) {
        Integer norm;
        for (size_t i = 0; i < n; ++i)
            norm += r(i, j) * r(i, j);
        if (j == 1 || norm < bestNorm) {
            bestNorm = norm;
            best = j;
        }
    }
    for (size_t i = 0; i < n; ++i)
        kernel[i] = r(i, best);
    return { x(0, 0), std::move(coeffs), std::move(kernel) };
}

bool reduceByIdeal(const LaurentIdeal& ideal, Laurent<Integer>& elt,
        bool laurent) {
    if (elt.isZero())
        return true;
    if (ideal.empty())
        return false;

    bool changed;
    do {
        changed = false;

        // Only generators no wider than elt are useful.
        std::vector<const Laurent<Integer>*> useful;
        for (const auto& g : ideal)
            if (width(g) <= width(elt))
                useful.push_back(&g);
        if (useful.empty())
            break;

        // Try to kill the leading (rightmost) term of elt.
        std::vector<Integer> lead(useful.size());
        for (size_t i = 0; i < lead.size(); ++i)
            lead[i] = (*useful[i])[useful[i]->maxExp()];
        auto [g, coeffs, kernel] = gcdWithCoefficients(lead);

        Integer eltLead = elt[elt.maxExp()];
        if (eltLead % g == 0) {
            changed = true;
            Integer q = eltLead.divExact(g);
            long top = elt.maxExp();
            for (size_t i = 0; i < coeffs.size(); ++i)
                elt -= monomial(q * coeffs[i], top - useful[i]->maxExp()) *
                    (*useful[i]);
        }

        // Otherwise try to kill the trailing (leftmost) term.
        if (laurent && ! changed && ! elt.isZero()) {
            for (size_t i = 0; i < lead.size(); ++i)
                lead[i] = (*useful[i])[useful[i]->minExp()];
            auto [g2, coeffs2, kernel2] = gcdWithCoefficients(lead);

            Integer eltTrail = elt[elt.minExp()];
            if (eltTrail % g2 == 0) {
                changed = true;
                Integer q = eltTrail.divExact(g2);
                long bottom = elt.minExp();
                for (size_t i = 0; i < coeffs2.size(); ++i)
                    elt -= monomial(q * coeffs2[i],
                        bottom - useful[i]->minExp()) * (*useful[i]);
            }
        }
    } while (changed && ! elt.isZero());

    return elt.isZero();
}

void reduceIdeal(LaurentIdeal& ideal, bool laurent) {
    if (ideal.size() < 2)
        return;

    // TODO: The normalisations in sortStep() assume we are working in
    // Z[t, t^-1], even if laurent is false.
    sortStep(ideal);
    elementaryReductions(ideal);
    if (ideal.size() < 2)
        return;

    // Break the ideal into blocks of manageable size, reduce each block
    // using Pauer-Unterkircher, and use each block to reduce the others.
    // Repeat with larger blocks until there is only one block left.
    size_t blockSize = 5;
    bool reachedOneBlock = false;
    std::list<LaurentIdeal> blocks = splitIntoBlocks(ideal, blockSize);

    while (true) {
        for (auto b1 = blocks.begin(); b1 != blocks.end(); ++b1) {
            pauerUnterkircher(*b1, laurent);
            for (auto b2 = blocks.begin(); b2 != blocks.end(); ) {
                if (b2 == b1) {
                    ++b2;
                    continue;
                }
                for (auto it = b2->begin(); it != b2->end(); )
                    if (reduceByIdeal(*b1, *it))
                        it = b2->erase(it);
                    else
                        ++it;
                if (b2->empty())
                    b2 = blocks.erase(b2);
                else
                    ++b2;
            }
        }

        for (auto& b : blocks)
            for (auto& p : b)
                ideal.push_back(std::move(p));
        sortStep(ideal);
        elementaryReductions(ideal);
        if (ideal.size() <= 1)
            return;

        if (blocks.size() > 1 || (blocks.size() == 1 && ! reachedOneBlock)) {
            if (blocks.size() == 1)
                reachedOneBlock = true;
            // If we are not making progress, increase the block size.
            if ((ideal.size() + blockSize - 1) / blockSize >= blocks.size())
                ++blockSize;
            blocks = splitIntoBlocks(ideal, blockSize);
            continue;
        }
        break;
    }

    elementaryReductions(ideal);
    sortStep(ideal);
}

bool isSubIdeal(const LaurentIdeal& a, const LaurentIdeal& b) {
    for (const auto& p : a) {
        Laurent<Integer> tmp(p);
        if (! reduceByIdeal(b, tmp))
            return false;
    }
    return true;
}

} // namespace regina
