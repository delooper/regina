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

#include <algorithm>
#include <sstream>
#include <tuple>
#include "algebra/torsionlinkingform.h"
#include "maths/primes.h"
#include "utilities/exception.h"

namespace regina {

namespace {

/**
 * Returns the representative of r mod 1 in [0,1), in canonical form.
 */
Rational modOne(const Rational& r) {
    Integer num = r.numerator();
    Integer den = r.denominator();
    Integer rem = num.divisionAlg(den).second; // 0 <= rem < den
    if (rem.isZero())
        return Rational();
    // gcd(rem, den) = gcd(num, den) = 1, as Rational's constructor needs.
    return Rational(rem, den);
}

/**
 * Is the given rational an integer?
 */
bool isInteger(const Rational& r) {
    return r.denominator() == 1;
}

/**
 * Writes a list of the form 2(0 0 1) 3(1), or the given text if empty.
 */
template <typename Vec>
std::string primeListString(const Vec& v, const char* ifEmpty) {
    if (v.empty())
        return ifEmpty;
    std::ostringstream out;
    for (size_t i = 0; i < v.size(); ++i) {
        if (i > 0)
            out << ' ';
        out << v[i].first << '(';
        for (size_t j = 0; j < v[i].second.size(); ++j) {
            if (j > 0)
                out << ' ';
            out << v[i].second[j];
        }
        out << ')';
    }
    return out.str();
}

/**
 * Is the pairing with the given generator orders and Gram matrix
 * nonsingular?  With respect to the dual basis of Hom(G, Q/Z), the
 * adjoint G -> Hom(G, Q/Z) sends e_i to the row (orders[j] f(e_i,e_j))_j,
 * read modulo the orders.  It is an isomorphism iff these rows together
 * with the rows of diag(orders) span Z^n.
 */
bool nonsingular(const std::vector<Integer>& orders,
        const Matrix<Rational>& gram) {
    const size_t n = orders.size();
    if (n == 0)
        return true;
    MatrixInt span(2 * n, n);
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < n; ++j)
            span(i, j) = (Rational(orders[j]) * gram(i, j)).numerator();
        span(n + i, i) = orders[i];
    }
    span.makeSmith();
    for (size_t i = 0; i < n; ++i)
        if (span(i, i) != 1 && span(i, i) != -1)
            return false;
    return true;
}

} // anonymous namespace

TorsionLinkingForm::TorsionLinkingForm(std::vector<Integer> orders,
        Matrix<Rational> gram) :
        orders_(std::move(orders)), gram_(std::move(gram)),
        nonsingular_(true), kkTwoTorsion_(true) {
    const size_t n = orders_.size();
    if (gram_.rows() != n || gram_.columns() != n)
        throw InvalidArgument("TorsionLinkingForm: the Gram matrix must be "
            "square, with one row for each generator");
    for (const Integer& o : orders_)
        if (o <= 0)
            throw InvalidArgument("TorsionLinkingForm: the orders of the "
                "generators must be positive");
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j) {
            if (! isInteger(Rational(orders_[i]) * gram_(i, j)))
                throw InvalidArgument("TorsionLinkingForm: orders[i] * "
                    "gram(i, j) must be an integer for all i, j");
            if (! isInteger(gram_(i, j) - gram_(j, i)))
                throw InvalidArgument("TorsionLinkingForm: the Gram matrix "
                    "must be symmetric mod 1");
        }

    // Split into generators of prime power order: each prime power
    // summand p^a of Z_(orders[i]) is generated by (orders[i] / p^a) e_i.
    // Collect (prime, exponent, source generator, multiplier), and sort by
    // prime and then exponent.
    std::vector<std::tuple<Integer, unsigned long, size_t, Integer>> gens;
    for (size_t i = 0; i < n; ++i) {
        if (orders_[i] == 1)
            continue;
        for (const auto& [p, a] : Primes::primePowerDecomp(orders_[i])) {
            Integer pa = p;
            pa.raiseToPower(a);
            gens.emplace_back(p, a, i, orders_[i].divExact(pa));
        }
    }
    std::stable_sort(gens.begin(), gens.end(),
        [](const auto& x, const auto& y) {
            return std::tie(std::get<0>(x), std::get<1>(x)) <
                std::tie(std::get<0>(y), std::get<1>(y));
        });

    for (size_t start = 0; start < gens.size(); ) {
        size_t end = start;
        while (end < gens.size() && std::get<0>(gens[end]) ==
                std::get<0>(gens[start]))
            ++end;

        Primary prim;
        prim.prime = std::get<0>(gens[start]);
        prim.gram = Matrix<Rational>(end - start, end - start);
        for (size_t i = start; i < end; ++i) {
            prim.exponents.push_back(std::get<1>(gens[i]));
            for (size_t j = start; j < end; ++j)
                prim.gram(i - start, j - start) = modOne(
                    Rational(std::get<3>(gens[i]) * std::get<3>(gens[j])) *
                    gram_(std::get<2>(gens[i]), std::get<2>(gens[j])));
        }
        // The primary parts are orthogonal (f(x,y) is killed by coprime
        // orders), so f is nonsingular iff every primary part is.
        std::vector<Integer> primOrders;
        for (unsigned long a : prim.exponents) {
            Integer pa = prim.prime;
            pa.raiseToPower(a);
            primOrders.push_back(std::move(pa));
        }
        prim.nonsingular = nonsingular(primOrders, prim.gram);
        if (! prim.nonsingular)
            nonsingular_ = false;
        primary_.push_back(std::move(prim));
        start = end;
    }

    for (const Primary& prim : primary_) {
        const Integer& p = prim.prime;
        const auto& e = prim.exponents;
        unsigned long m = e.back();

        // Rank vector.
        std::vector<unsigned long> r(m, 0);
        for (unsigned long k : e)
            ++r[k - 1];

        if (p == 2) {
            // Corollary 6.1.  The function x -> 2^(k-1) f(x,x) is a
            // homomorphism on the elements killed by 2^k, so it is enough
            // to test generators; and for a generator of order 2^a <= 2^k
            // the value is 2^(k-a) times its value at k = a.
            for (size_t i = 0; i < e.size(); ++i) {
                Integer pow = 2;
                pow.raiseToPower(e[i] - 1);
                if (! isInteger(Rational(pow) * prim.gram(i, i)))
                    kkTwoTorsion_ = false;
            }
        } else if (! prim.nonsingular) {
            // chi is undefined; record 0 (the symbol of a singular
            // determinant) for every k.
            legendre_.emplace_back(p, std::vector<int>(m, 0));
        } else {
            // Legendre symbols of det f~^k (Definition 1.1).  The
            // generators of order p^k give a basis for G~_p^k, and
            // p^k f(e_i, e_j) is the matrix of f~^k read in Z_p.
            std::vector<int> chi;
            size_t pos = 0;
            for (unsigned long k = 1; k <= m; ++k) {
                MatrixInt block(r[k - 1], r[k - 1]);
                Integer pk = p;
                pk.raiseToPower(k);
                for (size_t i = 0; i < r[k - 1]; ++i)
                    for (size_t j = 0; j < r[k - 1]; ++j)
                        block(i, j) = (Rational(pk) *
                            prim.gram(pos + i, pos + j)).numerator();
                chi.push_back(block.det().legendre(p));
                pos += r[k - 1];
            }
            legendre_.emplace_back(p, std::move(chi));
        }
        rank_.emplace_back(p, std::move(r));
    }

    rankString_ = primeListString(rank_, "no torsion");
    legendreString_ = primeListString(legendre_, "no odd p-torsion");
}

std::vector<LargeInteger> TorsionLinkingForm::computeSigma(
        const Primary& two) const {
    // Split G_2 into orthogonal blocks of rank 1 or 2, and add up each
    // block's contribution to each Gauss sum.  See sigmaVector() for the
    // outline; the proofs are in the comments below.
    //
    // Throughout, gens[i] has order 2^exp[i], and g(i, j) is the pairing
    // of gens[i] with gens[j], in [0,1).  We never store the generators
    // themselves, only their Gram matrix, which we update as we go.
    const unsigned long m = two.exponents.back();
    std::vector<unsigned long> exp = two.exponents;
    Matrix<Rational> g = two.gram;

    // The contributions so far: sigma[k-1] for k = 1, ..., m, and whether
    // sigma_k is already known to be infinite.
    std::vector<unsigned long> sigma(m, 0);
    std::vector<bool> infinite(m, false);

    // Returns 2^a * x as an integer, reduced mod 2^a.
    auto scaled = [](const Rational& x, const Integer& pa) {
        Integer v = (Rational(pa) * x).numerator();
        return v.divisionAlg(pa).second;
    };
    auto isOdd = [](const Integer& v) {
        return v.divisionAlg(2).second == 1;
    };

    while (! exp.empty()) {
        const size_t r = exp.size();
        // All generators of the largest order 2^a come last, since the
        // exponents are sorted.  Call this set T.
        const unsigned long a = exp.back();
        Integer pa = 2;
        pa.raiseToPower(a);
        size_t tStart = r;
        while (tStart > 0 && exp[tStart - 1] == a)
            --tStart;

        // The matrix 2^a g(i, j) mod 2 on T is f~^a, which is nonsingular
        // (otherwise 2^(a-1) times a kernel vector would lie in the radical
        // of the form).  So either some diagonal entry is odd, or (since a
        // symmetric matrix over Z_2 with zero diagonal and non-zero
        // determinant is non-zero) some off-diagonal entry is odd.
        std::vector<size_t> block;
        for (size_t i = tStart; i < r && block.empty(); ++i)
            if (isOdd(scaled(g(i, i), pa)))
                block = { i };
        for (size_t i = tStart; i < r && block.empty(); ++i)
            for (size_t j = i + 1; j < r && block.empty(); ++j)
                if (isOdd(scaled(g(i, j), pa)))
                    block = { i, j };
        if (block.empty())
            throw ImpossibleScenario("TorsionLinkingForm: the top level of "
                "a nonsingular 2-primary form is singular mod 2");

        // For each other generator e, find the multiples of the block
        // generators to subtract from e so that e becomes orthogonal to
        // the block.  Since 2^a g(e, x) is divisible by 2^(a - exp(e)), so
        // are these multiples, and so e keeps its order; the new
        // generators are a unitriangular change of basis, and so they are
        // still a basis of a direct sum decomposition.
        std::vector<std::vector<Integer>> mult(r);
        if (block.size() == 1) {
            const size_t x = block[0];
            Integer u = scaled(g(x, x), pa);
            Integer uInv = std::get<1>(u.gcdWithCoeffs(pa));

            // The block <u/2^a>.  Its Gauss sum for k is
            // 2^(a-b) G_b(u) with b = a - k + 1: this is 2^a for b <= 0,
            // zero for b = 1, a positive multiple of 1 + i^u for even
            // b >= 2, and a positive multiple of zeta_8^u for odd b >= 3.
            const long u8 = u.divisionAlg(8).second.safeValue<long>();
            for (unsigned long k = 1; k <= std::min(a, m); ++k) {
                if (k == a)
                    infinite[k - 1] = true;
                else if ((a - k + 1) % 2 == 1)
                    sigma[k - 1] += u8;
                else
                    sigma[k - 1] += (u8 % 4 == 1 ? 1 : 7);
            }

            for (size_t l = 0; l < r; ++l)
                if (l != x)
                    mult[l] = { (scaled(g(l, x), pa) * uInv).divisionAlg(
                        pa).second };
        } else {
            const size_t x = block[0], y = block[1];
            Integer al = scaled(g(x, x), pa);
            Integer be = scaled(g(x, y), pa);
            Integer ga = scaled(g(y, y), pa);
            Integer det = al * ga - be * be;
            Integer detInv = std::get<1>(det.gcdWithCoeffs(pa));

            // The block 2^-a (al be | be ga) with al, ga even and be odd.
            // Write Q = (al/2) x^2 + be xy + (ga/2) y^2.  Its Gauss sum for
            // k is a positive multiple of T_c, c = a - k, where T_0 = 1 and
            // T_c = 4 T_(c-2) (substitute x = w + 2^(c-1) s and sum over s),
            // and T_1 = -2 if al/2 and ga/2 are both odd, +2 otherwise.
            // So the block adds 4 to sigma_k when c is odd and positive and
            // al = ga = 2 mod 4, and nothing otherwise.
            bool e1 = (al.divisionAlg(4).second == 2 &&
                ga.divisionAlg(4).second == 2);
            if (e1)
                for (unsigned long k = 1; k < a; ++k)
                    if ((a - k) % 2 == 1)
                        sigma[k - 1] += 4;

            for (size_t l = 0; l < r; ++l)
                if (l != x && l != y) {
                    // Solve (al be | be ga) (s, t) = (p, q) mod 2^a.
                    Integer p = scaled(g(l, x), pa);
                    Integer q = scaled(g(l, y), pa);
                    Integer s = ((ga * p - be * q) * detInv).divisionAlg(
                        pa).second;
                    Integer t = ((al * q - be * p) * detInv).divisionAlg(
                        pa).second;
                    mult[l] = { s, t };
                }
        }

        // Replace each other generator e_l by e_l - sum mult[l][i] block[i],
        // updating the Gram matrix, and drop the block.
        auto pairWithBlock = [&](size_t l, size_t other) {
            // g(e_l', e_other) before e_other is replaced.
            Rational ans = g(l, other);
            for (size_t i = 0; i < block.size(); ++i)
                ans -= Rational(mult[l][i]) * g(block[i], other);
            return ans;
        };
        std::vector<size_t> keep;
        for (size_t l = 0; l < r; ++l)
            if (std::find(block.begin(), block.end(), l) == block.end())
                keep.push_back(l);
        Matrix<Rational> next(keep.size(), keep.size());
        for (size_t i = 0; i < keep.size(); ++i)
            for (size_t j = i; j < keep.size(); ++j) {
                // f(e_i', e_j') = f(e_i', e_j) - sum_b mult[j][b] f(e_i', b),
                // and each f(e_i', b) is 0 mod 1 for b in the block.
                Rational v = modOne(pairWithBlock(keep[i], keep[j]));
                next(i, j) = next(j, i) = v;
            }
        std::vector<unsigned long> nextExp;
        for (size_t l : keep)
            nextExp.push_back(exp[l]);
        exp.swap(nextExp);
        g.swap(next);
    }

    std::vector<LargeInteger> ans;
    for (unsigned long k = 1; k <= m; ++k)
        ans.push_back(infinite[k - 1] ? LargeInteger::infinity :
            LargeInteger(long(sigma[k - 1] % 8)));
    return ans;
}

const std::vector<LargeInteger>& TorsionLinkingForm::sigmaVector() const {
    if (! isNonsingular(2))
        throw FailedPrecondition("TorsionLinkingForm: the sigma vector is "
            "only defined when the 2-primary part is nonsingular");
    if (! sigma_) {
        if (! primary_.empty() && primary_.front().prime == 2)
            sigma_ = computeSigma(primary_.front());
        else
            sigma_.emplace();
    }
    return *sigma_;
}

const std::string& TorsionLinkingForm::sigmaString() const {
    if (! sigmaString_ && ! isNonsingular(2))
        sigmaString_ = "2-primary part is singular";
    if (! sigmaString_) {
        const auto& s = sigmaVector();
        if (s.empty())
            sigmaString_ = "no 2-torsion";
        else {
            std::ostringstream out;
            for (size_t i = 0; i < s.size(); ++i) {
                if (i > 0)
                    out << ' ';
                if (s[i].isInfinite())
                    out << "inf";
                else
                    out << s[i];
            }
            sigmaString_ = out.str();
        }
    }
    return *sigmaString_;
}

bool TorsionLinkingForm::isSplit() const {
    if (! nonsingular_)
        return false;
    // Proposition 5.1: all ranks even, and chi^k_p = (-1)^(r (p-1)/4).
    for (const auto& [p, r] : rank_)
        for (unsigned long rk : r)
            if (rk % 2)
                return false;
    // rank_ and legendre_ list the same odd primes in the same order.
    size_t ri = (! rank_.empty() && rank_.front().first == 2 ? 1 : 0);
    for (const auto& [p, chi] : legendre_) {
        const auto& r = rank_[ri++].second;
        for (size_t k = 0; k < chi.size(); ++k) {
            // r[k] is even, so r[k] (p-1) / 4 = (r[k]/2) ((p-1)/2).
            bool negative = ((r[k] / 2) % 2 == 1) &&
                ((p - 1) / 2) % 2 == 1;
            if (chi[k] != (negative ? -1 : 1))
                return false;
        }
    }
    for (const LargeInteger& s : sigmaVector())
        if (! (s.isInfinite() || s == 0))
            return false;
    return true;
}

bool TorsionLinkingForm::isHyperbolic() const {
    // Corollary 5.1: as for split, but sigma_k = 0 for all k.
    if (! isSplit())
        return false;
    for (const LargeInteger& s : sigmaVector())
        if (s != 0)
            return false;
    return true;
}

TorsionLinkingForm TorsionLinkingForm::reverse() const {
    Matrix<Rational> neg(gram_.rows(), gram_.columns());
    for (size_t i = 0; i < gram_.rows(); ++i)
        for (size_t j = 0; j < gram_.columns(); ++j)
            neg(i, j) = -gram_(i, j);
    return TorsionLinkingForm(orders_, std::move(neg));
}

bool TorsionLinkingForm::isNonsingular(const Integer& p) const {
    for (const Primary& prim : primary_)
        if (prim.prime == p)
            return prim.nonsingular;
    return true;
}

bool TorsionLinkingForm::operator == (const TorsionLinkingForm& rhs) const {
    if (! (nonsingular_ && rhs.nonsingular_))
        throw FailedPrecondition("TorsionLinkingForm: isomorphism can only "
            "be tested for nonsingular forms");
    return rank_ == rhs.rank_ && legendre_ == rhs.legendre_ &&
        sigmaVector() == rhs.sigmaVector();
}

void TorsionLinkingForm::writeTextShort(std::ostream& out) const {
    out << "Torsion linking form: ranks " << rankString_
        << ", sigma " << sigmaString()
        << ", Legendre " << legendreString_;
}

} // namespace regina
