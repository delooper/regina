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
#include <cmath>
#include <cstdint>
#include <numbers>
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
    const auto& e = two.exponents;
    const size_t r = e.size();
    const unsigned long m = e.back();
    if (m > maxSigmaExponent)
        throw UnsolvedCase("TorsionLinkingForm: the 2-primary exponent is "
            "too large for the Gauss sum computation");

    // Every f(x,x) lies in 2^-m Z / Z.  Let A = 2^m f (an integer matrix
    // mod 2^m), and tally n(x) = x^T A x mod 2^m over all x in G_2.
    // Arithmetic is in uint64_t: wrapping mod 2^64 is harmless, since we
    // only ever need values mod 2^m.
    const uint64_t mod = uint64_t(1) << m;
    const uint64_t mask = mod - 1;
    std::vector<uint64_t> A(r * r);
    for (size_t i = 0; i < r; ++i)
        for (size_t j = 0; j < r; ++j)
            A[i * r + j] = (Rational(Integer(mod)) * two.gram(i, j)).
                numerator().safeValue<unsigned long>() & mask;

    std::vector<uint64_t> count(mod, 0);
    std::vector<uint64_t> x(r, 0);
    std::vector<uint64_t> Ax(r, 0); // A x, mod 2^m
    uint64_t q = 0; // x^T A x, mod 2^m
    while (true) {
        ++count[q & mask];
        // Step x like an odometer, updating q and Ax incrementally.
        size_t j = 0;
        for ( ; j < r; ++j) {
            if (x[j] + 1 < (uint64_t(1) << e[j])) {
                // x -> x + e_j
                q += 2 * Ax[j] + A[j * r + j];
                for (size_t i = 0; i < r; ++i)
                    Ax[i] += A[i * r + j];
                ++x[j];
                break;
            }
            // x -> x - c e_j, where c = x[j]
            uint64_t c = x[j];
            q += c * c * A[j * r + j] - 2 * c * Ax[j];
            for (size_t i = 0; i < r; ++i)
                Ax[i] -= c * A[i * r + j];
            x[j] = 0;
        }
        if (j == r)
            break;
    }

    // Kawauchi-Kojima sum over G_2 / G_2^k; we sum over all of G_2.
    // The map x0 -> 2^(k-1) f(x0,x0) is a homomorphism on G_2^k, equal to
    // f~^k(c_k, [x0]) for the characteristic element c_k.  So our sum is
    // |G_2^k| times theirs if c_k = 0, and exactly 0 if c_k != 0.
    //
    // We work in Z[zeta] with zeta = exp(2 pi i / 2^M), M = max(m, 3), with
    // basis 1, zeta, ..., zeta^(H-1) where H = 2^(M-1) (since zeta^H = -1).
    const unsigned long M = std::max<unsigned long>(m, 3);
    const uint64_t full = uint64_t(1) << M;
    const uint64_t H = full / 2;
    const uint64_t scale = uint64_t(1) << (M - m);
    std::vector<LargeInteger> ans;
    std::vector<int64_t> sum(H), rot(H);
    for (unsigned long k = 1; k <= m; ++k) {
        std::fill(sum.begin(), sum.end(), 0);
        for (uint64_t v = 0; v < mod; ++v) {
            if (! count[v])
                continue;
            uint64_t exp = ((v << (k - 1)) * scale) & (full - 1);
            if (exp < H)
                sum[exp] += static_cast<int64_t>(count[v]);
            else
                sum[exp - H] -= static_cast<int64_t>(count[v]);
        }
        if (std::all_of(sum.begin(), sum.end(),
                [](int64_t c) { return c == 0; })) {
            ans.push_back(LargeInteger::infinity);
            continue;
        }
        // The sum is |S| zeta_8^sigma for a unique sigma mod 8 (Corollary
        // 2.1).  Find the s for which S zeta_8^-s is real and positive.
        // Reality is tested exactly: in our basis, conj(zeta^j) =
        // -zeta^(H-j) for 0 < j < H.  The sign of the resulting real number
        // is then read off numerically; its absolute value is at least 1,
        // whereas the rounding error is many orders of magnitude smaller.
        bool found = false;
        for (unsigned s = 0; s < 8 && ! found; ++s) {
            uint64_t shift = (full - s * (full / 8)) & (full - 1);
            std::fill(rot.begin(), rot.end(), 0);
            for (uint64_t j = 0; j < H; ++j) {
                uint64_t t = (j + shift) & (full - 1);
                if (t < H)
                    rot[t] += sum[j];
                else
                    rot[t - H] -= sum[j];
            }
            bool real = true;
            for (uint64_t j = 1; j < H && real; ++j)
                if (rot[j] != -rot[H - j])
                    real = false;
            if (! real)
                continue;
            long double val = rot[0];
            for (uint64_t j = 1; j < H; ++j)
                val += rot[j] * std::cos(std::numbers::pi_v<long double> *
                    j / H);
            if (val > 0) {
                ans.push_back(LargeInteger(long(s)));
                found = true;
            }
        }
        if (! found)
            throw ImpossibleScenario("TorsionLinkingForm: a non-zero Gauss "
                "sum is not a positive multiple of an 8th root of unity");
    }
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
