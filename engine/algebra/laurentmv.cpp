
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
#include "algebra/laurentmv.h"
#include "utilities/exception.h"

namespace regina {

LaurentMV::LaurentMV(const Exponent& e, const Integer& c) : nVars_(e.size()) {
    if (! c.isZero())
        terms_.emplace(e, c);
}

bool LaurentMV::isUnit() const {
    return terms_.size() == 1 &&
        (terms_.begin()->second == 1 || terms_.begin()->second == -1);
}

Integer LaurentMV::coefficient(const Exponent& e) const {
    auto it = terms_.find(e);
    return (it == terms_.end() ? Integer() : it->second);
}

void LaurentMV::addTerm(const Exponent& e, const Integer& c) {
    if (e.size() != nVars_)
        throw InvalidArgument("LaurentMV: exponent has the wrong length");
    if (c.isZero())
        return;
    auto [it, inserted] = terms_.try_emplace(e, c);
    if (! inserted) {
        it->second += c;
        if (it->second.isZero())
            terms_.erase(it);
    }
}

LaurentMV& LaurentMV::operator += (const LaurentMV& rhs) {
    if (rhs.nVars_ != nVars_)
        throw InvalidArgument("LaurentMV: different numbers of variables");
    for (const auto& [e, c] : rhs.terms_)
        addTerm(e, c);
    return *this;
}

LaurentMV& LaurentMV::operator -= (const LaurentMV& rhs) {
    if (rhs.nVars_ != nVars_)
        throw InvalidArgument("LaurentMV: different numbers of variables");
    for (const auto& [e, c] : rhs.terms_)
        addTerm(e, -c);
    return *this;
}

LaurentMV LaurentMV::operator + (const LaurentMV& rhs) const {
    LaurentMV ans(*this);
    ans += rhs;
    return ans;
}

LaurentMV LaurentMV::operator - (const LaurentMV& rhs) const {
    LaurentMV ans(*this);
    ans -= rhs;
    return ans;
}

LaurentMV LaurentMV::operator - () const {
    LaurentMV ans(*this);
    for (auto& t : ans.terms_)
        t.second.negate();
    return ans;
}

LaurentMV LaurentMV::operator * (const LaurentMV& rhs) const {
    if (rhs.nVars_ != nVars_)
        throw InvalidArgument("LaurentMV: different numbers of variables");
    LaurentMV ans(nVars_);
    for (const auto& [e1, c1] : terms_)
        for (const auto& [e2, c2] : rhs.terms_) {
            Exponent e(nVars_);
            for (size_t i = 0; i < nVars_; ++i)
                e[i] = e1[i] + e2[i];
            ans.addTerm(e, c1 * c2);
        }
    return ans;
}

void LaurentMV::shift(const Exponent& s, int sign) {
    std::map<Exponent, Integer> next;
    for (auto& [e, c] : terms_) {
        Exponent f(e);
        for (size_t i = 0; i < nVars_; ++i)
            f[i] += s[i];
        next.emplace(std::move(f), sign < 0 ? -c : c);
    }
    terms_.swap(next);
}

LaurentMV LaurentMV::inverted() const {
    LaurentMV ans(nVars_);
    for (const auto& [e, c] : terms_) {
        Exponent f(e);
        for (auto& x : f)
            x = -x;
        ans.terms_.emplace(std::move(f), c);
    }
    return ans;
}

void LaurentMV::normalise() {
    if (terms_.empty())
        return;
    Exponent m(terms_.begin()->first);
    for (const auto& t : terms_)
        for (size_t i = 0; i < nVars_; ++i)
            m[i] = std::min(m[i], t.first[i]);
    for (auto& x : m)
        x = -x;
    shift(m, terms_.rbegin()->second < 0 ? -1 : 1);
}

bool LaurentMV::equalUpToUnits(const LaurentMV& other) const {
    LaurentMV a(*this), b(other);
    a.normalise();
    b.normalise();
    return a == b;
}

LaurentMV LaurentMV::substitute(const MatrixInt& m) const {
    if (m.columns() != nVars_)
        throw InvalidArgument("LaurentMV::substitute(): the matrix needs "
            "one column for each variable");
    LaurentMV ans(m.rows());
    for (const auto& [e, c] : terms_) {
        Exponent f(m.rows(), 0);
        for (size_t r = 0; r < m.rows(); ++r)
            for (size_t i = 0; i < nVars_; ++i)
                f[r] += m.entry(r, i).safeValue<long>() * e[i];
        ans.addTerm(f, c);
    }
    return ans;
}

std::string LaurentMV::str() const {
    if (terms_.empty())
        return "0";
    std::ostringstream out;
    bool first = true;
    for (auto it = terms_.rbegin(); it != terms_.rend(); ++it) {
        const auto& [e, c] = *it;
        bool constant = std::all_of(e.begin(), e.end(),
            [](long x) { return x == 0; });
        Integer a = c.abs();
        if (first)
            out << (c < 0 ? "-" : "");
        else
            out << (c < 0 ? " - " : " + ");
        first = false;
        if (constant || a != 1)
            out << a;
        for (size_t i = 0; i < nVars_; ++i) {
            if (e[i] == 0)
                continue;
            out << "t";
            if (nVars_ > 1)
                out << (i + 1);
            if (e[i] != 1)
                out << '^' << (e[i] < 0 ? "(" : "") << e[i]
                    << (e[i] < 0 ? ")" : "");
        }
    }
    return out.str();
}

std::ostream& operator << (std::ostream& out, const LaurentMV& p) {
    return out << p.str();
}

} // namespace regina
