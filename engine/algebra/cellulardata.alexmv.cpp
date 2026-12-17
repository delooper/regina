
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

/*
 * Multivariable Alexander polynomials.
 *
 * The DUAL_coord chain complex carries, for each incidence between a dual
 * 2-cell and a dual 1-cell, the element of pi_1 by which the lift of the
 * 1-cell is translated (the "wordle").  Abelianising and projecting to
 * H_1 / torsion = Z^mu gives a monomial t^v.  After collapsing the maximal
 * tree in the dual 1-skeleton, the boundary map C_2 -> C_1 of the
 * universal free abelian cover is a matrix A over
 * Lambda = Z[t_1^±1, ..., t_mu^±1]: one row for each dual 1-cell not in
 * the tree (a generator of pi_1) and one column for each dual 2-cell.
 * This presents the Alexander module of the pair H_1(X~, p~) (essentially
 * the Fox Jacobian of the presentation of pi_1).
 *
 * The Alexander polynomial is the gcd of the first elementary ideal of
 * A, i.e. of its (g-1) x (g-1) minors where g is the number of rows.  For
 * mu = 1 this is the usual Alexander polynomial of the H_1(X~) module.
 *
 * Determinants and gcds over Z[t_1, ..., t_mu] use FLINT's fmpz_mpoly.
 */

#include <algorithm>
#include <memory>
#include <flint/fmpz.h>
#include <flint/fmpz_mpoly.h>

#include "algebra/cellulardata.h"
#include "algebra/grouppresentation.h"
#include "algebra/laurentmv.h"
#include "algebra/groebner.h"
#include "algebra/markedabeliangroup.h"
#include "triangulation/dim3.h"
#include "triangulation/dim4.h"
#include "utilities/exception.h"

namespace regina {

namespace {

using Mat = std::vector<std::vector<LaurentMV>>;

/**
 * RAII wrappers for FLINT objects.
 */
struct Ctx {
    fmpz_mpoly_ctx_t ctx;
    explicit Ctx(slong n) { fmpz_mpoly_ctx_init(ctx, n, ORD_LEX); }
    ~Ctx() { fmpz_mpoly_ctx_clear(ctx); }
    Ctx(const Ctx&) = delete;
    Ctx& operator = (const Ctx&) = delete;
};

struct Poly {
    fmpz_mpoly_t p;
    const Ctx* c;
    explicit Poly(const Ctx& ctx) : c(&ctx) { fmpz_mpoly_init(p, c->ctx); }
    Poly(const Poly& o) : c(o.c) {
        fmpz_mpoly_init(p, c->ctx);
        fmpz_mpoly_set(p, o.p, c->ctx);
    }
    Poly& operator = (const Poly& o) {
        fmpz_mpoly_set(p, o.p, c->ctx);
        return *this;
    }
    ~Poly() { fmpz_mpoly_clear(p, c->ctx); }
    bool isZero() const { return fmpz_mpoly_is_zero(p, c->ctx); }
};

void toFmpz(fmpz_t f, const Integer& x) {
    if (x.isNative())
        fmpz_set_si(f, x.longValue());
    else
        fmpz_set_mpz(f, x.rawData());
}

Integer fromFmpz(const fmpz_t f) {
    mpz_t z;
    mpz_init(z);
    fmpz_get_mpz(z, f);
    Integer ans;
    ans.setRaw(z);
    mpz_clear(z);
    ans.tryReduce();
    return ans;
}

/**
 * Converts p, all of whose exponents must be non-negative.
 */
Poly toFlint(const LaurentMV& p, const Ctx& ctx) {
    Poly ans(ctx);
    size_t n = p.countVariables();
    std::vector<ulong> e(n);
    fmpz_t c;
    fmpz_init(c);
    for (const auto& [exp, coeff] : p.terms()) {
        for (size_t i = 0; i < n; ++i) {
            if (exp[i] < 0)
                throw ImpossibleScenario("alexanderPolynomial(): negative "
                    "exponent after shifting");
            e[i] = exp[i];
        }
        toFmpz(c, coeff);
        fmpz_mpoly_set_coeff_fmpz_ui(ans.p, c, e.data(), ctx.ctx);
    }
    fmpz_clear(c);
    return ans;
}

LaurentMV fromFlint(const Poly& p, size_t n) {
    LaurentMV ans(n);
    slong len = fmpz_mpoly_length(p.p, p.c->ctx);
    std::vector<slong> e(n);
    fmpz_t c;
    fmpz_init(c);
    for (slong i = 0; i < len; ++i) {
        fmpz_mpoly_get_term_coeff_fmpz(c, p.p, i, p.c->ctx);
        fmpz_mpoly_get_term_exp_si(e.data(), p.p, i, p.c->ctx);
        ans.addTerm(LaurentMV::Exponent(e.begin(), e.end()), fromFmpz(c));
    }
    fmpz_clear(c);
    return ans;
}

/**
 * The determinant of a square matrix by fraction-free (Bareiss)
 * elimination.  The matrix is destroyed.
 */
Poly determinant(std::vector<std::vector<Poly>>& a, const Ctx& ctx) {
    size_t n = a.size();
    Poly one(ctx);
    fmpz_mpoly_one(one.p, ctx.ctx);
    if (n == 0)
        return one;
    Poly prev(one);
    bool negate = false;
    Poly t1(ctx), t2(ctx);
    for (size_t k = 0; k + 1 < n; ++k) {
        if (a[k][k].isZero()) {
            size_t r = k + 1;
            while (r < n && a[r][k].isZero())
                ++r;
            if (r == n)
                return Poly(ctx);
            std::swap(a[r], a[k]);
            negate = ! negate;
        }
        for (size_t i = k + 1; i < n; ++i) {
            for (size_t j = k + 1; j < n; ++j) {
                fmpz_mpoly_mul(t1.p, a[i][j].p, a[k][k].p, ctx.ctx);
                fmpz_mpoly_mul(t2.p, a[i][k].p, a[k][j].p, ctx.ctx);
                fmpz_mpoly_sub(t1.p, t1.p, t2.p, ctx.ctx);
                if (! fmpz_mpoly_divides(a[i][j].p, t1.p, prev.p, ctx.ctx))
                    throw ImpossibleScenario("alexanderPolynomial(): "
                        "inexact Bareiss division");
            }
        }
        prev = a[k][k];
    }
    Poly ans(a[n - 1][n - 1]);
    if (negate)
        fmpz_mpoly_neg(ans.p, ans.p, ctx.ctx);
    return ans;
}

/**
 * Removes the row and column of each unit entry, replacing the rest of
 * the matrix by its Schur complement.  This does not change the module
 * presented, and so does not change its elementary ideals.  Also removes
 * zero columns.
 */
void eliminateUnits(Mat& m) {
    while (true) {
        size_t rows = m.size();
        size_t cols = (rows ? m[0].size() : 0);
        size_t pr = rows, pc = cols;
        for (size_t i = 0; i < rows && pr == rows; ++i)
            for (size_t j = 0; j < cols; ++j)
                if (m[i][j].isUnit()) {
                    pr = i;
                    pc = j;
                    break;
                }
        if (pr == rows)
            break;
        // The inverse of the unit c t^e is c t^-e.
        const auto& [e, c] = *m[pr][pc].terms().begin();
        LaurentMV::Exponent neg(e);
        for (auto& x : neg)
            x = -x;
        LaurentMV inv(neg, c);
        Mat next;
        for (size_t i = 0; i < rows; ++i) {
            if (i == pr)
                continue;
            std::vector<LaurentMV> row;
            LaurentMV f = m[i][pc] * inv;
            for (size_t j = 0; j < cols; ++j) {
                if (j == pc)
                    continue;
                if (f.isZero())
                    row.push_back(m[i][j]);
                else
                    row.push_back(m[i][j] - f * m[pr][j]);
            }
            next.push_back(std::move(row));
        }
        m.swap(next);
    }
    // remove zero columns
    if (m.empty())
        return;
    size_t cols = m[0].size();
    std::vector<bool> keep(cols, false);
    for (const auto& row : m)
        for (size_t j = 0; j < cols; ++j)
            if (! row[j].isZero())
                keep[j] = true;
    for (auto& row : m) {
        std::vector<LaurentMV> r;
        for (size_t j = 0; j < cols; ++j)
            if (keep[j])
                r.push_back(std::move(row[j]));
        row.swap(r);
    }
}

/**
 * Multiplies each column and then each row by a monomial so that every
 * exponent is non-negative and each variable attains exponent zero in
 * every non-zero column.  Minors change only by units.
 */
void shiftToPolynomials(Mat& m, size_t n) {
    if (m.empty())
        return;
    size_t rows = m.size(), cols = m[0].size();
    auto shiftBy = [&](auto&& cells) {
        LaurentMV::Exponent lo;
        bool any = false;
        for (LaurentMV* p : cells)
            for (const auto& t : p->terms()) {
                if (! any) {
                    lo = t.first;
                    any = true;
                } else
                    for (size_t i = 0; i < n; ++i)
                        lo[i] = std::min(lo[i], t.first[i]);
            }
        if (! any)
            return;
        for (auto& x : lo)
            x = -x;
        for (LaurentMV* p : cells)
            p->shift(lo);
    };
    for (size_t j = 0; j < cols; ++j) {
        std::vector<LaurentMV*> c;
        for (size_t i = 0; i < rows; ++i)
            c.push_back(&m[i][j]);
        shiftBy(c);
    }
    for (size_t i = 0; i < rows; ++i) {
        std::vector<LaurentMV*> r;
        for (size_t j = 0; j < cols; ++j)
            r.push_back(&m[i][j]);
        shiftBy(r);
    }
}

} // anonymous namespace

const CellularData::AlexanderMatrixData& CellularData::alexanderMatrixData()
        const {
    if (alexanderMatrixCache)
        return *alexanderMatrixCache;

    // This abelianisation is nearly all the cost of the Alexander
    // routines, which is why the result is cached.
    const GroupPresentation* pi1 = groupPresentation(
        GroupPresLocator(whole_manifold, 0));
    MarkedAbelianGroup pi1Ab(pi1->markedAbelianisation());
    auto cache = std::make_unique<AlexanderMatrixData>();
    cache->mu = pi1Ab.rank();
    if (cache->mu == 0) {
        alexanderMatrixCache = std::move(cache);
        return *alexanderMatrixCache;
    }
    size_t mu = cache->mu;
    size_t ifc = pi1Ab.countInvariantFactors();

    // The dual 1-cells in the maximal tree, in DUAL_coord indexing.
    std::vector<unsigned long> tree;
    for (unsigned long i : maxTreeStd) {
        if (tri3) {
            const Face<3, 2>* f = tri3->triangle(nicIx[2][i]);
            if (! f->isBoundary())
                tree.push_back(dcIxLookup(f));
        } else {
            const Face<4, 3>* f = tri4->tetrahedron(nicIx[3][i]);
            if (! f->isBoundary())
                tree.push_back(dcIxLookup(f));
        }
    }
    std::sort(tree.begin(), tree.end());
    // We need the tree to span the dual 1-skeleton, so that one dual
    // 0-cell remains.  (The maximal tree is built with priority to the
    // boundary, but in every case we have seen its interior part still
    // spans; if not, refuse rather than give a wrong answer.)
    if (tree.size() + 1 != numDualCells[0])
        throw ImpossibleScenario("alexanderMatrix(): the maximal tree does "
            "not span the interior dual 1-skeleton");
    auto inTree = [&](unsigned long c) {
        return std::binary_search(tree.begin(), tree.end(), c);
    };
    auto rowOf = [&](unsigned long c) {
        return c - (std::lower_bound(tree.begin(), tree.end(), c) -
            tree.begin());
    };

    size_t gens = numDualCells[1] - tree.size();
    size_t rels = numDualCells[2];
    std::vector<std::vector<LaurentMV>> ans(gens,
        std::vector<LaurentMV>(rels, LaurentMV(mu)));

    const ccMapType& cc = *genCC.at(ChainComplexLocator(2, DUAL_coord));
    for (const auto& [idx, data] : cc.grid()) {
        if (inTree(data.cellNo))
            continue;
        Vector<Integer> ab(pi1->countGenerators());
        for (const auto& t : data.trans.terms())
            ab[t.generator] += t.exponent;
        Vector<Integer> snf = pi1Ab.snfRep(ab);
        LaurentMV::Exponent e(mu);
        for (size_t i = 0; i < mu; ++i)
            e[i] = snf[ifc + i].safeValue<long>();
        ans[rowOf(data.cellNo)][idx.entry(0)].addTerm(e, Integer(data.sig));
    }
    cache->matrix = std::move(ans);
    alexanderMatrixCache = std::move(cache);
    return *alexanderMatrixCache;
}

std::vector<std::vector<LaurentMV>> CellularData::alexanderMatrix() const {
    const AlexanderMatrixData& cache = alexanderMatrixData();
    if (cache.mu == 0)
        throw FailedPrecondition("alexanderMatrix(): H_1 is finite");
    return cache.matrix;
}

LaurentMV CellularData::alexanderPolynomial() const {
    Mat m = alexanderMatrix();
    size_t mu = alexanderMatrixData().mu;

    eliminateUnits(m);
    size_t g = m.size();
    if (g <= 1)
        return LaurentMV(LaurentMV::Exponent(mu, 0), Integer(1));
    size_t r = m[0].size();
    if (r < g - 1)
        return LaurentMV(mu);
    shiftToPolynomials(m, mu);

    Ctx ctx(mu);
    std::vector<std::vector<Poly>> fm;
    for (const auto& row : m) {
        std::vector<Poly> fr;
        for (const auto& x : row)
            fr.push_back(toFlint(x, ctx));
        fm.push_back(std::move(fr));
    }

    // gcd of all (g-1) x (g-1) minors.
    Poly gcd(ctx);
    size_t k = g - 1;
    std::vector<size_t> cols(k);
    for (size_t drop = 0; drop < g; ++drop) {
        for (size_t i = 0; i < k; ++i)
            cols[i] = i;
        while (true) {
            std::vector<std::vector<Poly>> sub;
            for (size_t i = 0; i < g; ++i) {
                if (i == drop)
                    continue;
                std::vector<Poly> row;
                for (size_t j : cols)
                    row.push_back(fm[i][j]);
                sub.push_back(std::move(row));
            }
            Poly d = determinant(sub, ctx);
            if (! d.isZero()) {
                if (gcd.isZero())
                    gcd = d;
                else if (! fmpz_mpoly_gcd(gcd.p, gcd.p, d.p, ctx.ctx))
                    throw ImpossibleScenario("alexanderPolynomial(): "
                        "FLINT gcd failed");
                if (fmpz_mpoly_is_one(gcd.p, ctx.ctx))
                    return LaurentMV(LaurentMV::Exponent(mu, 0), Integer(1));
            }
            // next combination of k columns out of r
            size_t i = k;
            while (i > 0 && cols[i - 1] == r - k + i - 1)
                --i;
            if (i == 0)
                break;
            ++cols[i - 1];
            for (size_t j = i; j < k; ++j)
                cols[j] = cols[j - 1] + 1;
        }
    }
    LaurentMV ans = fromFlint(gcd, mu);
    ans.normalise();
    return ans;
}


namespace {

/**
 * Steps to the next k-subset of {0, ..., n-1} in lexicographic order;
 * returns false after the last one.
 */
bool nextCombination(std::vector<size_t>& c, size_t n) {
    size_t k = c.size();
    size_t i = k;
    while (i > 0 && c[i - 1] == n - k + i - 1)
        --i;
    if (i == 0)
        return false;
    ++c[i - 1];
    for (size_t j = i; j < k; ++j)
        c[j] = c[j - 1] + 1;
    return true;
}

} // anonymous namespace

LaurentIdealMV CellularData::alexanderElementaryIdeal(size_t k,
        const GroebnerOptions& options) const {
    Mat m = alexanderMatrix();
    size_t mu = alexanderMatrixData().mu;
    LaurentIdealMV unit(mu, { LaurentMV(LaurentMV::Exponent(mu, 0),
        Integer(1)) });

    // Unit elimination lowers the number of generators and the minor size
    // together, so E_k is unchanged.
    eliminateUnits(m);
    size_t g = m.size();
    if (k >= g)
        return unit;
    size_t size = g - k;
    size_t r = m[0].size();
    if (size > r)
        return LaurentIdealMV(mu);
    shiftToPolynomials(m, mu);

    Ctx ctx(mu);
    std::vector<std::vector<Poly>> fm;
    for (const auto& row : m) {
        std::vector<Poly> fr;
        for (const auto& x : row)
            fr.push_back(toFlint(x, ctx));
        fm.push_back(std::move(fr));
    }

    // Add the minors in batches, skipping those already in the ideal.
    LaurentIdealMV ideal(mu);
    std::vector<LaurentMV> batch;
    auto flush = [&]() {
        if (batch.empty())
            return;
        std::vector<LaurentMV> gens(ideal.basis());
        gens.insert(gens.end(), batch.begin(), batch.end());
        ideal = LaurentIdealMV(mu, gens, options);
        batch.clear();
    };
    const size_t batchSize = 16;

    std::vector<size_t> rows(size);
    for (size_t i = 0; i < size; ++i)
        rows[i] = i;
    do {
        std::vector<size_t> cols(size);
        for (size_t i = 0; i < size; ++i)
            cols[i] = i;
        do {
            std::vector<std::vector<Poly>> sub;
            for (size_t i : rows) {
                std::vector<Poly> row;
                for (size_t j : cols)
                    row.push_back(fm[i][j]);
                sub.push_back(std::move(row));
            }
            LaurentMV d = fromFlint(determinant(sub, ctx), mu);
            if (d.isZero() || ideal.contains(d))
                continue;
            if (d.isUnit())
                return unit;
            d.normalise();
            if (std::find(batch.begin(), batch.end(), d) == batch.end())
                batch.push_back(std::move(d));
            if (batch.size() >= batchSize) {
                flush();
                if (ideal.isUnit())
                    return ideal;
            }
        } while (nextCombination(cols, r));
    } while (nextCombination(rows, g));
    flush();
    return ideal;
}

} // namespace regina
