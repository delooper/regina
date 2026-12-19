
/**************************************************************************
 *                                                                        *
 *  Regina - A Normal Surface Theory Calculator                           *
 *  Qt User Interface                                                     *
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

// Regina core includes:
#include "algebra/bilinearform.h"
#include "algebra/cellulardata.h"
#include "algebra/grouppresentation.h"
#include "algebra/torsionlinkingform.h"
#include "algebra/intersectionform.h"
#include "algebra/markedabeliangroup.h"
#include "maths/numbertheory.h"
#include "triangulation/dim3.h"
#include "triangulation/dim4.h"
#include "utilities/exception.h"

// UI includes:
#include "columnlayout.h"
#include "groupwidget.h"
#include "cellularjob.h"
#include "tri4algebra.h"
#include "reginaprefset.h"

#include <optional>
#include <thread>
#include <QApplication>
#include <QClipboard>
#include <QHBoxLayout>
#include <QLabel>
#include <QLayout>
#include <QPushButton>
#include <QScrollArea>
#include <QTimer>

using regina::Packet;
using regina::Triangulation;

Tri4AlgebraUI::Tri4AlgebraUI(regina::PacketOf<regina::Triangulation<4>>* packet,
        PacketTabbedUI* useParentUI) :
        PacketTabbedViewerTab(useParentUI,
            ReginaPrefSet::global().tabDim3TriAlgebra) {
    addTab(new Tri4HomologyFundUI(packet, this),
        tr("&Homology && Fund. Group"));
    addTab(new Tri4CellularInfoUI(packet, this), tr("&Cellular Info"));
}

Tri4HomologyFundUI::Tri4HomologyFundUI(
        regina::PacketOf<regina::Triangulation<4>>* packet,
        PacketTabbedViewerTab* useParentUI) : PacketViewerTab(useParentUI),
        tri(packet) {
    ui = new QWidget();

    auto* master = new ColumnLayout(ui);

    // Homology:

    auto* homologyPane = new QVBoxLayout();

    homologyPane->addStretch(1);

    auto* homologyGrid = new QGridLayout();
    homologyGrid->setRowStretch(0, 1);
    homologyGrid->setRowStretch(4, 1);
    homologyGrid->setColumnStretch(0, 1);
    homologyGrid->setColumnStretch(3, 1);

    QString msg;

    // The text for the following labels differs according to whether or
    // not unicode is enabled.  We therefore set the label texts in
    // refreshLabels(), which is called a little further down.

    labelH1 = new QLabel();
    homologyGrid->addWidget(labelH1, 1, 1);
    H1 = new QLabel(ui);
    homologyGrid->addWidget(H1, 1, 2);
    msg = QObject::tr("The first homology group of this triangulation.");
    labelH1->setWhatsThis(msg);
    H1->setWhatsThis(msg);

    labelH2 = new QLabel();
    homologyGrid->addWidget(labelH2, 2, 1);
    H2 = new QLabel(ui);
    homologyGrid->addWidget(H2, 2, 2);
    msg = QObject::tr("The second homology group of this triangulation.");
    labelH2->setWhatsThis(msg);
    H2->setWhatsThis(msg);

    labelH3 = new QLabel();
    homologyGrid->addWidget(labelH3, 3, 1);
    H3 = new QLabel(ui);
    homologyGrid->addWidget(H3, 3, 2);
    msg = QObject::tr("The third homology group of this triangulation.");
    labelH3->setWhatsThis(msg);
    H3->setWhatsThis(msg);

    refreshLabels();

    homologyPane->addLayout(homologyGrid);

    homologyPane->addStretch(2);

    auto* label = new QLabel(tr("<qt><b>Intersection form</b></qt>"), ui);
    label->setAlignment(Qt::AlignCenter);
    iform = new QLabel(ui);
    iform->setAlignment(Qt::AlignCenter);
    msg = QObject::tr("Invariants of the intersection form of this 4-manifold");
    label->setWhatsThis(msg);
    iform->setWhatsThis(msg);
    homologyPane->addWidget(label);
    homologyPane->addStretch(1);
    homologyPane->addWidget(iform);

    homologyPane->addStretch(2);

    master->addLayout(homologyPane, tr("Homology"));

    // Fundamental group:

    QBoxLayout* fundLayout = new QVBoxLayout();

    fgMsg = new QLabel();
    fgMsg->setAlignment(Qt::AlignCenter);
    fundLayout->addWidget(fgMsg);
    fgMsg->hide();

    fgGroup = new GroupWidget(true /* simplification */, true /* padding */);
    fgGroup->setWhatsThis(tr("A full set of generators and relations "
        "for the fundamental group of this triangulation."));
    connect(fgGroup, &GroupWidget::simplified, this,
        &Tri4HomologyFundUI::fundGroupSimplified);
    fundLayout->addWidget(fgGroup, 1);

    master->addLayout(fundLayout, tr("Fundamental Group"));

    connect(&ReginaPrefSet::global(), &ReginaPrefSet::preferencesChanged,
        this, &Tri4HomologyFundUI::updatePreferences);
}

regina::Packet* Tri4HomologyFundUI::getPacket() {
    return tri;
}

QWidget* Tri4HomologyFundUI::getInterface() {
    return ui;
}

void Tri4HomologyFundUI::refresh() {
    if (tri->isValid()) {
        if (ReginaPrefSet::global().displayUnicode) {
            H1->setText(tri->homology<1>().utf8().c_str());
            H2->setText(tri->homology<2>().utf8().c_str());
            H3->setText(tri->homology<3>().utf8().c_str());
        } else {
            H1->setText(tri->homology<1>().str().c_str());
            H2->setText(tri->homology<2>().str().c_str());
            H3->setText(tri->homology<3>().str().c_str());
        }
    } else {
        QString msg(QObject::tr("Invalid Triangulation"));
        H1->setText(msg);
        H2->setText(msg);
        H3->setText(msg);
    }

    if (! tri->isValid()) {
        fgGroup->hide();
        fgMsg->setText(tr("<qt>Cannot calculate<p>"
            "(invalid triangulation)</qt>"));
        fgMsg->show();
    } else if (tri->countComponents() > 1) {
        fgGroup->hide();
        fgMsg->setText(tr("<qt>Cannot calculate<p>"
            "(disconnected triangulation)</qt>"));
        fgMsg->show();
    } else {
        fgMsg->hide();
        fgGroup->setGroup(tri->group());
        fgGroup->show();
    }

    if (tri->isEmpty()) {
        iform->setText(tr("—"));
    } else if (! tri->isValid()) {
        iform->setText(tr("Invalid triangulation"));
    } else if (tri->isClosed() && tri->isOrientable()) {
        auto f = tri->intersectionForm();

        QString ans;
        if (f.even())
            ans = QObject::tr("Even type");
        else
            ans = QObject::tr("Odd type");
        ans.append(QObject::tr("\nRank %1").arg(f.rank()));
        ans.append(QObject::tr("\nSignature %1").arg(f.signature()));
        iform->setText(ans);
    } else {
        iform->setText(tr("Only available for\n"
            "closed orientable 4-manifolds"));
    }
}

void Tri4HomologyFundUI::fundGroupSimplified() {
    // If we got this far, we should be connected.  However, double-check this
    // now because it would be bad for setGroupPresentation() to throw an
    // exception.
    if (tri->isConnected())
        tri->setGroupPresentation(fgGroup->group());
}

void Tri4HomologyFundUI::refreshLabels() {
    if (ReginaPrefSet::global().displayUnicode) {
        labelH1->setText(QObject::tr("H\u2081(M):"));
        labelH2->setText(QObject::tr("H\u2082(M):"));
        labelH3->setText(QObject::tr("H\u2083(M):"));
    } else {
        labelH1->setText(QObject::tr("H1(M):"));
        labelH2->setText(QObject::tr("H2(M):"));
        labelH3->setText(QObject::tr("H3(M):"));
    }
}

void Tri4HomologyFundUI::updatePreferences() {
    // If we've changed the unicode setting, then we may need some redrawing.
    refreshLabels();
    refresh();
}

//////////////////////////////////////////////////////////////////////////////
// Cellular information for 4-manifolds.

namespace {
    using CD = regina::CellularData;

    CD::GroupLocator homLoc(unsigned long dim,
            CD::homology_coordinate_system hcs, unsigned long cof = 0) {
        return CD::GroupLocator(dim, CD::coVariant, hcs, cof);
    }

    QString groupText(const regina::AbelianGroup& g, bool unicode) {
        return QString::fromStdString(unicode ? g.utf8() : g.str());
    }

    // The Gram matrix of a form on the free part (cof == 0) or on the
    // whole Z_2 vector space (cof == 2) of its domain.
    regina::MatrixInt gram(const regina::BilinearForm& f, unsigned long cof) {
        const auto& dom = f.ldomain();
        size_t start = (cof == 0 ? dom.countInvariantFactors() : 0);
        size_t n = (cof == 0 ? dom.rank() :
            dom.countInvariantFactors() + dom.rank());
        regina::MatrixInt m(n, n);
        for (const auto& [x, v] : f.reducedMap())
            if (x[0] >= start && x[1] >= start && x[2] == 0 &&
                    x[0] - start < n && x[1] - start < n)
                m(x[0] - start, x[1] - start) = v;
        if (cof == 2)
            for (size_t i = 0; i < n; ++i)
                for (size_t j = 0; j < n; ++j)
                    m(i, j) = (m(i, j) % 2 == 0 ? 0 : 1);
        return m;
    }

    size_t rankMod2(regina::MatrixInt m) {
        size_t r = 0;
        for (size_t c = 0; c < m.columns() && r < m.rows(); ++c) {
            size_t p = r;
            while (p < m.rows() && m(p, c) % 2 == 0)
                ++p;
            if (p == m.rows())
                continue;
            m.swapRows(p, r);
            for (size_t i = 0; i < m.rows(); ++i)
                if (i != r && m(i, c) % 2 != 0)
                    for (size_t j = 0; j < m.columns(); ++j)
                        m(i, j) = (m(i, j) + m(r, j)) % 2;
            ++r;
        }
        return r;
    }

    // What the comments row needs to know about the intersection form.
    struct FormFacts {
        bool known = false;
        size_t rank = 0;      // rank of H_2 mod torsion
        size_t nonDeg = 0;    // rank of the form itself
        long signature = 0;
        bool even = true;
    };

    QString formText(const CD& cd, bool orientable, FormFacts& facts) {
        unsigned long cof = (orientable ? 0 : 2);
        const regina::BilinearForm* f = cd.bilinearForm(CD::FormLocator(
            CD::intersectionForm, homLoc(2, CD::DUAL_coord, cof),
            homLoc(2, CD::DUAL_coord, cof)));
        if (! f)
            return QObject::tr("Could not be computed.");
        regina::MatrixInt m = gram(*f, cof);
        size_t n = m.rows();
        bool even = true;
        for (size_t i = 0; i < n; ++i)
            if (m(i, i) % 2 != 0)
                even = false;
        if (! orientable) {
            if (n == 0)
                return QObject::tr("Non-orientable; H<sub>2</sub>(M; "
                    "&#8484;<sub>2</sub>) = 0");
            return QObject::tr("Non-orientable, so over &#8484;<sub>2</sub>: "
                "dimension %1, rank %2, %3").arg(n).arg(rankMod2(m)).
                arg(even ? QObject::tr("even") : QObject::tr("odd"));
        }
        facts.known = true;
        facts.rank = n;
        facts.nonDeg = (n == 0 ? 0 : regina::MatrixInt(m).rank());
        facts.signature = f->zFormSignature();
        facts.even = even;
        if (facts.nonDeg == 0)
            return QObject::tr("Zero (rank %1)").arg(n);
        QString ans = QObject::tr("Rank %1, signature %2, %3, %4").
            arg(n).arg(facts.signature).
            arg(even ? QObject::tr("even") : QObject::tr("odd")).
            arg(static_cast<size_t>(std::abs(facts.signature)) ==
                    facts.nonDeg ?
                (facts.signature > 0 ? QObject::tr("positive definite") :
                    QObject::tr("negative definite")) :
                QObject::tr("indefinite"));
        if (facts.nonDeg < n)
            ans += QObject::tr("; degenerate, with nullity %1").
                arg(n - facts.nonDeg);
        return ans;
    }

    QString fraction(regina::Integer num, regina::Integer den) {
        num %= den;
        if (num < 0)
            num += den;
        if (num == 0)
            return "0";
        regina::Integer g = num.gcd(den);
        return QString("%1/%2").arg(num.divExact(g).str().c_str()).
            arg(den.divExact(g).str().c_str());
    }

    QString linkingText(const CD& cd, bool unicode) {
        const regina::BilinearForm* f = cd.bilinearForm(CD::FormLocator(
            CD::torsionlinkingForm, homLoc(1, CD::DUAL_coord),
            homLoc(2, CD::DUAL_coord)));
        if (! f)
            return QObject::tr("Could not be computed.");
        size_t ti = f->ldomain().countInvariantFactors();
        size_t tj = f->rdomain().countInvariantFactors();
        if (ti == 0 && tj == 0)
            return QObject::tr("No torsion");
        auto torsion = [](const regina::MarkedAbelianGroup& g, size_t n) {
            std::vector<regina::Integer> v;
            for (size_t i = 0; i < n; ++i)
                v.push_back(g.invariantFactor(i));
            return regina::AbelianGroup(0, v.begin(), v.end());
        };
        QString groups = QObject::tr("tor H<sub>1</sub> = %1, "
            "tor H<sub>2</sub> = %2").
            arg(groupText(torsion(f->ldomain(), ti), unicode)).
            arg(groupText(torsion(f->rdomain(), tj), unicode));
        if (ti == 0 || tj == 0 || ti > 4 || tj > 4)
            return groups;
        // The pairing on the SNF generators, as values in Q/Z.
        regina::Integer N = f->codomain().invariantFactor(0);
        std::vector<std::vector<regina::Integer>> m(ti,
            std::vector<regina::Integer>(tj));
        for (const auto& [x, v] : f->reducedMap())
            if (x[0] < ti && x[1] < tj && x[2] == 0)
                m[x[0]][x[1]] = v;
        QString rows;
        for (size_t i = 0; i < ti; ++i) {
            QStringList row;
            for (size_t j = 0; j < tj; ++j)
                row << fraction(m[i][j], N);
            rows += (i ? "; " : "") + row.join(", ");
        }
        return groups + QObject::tr("; pairing [%1]").arg(rows);
    }

    QString bdryLinkingText(const regina::Triangulation<4>& tri,
            bool unicode) {
        if (! tri.hasBoundaryFacets() && ! tri.isIdeal())
            return QObject::tr("No boundary");
        QStringList parts;
        size_t real = 0, ideal = 0;
        for (auto b : tri.boundaryComponents()) {
            QString name = (b->isIdeal() ?
                QObject::tr("Ideal %1").arg(++ideal) :
                QObject::tr("Real %1").arg(++real));
            regina::Triangulation<3> bt = b->build();
            QString h1 = groupText(bt.homology<1>(), unicode);
            if (! bt.isOrientable()) {
                parts << QObject::tr("%1 (H<sub>1</sub> = %2): "
                    "non-orientable").arg(name).arg(h1);
                continue;
            }
            CD bcd(bt);
            const regina::TorsionLinkingForm* f = bcd.torsionLinkingForm();
            if (! f) {
                parts << QObject::tr("%1 (H<sub>1</sub> = %2): "
                    "not available").arg(name).arg(h1);
                continue;
            }
            bool torsion = false;
            for (const auto& p : f->rankVector())
                if (! p.second.empty())
                    torsion = true;
            if (! torsion) {
                parts << QObject::tr("%1 (H<sub>1</sub> = %2): no "
                    "torsion").arg(name).arg(h1);
                continue;
            }
            parts << QObject::tr("%1 (H<sub>1</sub> = %2): rank vector %3; "
                "sigma vector: %4; Legendre vector: %5").arg(name).arg(h1).
                arg(QString::fromStdString(f->rankString()).toHtmlEscaped()).
                arg(QString::fromStdString(f->sigmaString()).toHtmlEscaped()).
                arg(QString::fromStdString(f->legendreString()).
                    toHtmlEscaped());
        }
        return parts.join("<br>");
    }

    QString commentsText(const regina::Triangulation<4>& tri, bool spin,
            const FormFacts& form) {
        if (! (tri.isClosed() && tri.isOrientable()) || ! form.known)
            return QObject::tr("No comments (these are for closed "
                "orientable manifolds).");
        QStringList ans;
        long sig = form.signature;
        size_t r = form.rank;
        long chi = tri.eulerCharManifold();

        // Euler characteristic and signature.
        ans << QObject::tr("&chi; = %1 and &sigma; = %2 have the same "
            "parity, as they must (&chi; &equiv; b<sub>2</sub> &equiv; "
            "&sigma; mod 2).").arg(chi).arg(sig);

        // Rokhlin.
        if (spin) {
            if (sig % 16 == 0)
                ans << QObject::tr("M is spin, and &sigma; &equiv; 0 "
                    "(mod 16), as Rokhlin's theorem requires.");
            else
                ans << QObject::tr("<b>M is spin but &sigma; is not "
                    "divisible by 16, which contradicts Rokhlin's "
                    "theorem: please report this.</b>");
        }

        // Parity against w_2.
        bool twoTorsion = false;
        regina::AbelianGroup h1 = tri.homology<1>();
        for (size_t i = 0; i < h1.countInvariantFactors(); ++i)
            if (h1.invariantFactor(i) % 2 == 0)
                twoTorsion = true;
        if (spin && ! form.even)
            ans << QObject::tr("<b>M is spin but the form is odd, which "
                "is impossible: please report this.</b>");
        else if (spin)
            ans << QObject::tr("The form is even, as it must be for a "
                "spin manifold.");
        else if (form.even)
            ans << (twoTorsion ?
                QObject::tr("The form is even but M is not spin; this "
                    "can happen only because H<sub>1</sub> has "
                    "2-torsion.") :
                QObject::tr("<b>The form is even and H<sub>1</sub> has no "
                    "2-torsion, so M should be spin: please report "
                    "this.</b>"));
        else
            ans << QObject::tr("The form is odd, so M is not spin.");

        // The isomorphism class of the form (unimodular, as M is closed).
        if (r > 0 && static_cast<size_t>(std::abs(sig)) != r) {
            if (! form.even) {
                long a = (long(r) + sig) / 2, b = (long(r) - sig) / 2;
                QStringList terms;
                if (a > 0)
                    terms << (a == 1 ? QString() : QString::number(a)) +
                        "&lang;1&rang;";
                if (b > 0)
                    terms << (b == 1 ? QString() : QString::number(b)) +
                        "&lang;&minus;1&rang;";
                ans << QObject::tr("The form is odd and indefinite, so it "
                    "is isomorphic to %1.").arg(terms.join(" &oplus; "));
            } else {
                long e8 = sig / 8;
                long h = (long(r) - std::abs(sig)) / 2;
                long ae8 = std::abs(e8);
                QString e8Text = (e8 == 0 ? QString() :
                    (ae8 == 1 ? QString() : QString::number(ae8)) +
                    (e8 > 0 ? QString("E<sub>8</sub>") :
                        QString("(&minus;E<sub>8</sub>)")) + " &oplus; ");
                ans << QObject::tr("The form is even and indefinite, so it "
                    "is isomorphic to %1%2H, where H is the hyperbolic "
                    "plane.").arg(e8Text).
                    arg(h == 1 ? QString() : QString::number(h));
            }
        } else if (r > 0 && r <= 8) {
            // The unimodular definite lattices of rank at most 8 are
            // Z^n and E_8.
            QString sign = (sig > 0 ? QString() : QString("&minus;"));
            if (! form.even)
                ans << QObject::tr("The form is definite, odd and of rank at "
                    "most 8, so it is isomorphic to %1.").arg(
                    (r == 1 ? QString() : QString::number(r)) +
                    "&lang;" + sign + "1&rang;");
            else
                ans << QObject::tr("The form is definite, even and "
                    "unimodular of rank 8, so it is isomorphic to "
                    "%1E<sub>8</sub>.").arg(sign);
        } else if (r > 0) {
            ans << QObject::tr("The form is definite of rank more than 8, "
                "so rank, signature and parity alone do not determine its "
                "isomorphism class.");
        }

        // Freedman, when the fundamental group is visibly trivial.
        if (tri.group().countGenerators() == 0) {
            QString which;
            if (r == 0)
                which = QObject::tr("S<sup>4</sup>");
            else if (! form.even) {
                // a copies of CP^2 and b of its reverse.
                auto copies = [](long n, const QString& m) {
                    return (n == 1 ? m : QString("%1&middot;%2").arg(n).
                        arg(m));
                };
                long a = (long(r) + sig) / 2, b = (long(r) - sig) / 2;
                QStringList terms;
                if (a > 0)
                    terms << copies(a, "CP<sup>2</sup>");
                if (b > 0)
                    terms << copies(b, "<span style=\"text-decoration:"
                        "overline\">CP</span><sup>2</sup>");
                which = terms.join(" # ");
            } else if (sig == 0)
                which = (r == 2 ? QString("S<sup>2</sup>&times;"
                    "S<sup>2</sup>") : QString("%1&middot;(S<sup>2</sup>"
                    "&times;S<sup>2</sup>)").arg(r / 2));
            if (which.isEmpty())
                ans << QObject::tr("M is simply connected, so by Freedman's "
                    "theorem it is determined up to homeomorphism by its "
                    "intersection form (a triangulated 4-manifold is "
                    "smoothable, so the Kirby-Siebenmann invariant "
                    "vanishes).");
            else if (which.contains("&middot;"))
                ans << QObject::tr("M is simply connected, so by Freedman's "
                    "theorem it is homeomorphic to %1, where n&middot;X means "
                    "the connected sum of n copies of X (a triangulated "
                    "4-manifold is smoothable, so the Kirby-Siebenmann "
                    "invariant vanishes).").arg(which);
            else
                ans << QObject::tr("M is simply connected, so by Freedman's "
                    "theorem it is homeomorphic to %1 (a triangulated "
                    "4-manifold is smoothable, so the Kirby-Siebenmann "
                    "invariant vanishes).").arg(which);
        }
        return ans.join("<p>");
    }
}

namespace {
    // The rows that the background job fills in, in the order it does them.
    enum Row4 {
        rowCells, rowDualCells, rowSpin, rowBdryMap1, rowBdryMap2,
        rowIntForm, rowLinking, rowBdryLinking, rowCupLength, rowRing,
        rowComments, rowCount4
    };

    // Runs in a background thread, on its own copy of the triangulation.
    void runJob4(std::shared_ptr<CellularJob> job,
            regina::Triangulation<4> tri, bool unicode) {
        auto cancelled = [&]() { return job->cancel.load(); };
        std::vector<bool> posted(rowCount4, false);
        auto post = [&](int row, const QString& text) {
            posted[row] = true;
            job->post(row, text);
        };
        try {
            std::unique_ptr<CD> data = std::make_unique<CD>(tri);
            const CD& cd = *data;
            bool orientable = tri.isOrientable();

            auto counts = [&](CD::homology_coordinate_system hcs) {
                QStringList ans;
                for (unsigned long i = 0; i <= 4; ++i)
                    ans << QString::number(cd.cellCount(
                        CD::ChainComplexLocator(i, hcs)));
                return ans.join(", ");
            };
            post(rowCells, counts(CD::STD_coord));
            post(rowDualCells, counts(CD::DUAL_coord));
            if (cancelled()) { job->finish(); return; }

            bool spin = orientable && cd.isSpin();
            post(rowSpin, ! orientable ?
                QObject::tr("No (non-orientable)") :
                (spin ? QObject::tr("Yes") : QObject::tr("No")));

            for (unsigned long k : { 1, 2 }) {
                if (cancelled()) { job->finish(); return; }
                if (tri.isClosed()) {
                    post(k == 1 ? rowBdryMap1 : rowBdryMap2,
                        QObject::tr("No boundary"));
                    continue;
                }
                const regina::HomMarkedAbelianGroup* f = cd.homGroup(
                    CD::HomLocator(homLoc(k, CD::MIX_BDRY_coord),
                        homLoc(k, CD::MIX_coord)));
                post(k == 1 ? rowBdryMap1 : rowBdryMap2, f ?
                    QString::fromStdString(f->summary()).toHtmlEscaped() :
                    QObject::tr("Could not be computed."));
            }

            if (cancelled()) { job->finish(); return; }
            FormFacts facts;
            post(rowIntForm, formText(cd, orientable, facts));

            if (cancelled()) { job->finish(); return; }
            post(rowLinking, orientable ? linkingText(cd, unicode) :
                QObject::tr("Non-orientable"));

            if (cancelled()) { job->finish(); return; }
            post(rowBdryLinking, bdryLinkingText(tri, unicode));

            if (cancelled()) { job->finish(); return; }
            auto clText = [](std::optional<size_t> v) {
                return v ? QString::number(*v) : QObject::tr("unknown");
            };
            std::optional<size_t> abs = cd.cupLength(false);
            if (tri.isClosed())
                post(rowCupLength, clText(abs));
            else
                post(rowCupLength, QObject::tr("%1 (rel boundary: %2)").
                    arg(clText(abs)).arg(clText(cd.cupLength(true))));

            if (cancelled()) { job->finish(); return; }
            const regina::CohomologyRingPresentation* ring =
                cd.cohomologyRing();
            if (ring) {
                {
                    std::scoped_lock lock(job->mutex);
                    job->ringTeX = QString::fromStdString(ring->tex());
                }
                post(rowRing, QString::fromStdString(ring->html()));
            } else
                post(rowRing, QObject::tr("Could not be computed."));

            if (cancelled()) { job->finish(); return; }
            post(rowComments, commentsText(tri, spin, facts));
        } catch (const std::exception&) {
            for (int r = 0; r < rowCount4; ++r)
                if (! posted[r])
                    post(r, QObject::tr("Could not be computed."));
        }
        job->finish();
    }
}

Tri4CellularInfoUI::Tri4CellularInfoUI(
        regina::PacketOf<regina::Triangulation<4>>* packet,
        PacketTabbedViewerTab* useParentUI) : PacketViewerTab(useParentUI),
        tri(packet) {
    auto* scroller = new QScrollArea();
    scroller->setWidgetResizable(true);
    scroller->setFrameStyle(QFrame::NoFrame);
    scroller->setStyleSheet("QScrollArea, .QWidget { "
                                "background-color:transparent; "
                            "}");
    ui = scroller;

    auto* grid = new QWidget(scroller->viewport());
    scroller->setWidget(grid);

    auto* layout = new QGridLayout(grid);
    layout->setRowStretch(0, 1);
    layout->setRowStretch(16, 1);
    layout->setColumnStretch(0, 1);
    layout->setColumnStretch(2, 3);
    layout->setColumnStretch(3, 1);

    int row = 0;
    auto addRow = [&](const QString& title, const QString& help,
            QWidget* extra = nullptr) {
        ++row;
        auto* label = new QLabel(title, grid);
        label->setAlignment(Qt::AlignLeft | Qt::AlignTop);
        layout->addWidget(label, row, 1, Qt::AlignTop);
        auto* value = new QLabel(grid);
        value->setTextFormat(Qt::RichText);
        value->setWordWrap(true);
        value->setTextInteractionFlags(Qt::TextSelectableByMouse);
        if (extra) {
            auto* box = new QWidget(grid);
            auto* h = new QHBoxLayout(box);
            h->setContentsMargins(0, 0, 0, 0);
            value->setParent(box);
            h->addWidget(value, 1);
            extra->setParent(box);
            h->addWidget(extra, 0, Qt::AlignTop);
            layout->addWidget(box, row, 2);
        } else
            layout->addWidget(value, row, 2);
        QString qhelp = "<qt>" + help + "</qt>";
        label->setWhatsThis(qhelp);
        value->setWhatsThis(qhelp);
        return value;
    };

    Cells = addRow(tr("Cells: "), tr("The number of cells in the "
        "CW-decomposition given by the triangulation, with any ideal "
        "vertices truncated.  The five numbers count 0-cells up to "
        "4-cells."));
    DualCells = addRow(tr("Dual cells: "), tr("The number of cells in the "
        "dual CW-decomposition.  The five numbers count 0-cells up to "
        "4-cells."));
    EulerChar = addRow(tr("Euler characteristic: "), tr("The Euler "
        "characteristic of the compact 4-manifold, with any ideal "
        "vertices truncated."));
    Homology = addRow(tr("Homology groups: "), tr("The homology groups "
        "H<sub>0</sub> to H<sub>4</sub> of the manifold, with integer "
        "coefficients."));
    BdryHomology = addRow(tr("Boundary homology: "), tr("The homology "
        "groups H<sub>0</sub> to H<sub>3</sub> of the boundary (real and "
        "ideal), with integer coefficients."));
    Spin = addRow(tr("Spin: "), tr("Whether the manifold is spin, i.e. "
        "orientable with vanishing second Stiefel-Whitney class.  This "
        "uses the combinatorial spin structures of R. Budney, "
        "<i>Combinatorial spin structures on triangulated "
        "manifolds</i>."));

    btnCancel = new QPushButton(tr("Cancel"));
    btnCancel->setToolTip(tr("Stop computing the remaining invariants"));
    Progress = addRow(tr("Progress: "), tr("Most of the invariants on this "
        "page are computed in the background, one at a time, and each is "
        "filled in as soon as it is ready.  You can keep using Regina "
        "meanwhile.  Cancel stops before the next invariant; one that is "
        "already being computed finishes in the background but is not "
        "shown."), btnCancel);

    BdryMap1 = addRow(tr("Boundary map on H<sub>1</sub>: "), tr("The map "
        "H<sub>1</sub>(&part;M) &rarr; H<sub>1</sub>(M) induced by "
        "inclusion of the boundary."));
    BdryMap2 = addRow(tr("Boundary map on H<sub>2</sub>: "), tr("The map "
        "H<sub>2</sub>(&part;M) &rarr; H<sub>2</sub>(M) induced by "
        "inclusion of the boundary.  Its image is the radical of the "
        "intersection form."));
    IntForm = addRow(tr("Intersection form: "), tr("The intersection form "
        "on H<sub>2</sub>(M) modulo torsion: its rank, signature, parity "
        "(even if every class has even square) and definiteness.  For a "
        "manifold with boundary the form may be degenerate, and its "
        "nullity is the rank of its radical.  For a non-orientable "
        "manifold the form is taken with &#8484;<sub>2</sub> "
        "coefficients."));
    Linking = addRow(tr("Linking pairing: "), tr("The linking pairing "
        "tor H<sub>1</sub>(M) &times; tor H<sub>2</sub>(M) &rarr; "
        "&#8474;/&#8484; of an orientable manifold.  When the torsion "
        "groups are small, the values on their standard generators are "
        "listed as a matrix, one row for each generator of "
        "tor H<sub>1</sub>."));
    BdryLinking = addRow(tr("Boundary linking forms: "), tr("For each "
        "boundary component, real or ideal, its first homology and the "
        "Kawauchi-Kojima invariants of its torsion linking form: the "
        "rank vector, the 2-torsion sigma vector and the odd-torsion "
        "Legendre symbol vector, as on the 3-manifold Cellular Info "
        "page."));
    CupLength = addRow(tr("Cup length: "), tr("The cup length of "
        "H<sup>*</sup>(M; &#8484;): the largest number of "
        "positive-degree classes with a non-zero product.  The second "
        "number is the cup length of H<sup>*</sup>(M, &part;M; "
        "&#8484;)."));
    btnRingTeX = new QPushButton(tr("Copy TeX"));
    btnRingTeX->setToolTip(tr(
        "Copy this presentation to the clipboard as TeX"));
    CohomologyRing = addRow(tr("Cohomology ring: "), tr("A presentation "
        "of the cohomology ring H<sup>*</sup>(M; &#8484;) under the cup "
        "product.  The generators of degree d are x<sub>d</sub>, "
        "y<sub>d</sub>, z<sub>d</sub>, a<sub>d</sub>, ... (or "
        "x<sub>d,1</sub>, x<sub>d,2</sub>, ... if there are more than "
        "26).  Generators of odd degree anticommute and square to zero, "
        "and the rest commute, so the ring is a quotient of "
        "&#8484;[even generators] &otimes; &Lambda;<sub>&#8484;</sub>[odd "
        "generators] (an exterior algebra on the odd generators).  "
        "The presentation is unique only up to a change of basis."),
        btnRingTeX);
    Comments = addRow(tr("Comments: "), tr("For closed orientable "
        "manifolds: consistency checks (&chi; &equiv; &sigma; mod 2, "
        "Rokhlin's theorem for spin manifolds, and the parity of the form "
        "against w<sub>2</sub>), the isomorphism class of an indefinite "
        "form, and Freedman's classification when the fundamental group "
        "simplifies to the trivial group."));

    poll = new QTimer(this);
    poll->setInterval(100);
    connect(poll, &QTimer::timeout, this, &Tri4CellularInfoUI::collect);
    connect(btnCancel, &QPushButton::clicked,
        this, &Tri4CellularInfoUI::cancelOrRestart);
    connect(btnRingTeX, &QPushButton::clicked,
        this, &Tri4CellularInfoUI::copyRingTeX);
}

Tri4CellularInfoUI::~Tri4CellularInfoUI() {
    stopJob();
}

regina::Packet* Tri4CellularInfoUI::getPacket() {
    return tri;
}

QWidget* Tri4CellularInfoUI::getInterface() {
    return ui;
}

QLabel* Tri4CellularInfoUI::rowLabel(int row) {
    switch (row) {
        case rowCells: return Cells;
        case rowDualCells: return DualCells;
        case rowSpin: return Spin;
        case rowBdryMap1: return BdryMap1;
        case rowBdryMap2: return BdryMap2;
        case rowIntForm: return IntForm;
        case rowLinking: return Linking;
        case rowBdryLinking: return BdryLinking;
        case rowCupLength: return CupLength;
        case rowRing: return CohomologyRing;
        case rowComments: return Comments;
        default: return nullptr;
    }
}

void Tri4CellularInfoUI::stopJob() {
    if (job) {
        job->cancel = true;
        job.reset();
    }
    poll->stop();
}

void Tri4CellularInfoUI::startJob() {
    stopJob();
    ringTeX.clear();
    btnRingTeX->setEnabled(false);
    for (int r = 0; r < rowCount4; ++r)
        rowLabel(r)->setText(tr("<i>Computing&hellip;</i>"));

    job = std::make_shared<CellularJob>();
    job->total = rowCount4;
    Progress->setText(tr("Computing in the background: 0 of %1 done").
        arg(rowCount4));
    btnCancel->setText(tr("Cancel"));
    btnCancel->setToolTip(tr("Stop computing the remaining invariants"));
    btnCancel->setEnabled(true);

    // The worker gets its own copy of the triangulation, so later edits
    // to the packet cannot affect it.
    std::thread(runJob4, job, regina::Triangulation<4>(*tri),
        ReginaPrefSet::global().displayUnicode).detach();
    poll->start();
}

void Tri4CellularInfoUI::collect() {
    if (! job) {
        poll->stop();
        return;
    }
    for (const auto& [r, text] : job->take())
        if (QLabel* l = rowLabel(r))
            l->setText(text);

    int done, total;
    bool finished;
    {
        std::scoped_lock lock(job->mutex);
        done = job->done;
        total = job->total;
        finished = job->finished;
        if (! job->ringTeX.isEmpty() && ringTeX.isEmpty()) {
            ringTeX = job->ringTeX;
            btnRingTeX->setEnabled(true);
        }
    }

    if (finished) {
        poll->stop();
        job.reset();
        Progress->setText(tr("Done"));
        btnCancel->setEnabled(false);
    } else
        Progress->setText(tr("Computing in the background: %1 of %2 done").
            arg(done).arg(total));
}

void Tri4CellularInfoUI::cancelOrRestart() {
    if (job) {
        // Show whatever is ready, then abandon the rest.
        collect();
        if (! job)
            return;
        stopJob();
        for (int r = 0; r < rowCount4; ++r)
            if (rowLabel(r)->text() == tr("<i>Computing&hellip;</i>"))
                rowLabel(r)->setText(tr("<i>Cancelled</i>"));
        Progress->setText(tr("Cancelled"));
        btnCancel->setText(tr("Restart"));
        btnCancel->setToolTip(tr("Compute the remaining invariants again"));
    } else {
        startJob();
    }
}

void Tri4CellularInfoUI::refresh() {
    stopJob();
    ringTeX.clear();
    btnRingTeX->setEnabled(false);
    btnCancel->setEnabled(false);
    btnCancel->setText(tr("Cancel"));

    QString problem;
    if (tri->isEmpty())
        problem = tr("Empty triangulation");
    else if (! tri->isValid())
        problem = tr("Invalid triangulation");
    else if (! tri->isConnected())
        problem = tr("Triangulation is disconnected.");
    if (! problem.isEmpty()) {
        for (QLabel* l : { EulerChar, Homology, BdryHomology, Progress })
            l->setText(problem);
        for (int r = 0; r < rowCount4; ++r)
            rowLabel(r)->setText(problem);
        return;
    }

    // Rows that Regina's own triangulation code answers quickly.
    bool unicode = ReginaPrefSet::global().displayUnicode;
    EulerChar->setText(QString::number(tri->eulerCharManifold()));

    QStringList h;
    // H_0 and H_4 follow from connectedness, orientability and boundary.
    h << QString("H<sub>0</sub> = %1").arg(
        groupText(regina::AbelianGroup(1), unicode));
    h << QString("H<sub>1</sub> = %1").arg(
        groupText(tri->homology<1>(), unicode));
    h << QString("H<sub>2</sub> = %1").arg(
        groupText(tri->homology<2>(), unicode));
    h << QString("H<sub>3</sub> = %1").arg(
        groupText(tri->homology<3>(), unicode));
    h << QString("H<sub>4</sub> = %1").arg(groupText(
        regina::AbelianGroup(tri->isClosed() && tri->isOrientable() ? 1 : 0),
        unicode));
    Homology->setText(h.join(", &nbsp;"));

    if (tri->countBoundaryComponents() == 0) {
        BdryHomology->setText(tr("No boundary"));
    } else {
        // The boundary is the disjoint union of its components.
        regina::AbelianGroup b[4];
        for (auto c : tri->boundaryComponents()) {
            regina::Triangulation<3> bt = c->build();
            b[0].addRank();
            b[1].addGroup(bt.homology<1>());
            b[2].addGroup(bt.homology<2>());
            if (bt.isOrientable())
                b[3].addRank();
        }
        QStringList bs;
        for (int i = 0; i < 4; ++i)
            bs << QString("H<sub>%1</sub> = %2").arg(i).arg(
                groupText(b[i], unicode));
        BdryHomology->setText(bs.join(", &nbsp;"));
    }

    // Everything else is computed in the background.
    startJob();
}

void Tri4CellularInfoUI::copyRingTeX() {
    if (! ringTeX.isEmpty())
        QApplication::clipboard()->setText(ringTeX);
}
